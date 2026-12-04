"""
    PlaygroundWorker

Evaluate the cells of one presentation and serve each as a Bonito app at `/cells/<n>`. Run it with
`julia --threads=2,1 -m PlaygroundWorker <cells.json> --prefix <path>`. The file `cells.json` is the list that
`deck.lua` writes beside the rendered presentation. The browser loads the pages of the cells and their assets
under the path `--prefix`. Once the server listens, the worker logs the version of Bonito it loaded and prints
`ready <port>`.

The worker then evaluates the cells marked `autorun` in order. Its log shows each of these runs, with its output and
its time. Then the worker serves the page of each cell once, as for the first browser that requests it. Its log shows
the time of each page. The page waits for the run of its cell and Bonito renders the value. The worker then
serves a later request for the page without compiling it, and it prints `warm`. Its standard output contains these
two lines. What it prints besides goes to its log, which writes to its error stream.

At the end of its input the worker ends at once with status 0, whatever its cells run. The functions that a cell
registers with `atexit` do not run. On Linux, the system kills the worker when the process that started it ends.

Each browser session that asks for a cell gets its own copy of the cell, with the source of the presentation. The
value of that copy goes to that session alone. A cell marked `autorun` runs again for the session, and the worker
serves its page when that run ends. So a WebGL figure belongs to one session, and a reloaded frame draws its own
figure.

The worker answers 403 to the requests whose header `Playground-Secret` does not hold the value of the
environment variable `PLAYGROUND_SECRET`. It refuses to start when that variable is empty.

The cells run one at a time in `Main`, with the soft scope of the REPL, on the default thread pool. Each run
evaluates the text that the page sent with it, in the order the page sent them.

The page of a cell that shows its source is one card, which `assets/cell.css` draws. The card shows the source in
an editor, with a Run control in its corner. Shift+Enter in the editor runs the cell too. Under a line, the output
shows what the last run gave, and nothing before the first run.

A page of text that passes its frame folds at the foot of the frame. A control under the output gives the number of
lines that do not show, and a click on it unfolds the page over the slide.

The output is one stream, as the REPL prints it. It contains what the cell prints and logs, in their order. Then
follows the value as `show` writes it for `text/plain`, or the error with the frames down to the cell's line. Its
colors become spans, which `assets/cell.css` colors from the tokens of the theme. The stream keeps its first 1 MiB. A value that
Julia shows as HTML or as an image follows the stream, and Bonito renders it.

A run gives the worker the columns of the output at its face and size. Before the page exists, the run of a cell
marked `autorun` takes 80 columns. While a cell waits in the queue and runs, its control reads "Running" and its
last output dims. The first bytes of the new output replace the old. A canvas of the last value stays in its place,
as a copy, until the new value has drawn its canvas. A line under the output says when the text of the editor differs
from the source of the last run.

The page of a cell that hides its source shows its output without a card. A control in its corner runs it again.
The text of the page takes the size of the code of the slide around its frame.

When a print begins, the deck sends the page `lcm:print-mode`. In return, the page sends `lcm:output` with the text of
its editor when the cell shows its source. The message also contains the output as markup, with an image in place of
each canvas. Both messages pass within one dispatch, and the deck receives the answer before the print lays out the
slides.

A failure outside the cell's code shows as the cell's error and in the log, and the next cell runs. Such a failure
comes from the forwarding of the output, or from a page that shows the output or the value.

The precompile cache of the worker holds `main`, the page of a cell and the serving of that page. A process does not
compile them when it starts. Julia makes that cache once for each set of versions of the worker's dependencies. The
first start of a presentation whose `Project.toml` gives a new set takes about 12 s longer.
"""
module PlaygroundWorker

using Bonito: Bonito, App, CodeEditor, DOM, Observable, Session, Styles, on, route!,
              @js_str
using HTTP: HTTP
using JSON: JSON
using PrecompileTools: @compile_workload
using REPL: REPL

struct Cell
    source::Observable{String}
    autorun::Bool
    echo::Bool
    output::Observable{String}
    value::Observable{Any}
    running::Observable{Bool}
    columns::Observable{Int}
    function Cell(source::String, autorun::Bool, echo::Bool)
        # 80 columns is Julia's width of an output that is not a terminal. The page gives its own before each run.
        return new(
            Observable(source), autorun, echo, Observable(""), Observable{Any}(DOM.span()),
            Observable(false), Observable(80))
    end
end

function Bonito.jsrender(session::Session, cell::Cell)
    assets = normpath(@__DIR__, "..", "..", "assets")
    # The editor takes the height of the lines of the source. Before Ace loads, the unit lh gives it, the line height
    # of the card. After, maxLines makes Ace set that height at each render.
    editor = CodeEditor(
        "julia"; initial_source = cell.source[], theme = "textmate", fontSize = "inherit",
        maxLines = Inf, wrap = true, style = Styles("height" => "$(count('\n', cell.source[]) + 1)lh"))
    # The output contains the text of the last run with its colors, the value that Bonito renders and a line under
    # them. Each part shows when it has content, and the output shows when a part shows. The output is busy until
    # Bonito has run the page's script, which completes the value and sends the deck the output when a print begins.
    output = DOM.output(
        DOM.pre(map(text -> HTML(Bonito.ansi_to_html(text)), session, cell.output);
            hidden = map(isempty, session, cell.output)),
        DOM.div(cell.value; hidden = map(==(DOM.span()), session, cell.value)),
        DOM.p("Edited since this value"; hidden = true);
        var"aria-busy" = "true")
    label = map(running -> running ? "Running" : cell.echo ? "Run" : "↻ Run again", session, cell.running)
    # The control under the output folds and unfolds a page whose text passes its frame.
    fold = DOM.button("⌄"; type = "button", var"aria-expanded" = "false", hidden = true)
    content = if cell.echo
        control = DOM.button(label, DOM.kbd("⇧⏎"); type = "button", var"aria-keyshortcuts" = "Shift+Enter")
        [DOM.div(DOM.div(editor, control), output, fold; class = "lcm-cell")]
    else
        [DOM.button(label; type = "button"), output, fold]
    end
    # The page contains its stylesheets. Bonito serves a file under an address made from its path, and a browser keeps
    # that file for a day. An edited stylesheet would show in that browser a day late.
    shell = DOM.div(
        (DOM.style(read(joinpath(assets, name), String))
        for name in ("theme.css", "code-theme.css", "form-controls.css", "cell.css"))...,
        DOM.script(read(joinpath(@__DIR__, "lifecycle.js"), String)),
        content...;
        class = "lc-widget-shell", var"aria-busy" = cell.running
    )
    # A run gives the worker the columns of the output at its face and size. Then it evaluates the text of the editor,
    # which contains the source of a hidden cell. The editor's Shift+Enter runs the cell and does not reach Ace. The
    # line under the output shows while the text of the editor differs from the source of the last run.
    Bonito.onload(session, shell,
        js"""shell => {
            const output = shell.querySelector('output');
            const [text, value, note] = output.children;
            // A run replaces each canvas of the value, and WGLMakie draws a new canvas under its spinner. A copy of
            // each old canvas stands in its place until the run has ended, the old canvases have left the page and no
            // spinner remains. While the copies stand, the boxes of the canvases of the value hide.
            const cover = () => {
                const old = [...value.querySelectorAll('canvas')].filter(canvas => canvas.width && canvas.height);
                if (!old.length || shell.querySelector(':scope > canvas')) return;
                const origin = shell.getBoundingClientRect();
                const copies = old.map(canvas => {
                    const box = canvas.getBoundingClientRect();
                    const copy = document.createElement('canvas');
                    copy.width = canvas.width;
                    copy.height = canvas.height;
                    copy.getContext('2d').drawImage(canvas, 0, 0);
                    Object.assign(copy.style, {
                        left: box.left - origin.left + 'px', top: box.top - origin.top + 'px',
                        width: box.width + 'px', height: box.height + 'px'
                    });
                    return copy;
                });
                shell.prepend(...copies);
                const drawn = new MutationObserver(() => {
                    if (shell.getAttribute('aria-busy') === 'true' || old.some(canvas => canvas.isConnected) ||
                        value.querySelector('.wglmakie-spinner')) return;
                    drawn.disconnect();
                    copies.forEach(copy => copy.remove());
                });
                drawn.observe(shell, { subtree: true, childList: true, attributeFilter: ['aria-busy'] });
            };
            const run = () => {
                cover();
                const style = getComputedStyle(output);
                const measure = document.createElement('canvas').getContext('2d');
                measure.font = getComputedStyle(text).font;
                const width = output.parentElement.clientWidth - parseFloat(style.paddingLeft) -
                    parseFloat(style.paddingRight);
                $(cell.columns).notify(Math.max(1, Math.floor(width / measure.measureText('0').width)));
                $(cell.source).notify($(editor.onchange).value);
            };
            const edited = () => {
                note.hidden = $(editor.onchange).value === $(cell.source).value || (text.hidden && value.hidden);
            };
            $(editor.onchange).on(edited);
            $(cell.source).on(edited);
            shell.querySelector('button').addEventListener('click', run);
            shell.querySelector('.lcm-cell > div')?.addEventListener('keydown', event => {
                if (event.key !== 'Enter' || !event.shiftKey) return;
                event.preventDefault();
                event.stopPropagation();
                run();
            }, true);
            // A page of text that passes its frame folds at the foot of the frame. Its output stops there without a
            // scrollbar, and the control over the foot gives the lines that the page does not show: what passes the
            // frame and what the control covers, each 1lh of the output. A click unfolds the page, and the deck lays
            // its frame over the slide. A second click, or a change of slide, folds it again. A page that shows a
            // value fills its frame and does not fold.
            const fold = shell.querySelector('button[aria-expanded]');
            const rest = () => {
                const unfolded = fold.getAttribute('aria-expanded') === 'true';
                const height = [shell, ...shell.querySelectorAll('div.lcm-cell, output')].reduce(
                    (sum, node) => sum + node.scrollHeight - node.clientHeight, 0);
                fold.hidden = !value.hidden || !(unfolded || height > 1);
                if (fold.hidden || unfolded) {
                    fold.textContent = '⌃';
                    return;
                }
                const line = document.createElement('div');
                line.style.cssText = 'flex: none; height: 1lh';
                output.append(line);
                const lines = Math.ceil((height + fold.offsetHeight) / line.getBoundingClientRect().height);
                line.remove();
                fold.textContent = '⌄ ' + lines + ' more lines';
            };
            // The deck lays the frame out again within the task of the click, and the page has that size two frames
            // later. A frame that folds back to the size it had before the click resizes nothing that the page saw.
            fold.addEventListener('click', () => {
                fold.setAttribute('aria-expanded', String(fold.getAttribute('aria-expanded') !== 'true'));
                rest();
                requestAnimationFrame(() => requestAnimationFrame(rest));
            });
            window.addEventListener('lcm:slide-leave', () => {
                fold.setAttribute('aria-expanded', 'false');
                rest();
            });
            // The frame of a hidden slide keeps its page unlaid, and the page counts its lines again on its slide.
            window.addEventListener('lcm:slide-enter', rest);
            const resized = new ResizeObserver(rest);
            [shell, output, text, value, shell.querySelector('div.lcm-cell > div')]
                .forEach(node => node && resized.observe(node));
            // When a print begins, the page sends the deck what it shows, within the dispatch of the deck's message.
            // The answer contains the text of the editor of a cell that shows its source. It also contains the output
            // as markup that needs no script, with an image of the pixels of each canvas and each input at its value.
            // The image fills its place, at most the box that its canvas had, and shows the whole picture in it: in a
            // grid or a flex box, its natural size would set its minimum size. An empty output gives an answer without
            // markup.
            window.addEventListener('lcm:print-mode', event => {
                if (!event.detail.active) return;
                const copy = output.cloneNode(true);
                const canvases = output.querySelectorAll('canvas');
                copy.querySelectorAll('canvas').forEach((canvas, n) => {
                    const image = document.createElement('img');
                    const box = canvases[n].getBoundingClientRect();
                    image.src = canvases[n].toDataURL('image/png');
                    image.style.cssText = 'display: block; width: 100%; height: 100%; max-width: ' + box.width +
                        'px; max-height: ' + box.height + 'px; min-width: 0; min-height: 0; object-fit: contain';
                    canvas.replaceWith(image);
                });
                const inputs = output.querySelectorAll('input');
                copy.querySelectorAll('input').forEach((input, n) => {
                    input.setAttribute('value', inputs[n].value);
                    input.toggleAttribute('checked', inputs[n].checked);
                });
                copy.querySelectorAll('script, link').forEach(node => node.remove());
                const html = text.hidden && value.hidden ? '' : copy.outerHTML;
                window.parent.dispatchEvent(new MessageEvent('message', {
                    origin: location.origin, source: window, data: {
                        namespace: 'lcm-deck', type: 'lcm:output',
                        detail: $(cell.echo) ? { source: $(editor.onchange).value, html } : { html } } }));
            });
            // A figure of a slide that does not show draws no more until its slide shows. WGLMakie draws each scene at
            // each animation frame unless the scene is not visible, and Chrome holds the next frame of a figure that it
            // shows until the GPU has drawn the last one, but not of a figure that it does not show.
            // WGLMakie makes the scenes of a figure after the page is ready, and of a new value after a run.
            const kept = new Map();
            let hidden = false;
            const hide = () => Object.values(window.WGL?.scene_cache ?? {})
                .filter(scene => !kept.has(scene) && value.contains(scene.screen?.renderer.domElement))
                .forEach(scene => {
                    kept.set(scene, scene.visible.value);
                    scene.visible.value = false;
                });
            new MutationObserver(() => hidden && hide()).observe(value, { subtree: true, childList: true });
            window.addEventListener('lcm:slide-leave', () => {
                hidden = true;
                hide();
            });
            window.addEventListener('lcm:slide-enter', () => {
                hidden = false;
                kept.forEach((visible, scene) => { scene.visible.value = visible; });
                kept.clear();
            });
            output.setAttribute('aria-busy', 'false');
        }""")
    return Bonito.jsrender(session, shell)
end

function (@main)(arguments)
    # A loop of a cell that does not allocate stops every other thread once a collection starts. The worker then reads
    # its input no more. The system ends it whatever its threads do. 1 is PR_SET_PDEATHSIG.
    Sys.islinux() && ccall(:prctl, Cint, (Cint, Culong), 1, Base.SIGKILL)
    prefix = ""
    position = 2
    while position <= length(arguments)
        option = arguments[position]
        if option == "--prefix"
            prefix = arguments[position + 1]
            position += 2
        else
            throw(ArgumentError("unknown option $option; the option is --prefix"))
        end
    end
    cells = [Cell(entry["source"], entry["autorun"], entry["echo"])
             for entry in JSON.parsefile(arguments[1])]
    log = open(Libc.dup(RawFD(2)))
    Base.CoreLogging.global_logger(Base.CoreLogging.ConsoleLogger(log))
    secret = ENV["PLAYGROUND_SECRET"]
    isempty(secret) &&
        error("the environment variable PLAYGROUND_SECRET is empty, and the worker starts only with a secret")
    server = Bonito.Server("127.0.0.1", 0; proxy_url = prefix,
        handler = context -> HTTP.header(context.request, "Playground-Secret") == secret ?
                             Bonito.HTTPServer.delegate(context) : HTTP.Response(403))
    queue = Channel{Tuple{Int, Cell, String}}(Inf)
    # A cell runs from the moment it joins the queue, behind the cells before it, until the worker sets its value. The
    # run evaluates the source that the cell joined the queue with, whatever source the page sends later.
    for (index, cell) in enumerate(cells)
        on(cell.source) do source
            cell.running[] = true
            put!(queue, (index, cell, source))
        end
        route!(server,
            "/cells/$index" => App(; title = "Julia cell $index") do
                shown = Cell(cell.source[], cell.autorun, cell.echo)
                on(shown.source) do source
                    shown.running[] = true
                    put!(queue, (index, shown, source))
                end
                if shown.autorun
                    ran = Base.Event()
                    on(running -> running || notify(ran), shown.running)
                    notify(shown.source)
                    wait(ran)
                end
                return shown
            end)
    end
    @info "Bonito $(pkgversion(Bonito))"
    # The server reads the two lines of the protocol on the standard output of the worker. What the worker prints
    # besides goes to its log.
    parent = open(Libc.dup(RawFD(1)))
    redirect_stdout(log)
    println(parent, "ready ", server.port)
    flush(parent)
    Threads.@spawn :default for (index, cell, source) in queue
        try
            # A run of the same cell that ended just before this one set `running` to false.
            cell.running[] = true
            # A run of a cell of `cells`, at the start, has no page. Its output goes to the log.
            cell === cells[index] && @info "cell $index of $(length(cells)) runs"
            pipe = Pipe()
            # The prints and logs of the cell, then its value or its error, form one stream. The stream has the colors,
            # the limits and the width of the REPL. The rows are those of an output that is not a terminal.
            stream = IOContext(pipe, :color => true, :limit => true, :displaysize => (
                24, cell.columns[]))
            pending = IOBuffer()
            forwarding = @async try
                printed = 0
                while true
                    bytes = readavailable(pipe)
                    count = min(length(bytes), 1_048_576 - printed)
                    count > 0 && write(pending, view(bytes, 1:count))
                    count > 0 && cell === cells[index] && write(log, view(bytes, 1:count))
                    count < length(bytes) && printed <= 1_048_576 &&
                        write(pending, "\n[output truncated after 1 MiB]\n")
                    printed += length(bytes)
                    eof(pipe) && break
                end
                printed
            catch error
                # The pipe has no reader from here on. A print of the cell would wait on a full pipe, and fails at
                # once on a closed one.
                close(pipe.out)
                cell.output[] *= "\n[output forwarding failed: $(sprint(showerror, error))]\n"
                rethrow()
            end
            # The page hears of new output every 50 ms at most, and once more when the forwarding ends. Until the
            # first bytes of a run, the page shows the output of the run before, and those bytes replace it.
            showing = @async begin
                replaced = false
                while true
                    ended = istaskdone(forwarding)
                    if Base.position(pending) > 0
                        text = String(take!(pending))
                        cell.output[] = replaced ? cell.output[] * text : text
                        replaced = true
                    end
                    ended && break
                    sleep(0.05)
                end
            end
            seconds = @elapsed value = try
                result = redirect_stdout(stream) do
                    redirect_stderr(stream) do
                        Base.CoreLogging.with_logger(Base.CoreLogging.ConsoleLogger(stream)) do
                            include_string(REPL.softscope, Main, source, "cell $index")
                        end
                    end
                end
                # The REPL does not show a value after a final semicolon, or for the value nothing. A value that
                # Julia shows as HTML or as an image is Bonito's to render. Any other prints as the REPL prints it, at
                # the end of the stream.
                if endswith(rstrip(source), ";") || result === nothing
                    DOM.span()
                elseif any(mime -> Base.invokelatest(showable, mime, result),
                    MIME.(("text/html", "image/svg+xml", "image/png", "image/jpeg")))
                    result
                else
                    Base.invokelatest(show, stream, MIME"text/plain"(), result)
                    DOM.span()
                end
            catch thrown
                # The REPL prints the error that `include_string` wraps in a LoadError, and the frames down to the
                # cell's own line, muted.
                trace = stacktrace(catch_backtrace())
                last = findlast(frame -> String(frame.file) == "cell $index", trace)
                frames = last === nothing ? empty(trace) : trace[1:last]
                cause = thrown isa LoadError ? thrown.error : thrown
                printstyled(stream, "ERROR: "; bold = true, color = :light_red)
                Base.invokelatest(showerror, stream, cause)
                printstyled(stream, sprint(Base.show_backtrace, frames); color = :light_black)
                DOM.span()
            finally
                close(pipe.in)
                wait(forwarding)
                close(pipe.out)
                wait(showing)
            end
            fetch(forwarding) == 0 && (cell.output[] = "")
            cell.value[] = value
            cell.running[] = false
            if cell === cells[index]
                endswith(cell.output[], '\n') || isempty(cell.output[]) || println(log)
                @info "cell $index of $(length(cells)) ran in $(round(seconds; digits = 1)) s"
            end
        catch failure
            @error "cell $index failed outside its code" exception = (
                failure, catch_backtrace())
            try
                cell.output[] *= sprint(; context = :color => true) do io
                    isempty(cell.output[]) || println(io)
                    printstyled(io, "ERROR: "; bold = true, color = :light_red)
                    showerror(io, failure)
                end
                cell.value[] = DOM.span()
                cell.running[] = false
            catch unshown
                @error "the page of cell $index cannot show that failure" exception = (
                    unshown, catch_backtrace())
            end
        end
    end
    for cell in cells
        cell.autorun && notify(cell.source)
    end
    # The page of each cell waits for the run of its cell, behind the runs at the start, and Bonito renders its value.
    # The main task reads the input meanwhile, so the end of the input ends the worker whatever the warm-up does.
    @async begin
        for index in eachindex(cells)
            try
                seconds = @elapsed HTTP.get("http://127.0.0.1:$(server.port)/cells/$index",
                    ["Playground-Secret" => secret]; retry = false)
                @info "the page of cell $index of $(length(cells)) served in $(round(seconds; digits = 1)) s"
            catch failure
                @error "the page of cell $index failed" exception = (
                    failure, catch_backtrace())
            end
        end
        println(parent, "warm")
        flush(parent)
    end
    read(stdin)
    # Julia's exit waits until each thread stops at a safepoint. A loop that does not allocate never passes one. The
    # process ends here without Julia's exit hooks. The system closes its sockets and files.
    ccall(:_exit, Cvoid, (Cint,), 0)
end

# The workload serves the page of a cell on a loopback port, and the page sets the cell's source, as a browser does.
# Bonito's `serve_workload` speaks the page's protocol over a WebSocket. `cleanup_globals` then closes Bonito's server,
# and the precompilation ends.
@compile_workload begin
    cell = Cell("x = 1 + 1", true, true)
    Bonito.serve_workload(App(() -> cell); updates = [cell.source => "x = 2 + 2"])
    Bonito.cleanup_globals()
    precompile(main, (Vector{String},))
end

end
