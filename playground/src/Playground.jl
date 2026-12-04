"""
    Playground

Render the presentations of the folders in its arguments and serve their site: the landing page at `/` and each
presentation at `/presentations/<name>/`. A presentation is a subfolder, with an `index.qmd`, of one of these
folders. Run it with `julia --project=playground -m Playground [folder...]`. Without a folder, it serves
`presentations/` of this package. The options are `--host` (default `127.0.0.1`), `--port` (default `8080`) and
`--no-render`, which serves the site of the last render. Ctrl-C ends the server, and with it the process of each
presentation.

Each presentation's cells run in a Julia process of their own, a [`Presentation`](@ref). `GET /api/presentations`
answers the state of each presentation's process, `stopped`, `starting` or `running`, and how many times it
started. A process is `running` once it has served the page of each cell, and from then on it serves a page without
compiling. `POST /api/presentations/<name>/restart` ends the process and starts it again. The HTTP requests and
the WebSocket connections under `/presentations/<name>/live/` go to the presentation's process with that prefix
removed. The first of them starts the process. While the process starts, or after it stopped, they get a page that
says so and reloads once the process runs.

The server answers only the requests whose `Host` is its own address. That is the value of `--host` with the port
and, when that value is `127.0.0.1`, `localhost` or `::1`, each of the three with the port. Every other `Host` gets
403, and so does a `POST` whose `Origin` is not the server's own. With `--host 0.0.0.0` the server answers nothing:
to serve other machines, `--host` takes this machine's address.
"""
module Playground

using HTTP: HTTP
using JSON: JSON
using PrecompileTools: @compile_workload
using Random: RandomDevice
using quarto_jll: quarto_jll

"""
    Presentation(folder)

The Julia process that evaluates the cells of the presentation in `folder` and serves them on `127.0.0.1:<port>`.
The presentation's name is the name of its folder. The process runs `PlaygroundWorker` on the presentation's
`cells.json` in `_site/presentations/<name>/`, with `folder` as its project when it holds a `Project.toml`, and the
worker's own project otherwise. The constructor returns once the process listens. Each line that the process
writes to its error stream appears on this one, prefixed by the name. The file `log.txt` beside `cells.json` contains
the lines of the last start. When the process ends before it listens, the constructor fails with the last 20 lines.

Once it listens, the process serves the page of each cell once and then writes `warm`: from then on a page is
served without compiling. The field `warm` is the task that reads that line.

The process ends at once when its input closes, whatever its cells run: [`close`](@ref) closes it, and so does the
end of this process. A loop of a cell that does not allocate can stop the other threads of the process. The process
then reads its input no more. In that case `close` kills it after 1 s, and on Linux the system kills it when this
process ends.

The process gets a secret, drawn for it, in the environment variable `PLAYGROUND_SECRET`. It refuses the requests
whose header `Playground-Secret` does not hold the secret.
"""
struct Presentation
    name::String
    process::Base.Process
    port::Int
    secret::String
    warm::Task

    function Presentation(folder::String)
        root = pkgdir(@__MODULE__)
        name = basename(folder)
        worker = joinpath(root, "worker")
        project = isfile(joinpath(folder, "Project.toml")) ? folder : worker
        cells = joinpath(root, "_site", "presentations", name, "cells.json")
        log = joinpath(dirname(cells), "log.txt")
        command = `$(Base.julia_cmd()) --startup-file=no --threads=2,1 --project=$project
                   -m PlaygroundWorker $cells --prefix /presentations/$name/live`
        secret = bytes2hex(rand(RandomDevice(), UInt8, 32))
        environment = addenv(
            command, "JULIA_LOAD_PATH" => "@:$worker:@stdlib", "PLAYGROUND_SECRET" => secret)
        errors = Pipe()
        process = open(pipeline(environment; stderr = errors), "r+")
        close(errors.in)
        forwarding = @async open(log, "w") do file
            for line in eachline(errors)
                println(stderr, name, ": ", line)
                println(file, line)
                flush(file)
            end
        end
        line = readline(process)
        if !startswith(line, "ready ")
            wait(process)
            wait(forwarding)
            error("the process of $name ended before it was ready:\n", join(last(readlines(log), 20), '\n'))
        end
        return new(name, process, parse(Int, line[7:end]), secret, @async readline(process))
    end
end

"""
    close(presentation::Presentation)

Close the input of the presentation's process and wait for the process to end. After 1 s, kill it.
"""
function Base.close(presentation::Presentation)
    close(presentation.process.in)
    timedwait(() -> process_exited(presentation.process), 1)
    process_exited(presentation.process) || kill(presentation.process, Base.SIGKILL)
    wait(presentation.process)
    return
end

"""
    isopen(presentation::Presentation)

Whether the presentation's process runs.
"""
Base.isopen(presentation::Presentation) = process_running(presentation.process)

"""
    Site(folder, presentations, addresses)

The site that the server serves: the files of `folder`, and for each name of `presentations` the process of the
presentation in its folder. `HTTP.listen` calls a `Site` with the stream of each message that the server receives.
The site answers as [`Playground`](@ref) describes, with `addresses` as the server's own addresses. Its first message
under `/presentations/<name>/live/` starts the process of that presentation.
"""
struct Site{R <: HTTP.Router}
    presentations::Dict{String, String}
    addresses::Vector{String}
    started::Dict{String, Task}
    starts::Dict{String, Int}
    guard::ReentrantLock
    router::R
end

function Site(folder::String, presentations::Dict{String, String}, addresses::Vector{String})
    root = pkgdir(@__MODULE__)
    started = Dict{String, Task}()
    starts = Dict(name => 0 for name in keys(presentations))
    guard = ReentrantLock()
    router = HTTP.Router(HTTP.streamhandler(HTTP.fileserver(folder)))
    HTTP.register!(router,
        "GET",
        "/api/presentations",
        HTTP.streamhandler() do _
            states = lock(guard) do
                Dict(map(collect(keys(presentations))) do name
                    if !haskey(started, name)
                        name => Dict("state" => "stopped", "starts" => starts[name])
                    elseif !istaskdone(started[name])
                        name => Dict("state" => "starting", "starts" => starts[name])
                    elseif istaskfailed(started[name])
                        name => Dict("state" => "stopped", "starts" => starts[name],
                            "error" => sprint(showerror, started[name].exception))
                    else
                        presentation = fetch(started[name])
                        name => Dict(
                            "state" => !isopen(presentation) ? "stopped" :
                                       istaskdone(presentation.warm) ? "running" :
                                       "starting",
                            "starts" => starts[name])
                    end
                end)
            end
            return HTTP.Response(200, ["Content-Type" => "application/json"], JSON.json(states))
        end)
    HTTP.register!(router,
        "POST",
        "/api/presentations/{name}/restart",
        HTTP.streamhandler() do request
            name = HTTP.getparam(request, "name")
            haskey(presentations, name) || return HTTP.Response(404)
            lock(guard) do
                previous = haskey(started, name) ? [started[name]] : Task[]
                starts[name] += 1
                started[name] = Threads.@spawn begin
                    waitall(previous; failfast = false, throw = false)
                    foreach(task -> istaskfailed(task) || close(fetch(task)), previous)
                    Presentation(presentations[name])
                end
            end
            return HTTP.Response(202)
        end)
    HTTP.register!(router, "/presentations/{name}/live/**") do stream
        name = HTTP.getparam(stream.message, "name")
        haskey(presentations, name) ||
            return HTTP.streamhandler(_ -> HTTP.Response(404))(stream)
        task = lock(guard) do
            get!(started, name) do
                starts[name] += 1
                Threads.@spawn Presentation(presentations[name])
            end
        end
        if !istaskdone(task) || istaskfailed(task) || !isopen(fetch(task))
            # The page joins the deck as a live view does: the lifecycle script sends the deck lcm:child-ready and the
            # class lc-widget-shell marks the page. It polls the state and reloads once the process runs.
            state = istaskdone(task) ? "stopped" : "starting"
            page = """
                <!doctype html>
                <html lang="en">
                <head>
                <meta charset="utf-8">
                <title>Julia $state</title>
                <style>
                $(read(joinpath(root, "assets", "theme.css"), String))
                body { margin: 0; color: var(--lc-muted);
                       font: 14px/1.4 Lato, -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }
                .lc-widget-shell { display: grid; place-content: center; min-height: 100vh; padding: 0 1em; }
                pre { color: var(--lc-danger); white-space: pre-wrap; }
                </style>
                </head>
                <body>
                <div class="lc-widget-shell"><p>Julia $state</p><pre></pre></div>
                <script>$(read(joinpath(root, "worker", "src", "lifecycle.js"), String))</script>
                <script>
                setInterval(async () => {
                  try {
                    const presentation = (await (await fetch('/api/presentations')).json())['$name'];
                    if (presentation.state === 'running') location.reload();
                    document.querySelector('p').textContent = 'Julia ' + presentation.state;
                    document.querySelector('pre').textContent = presentation.error || '';
                  } catch (_) { /* The next poll tries again. */ }
                }, 1000);
                </script>
                </body>
                </html>
                """
            return HTTP.streamhandler(_ -> HTTP.Response(
                503, ["Content-Type" => "text/html; charset=utf-8"], page))(stream)
        end
        presentation = fetch(task)
        worker = "127.0.0.1:$(presentation.port)" *
                 chopprefix(stream.message.target, "/presentations/$name/live")
        secret = "Playground-Secret" => presentation.secret
        HTTP.WebSockets.isupgrade(stream.message) ||
            return HTTP.streamhandler(request -> HTTP.request(
                request.method, "http://$worker", [request.headers; secret], request.body;
                decompress = false, redirect = false, retry = false, status_exception = false))(stream)
        HTTP.WebSockets.upgrade(stream; maxframesize = typemax(Int) ÷ 4,
            maxfragmentation = typemax(Int)) do browser
            HTTP.WebSockets.open("ws://$worker"; headers = [secret], redirect = false,
                maxframesize = typemax(Int) ÷ 4, maxfragmentation = typemax(Int)) do process
                directions = map(((browser, process), (process, browser))) do (from, to)
                    Threads.@spawn try
                        for message in from
                            HTTP.WebSockets.send(to, message)
                        end
                        close(to, from.closebody)
                    catch error
                        error isa HTTP.WebSockets.WebSocketError || rethrow()
                        close(to, error.message)
                    end
                end
                waitall(directions; failfast = false, throw = false)
            end
        end
    end
    return Site(presentations, addresses, started, starts, guard, router)
end

function (site::Site)(stream::HTTP.Stream)
    request = stream.message
    request.host in site.addresses &&
    (request.method != "POST" ||
     HTTP.header(request, "Origin") in ("", "http://$(request.host)")) ||
        return HTTP.streamhandler(_ -> HTTP.Response(403))(stream)
    return site.router(stream)
end

"""
    close(site::Site)

Wait until each process of the site has started, then close the process of each presentation.
"""
function Base.close(site::Site)
    tasks = lock(() -> collect(values(site.started)), site.guard)
    waitall(tasks; failfast = false, throw = false)
    foreach(task -> istaskfailed(task) || close(fetch(task)), tasks)
    return
end

function (@main)(arguments)
    # Under `julia -m`, Ctrl-C throws an InterruptException into whatever task runs, and the server goes on. With this
    # flag, Ctrl-C ends the process at once, as it ends a script.
    Base.exit_on_sigint(true)
    host = "127.0.0.1"
    port = 8080
    render = true
    folders = String[]
    position = 1
    while position <= length(arguments)
        option = arguments[position]
        if option == "--host"
            host = arguments[position + 1]
            position += 2
        elseif option == "--port"
            port = parse(Int, arguments[position + 1])
            position += 2
        elseif option == "--no-render"
            render = false
            position += 1
        elseif startswith(option, "--")
            throw(ArgumentError("unknown option $option; the options are --host, --port and --no-render"))
        else
            push!(folders, abspath(option))
            position += 1
        end
    end
    root = pkgdir(@__MODULE__)
    isempty(folders) && push!(folders, joinpath(root, "presentations"))
    presentations = Dict{String, String}()
    for parent in folders, name in readdir(parent)

        folder = joinpath(parent, name)
        isfile(joinpath(folder, "index.qmd")) || continue
        occursin(r"^[a-z0-9][a-z0-9-]*$", name) && !occursin("http", name) || error(
            "the presentation '$name' needs a name of lowercase letters, digits and hyphens that starts ",
            "with a letter or a digit and does not contain 'http': Bonito turns the first 'http' of the ",
            "address of its WebSocket into 'ws'")
        haskey(presentations, name) &&
            error("the presentation '$name' is in $(presentations[name]) and in $folder")
        presentations[name] = folder
    end
    site = joinpath(root, "_site")
    # Quarto finds the format lcm-deck only for a document inside the project with `_extensions/`. The render
    # puts the playground's own files and a copy of each presentation into one project, and writes its site to `_site`.
    if render
        mktempdir() do project
            for file in ("_quarto.yml", "index.qmd", "index.ejs",
                "index.css", "index.js", "assets", "_extensions")
                cp(joinpath(root, file), joinpath(project, file))
            end
            mkdir(joinpath(project, "presentations"))
            for (name, folder) in presentations
                cp(folder, joinpath(project, "presentations", name))
            end
            rm(site; recursive = true, force = true)
            run(`$(quarto_jll.quarto()) render $project -M engine:markdown --output-dir $site`)
        end
    end

    # Under DNS rebinding, a page of another site reaches this port with its own name in Host. Any page can post a
    # form to it. The relay adds the secret to what it passes on, so neither gets past the site's check.
    addresses = host in ("127.0.0.1", "localhost", "::1") ?
                ["localhost:$port", "127.0.0.1:$port", "[::1]:$port"] :
                [occursin(':', host) ? "[$host]:$port" : "$host:$port"]
    served = Site(site, presentations, addresses)
    try
        HTTP.listen(served, host, port)
    finally
        close(served)
    end
    return 0
end

# The precompile cache holds `main` and the answer of a site to a message. The workload serves a site of no
# presentation on a loopback port. It asks the site for the states of the processes and for a file, with a `Host` that
# the site answers.
precompile(main, (Vector{String},))
@compile_workload mktempdir() do folder
    write(joinpath(folder, "index.html"), "")
    site = Site(folder, Dict{String, String}(), ["localhost:0"])
    server = HTTP.listen!(site, "127.0.0.1", 0)
    try
        address = "http://127.0.0.1:$(HTTP.port(server))"
        HTTP.get("$address/api/presentations", ["Host" => "localhost:0"])
        HTTP.get("$address/", ["Host" => "localhost:0"])
    finally
        close(server)
    end
    close(site)
end

end
