using HTTP: HTTP
using JSON: JSON
using Playground: Playground
using Sockets: Sockets
using Test: @test, @testset
using quarto_jll: quarto

root = pkgdir(Playground)

@testset "Playground" begin
    @testset "julia -m Playground serves the landing page and the presentations" begin
        port, listener = Sockets.listenany(Sockets.localhost, 18094)
        close(listener)
        address = "http://127.0.0.1:$port"
        server = run(
            `$(Base.julia_cmd()) --project=$root -m Playground --port $port
             $(joinpath(root, "presentations")) $(joinpath(@__DIR__, "fixtures"))`; wait = false)
        try
            timedwait(600; pollint = 1) do
                process_exited(server) || try
                    HTTP.get(address; retry = false).status == 200
                catch
                    false
                end
            end
            @test process_running(server)

            landing = String(HTTP.get(address).body)
            @test occursin("href=\"./presentations/specimen/index.html\"", landing)
            @test occursin("href=\"./presentations/starter/index.html\"", landing)
            @test occursin("LCM presentation hostile specimen", landing)
            @test occursin("Presentation title", landing)
            # The sidebar lists the presentations under the headings of _quarto.yml, with the search field over them.
            @test occursin(r"<span class=\"menu-text\">Featured</span>", landing)
            @test occursin(r"<span class=\"menu-text\">All presentations</span>", landing)
            @test occursin("class=\"lcm-search\"", landing)
            @test HTTP.get("$address/index.js").status == 200

            specimen = String(HTTP.get("$address/presentations/specimen/").body)
            for name in ("localhost", "127.0.0.1", "[::1]")
                @test String(HTTP.get(address, ["Host" => "$name:$port"]).body) == landing
                @test String(HTTP.get("$address/presentations/specimen/", ["Host" => "$name:$port"]).body) ==
                      specimen
            end
            slides = split(specimen, "<section ")[2:end]
            slots = Dict(
                "full-canvas" => 1,
                "balanced" => 2,
                "feature-sidebar" => 2,
                "top-split" => 3,
                "dashboard-grid" => 4,
                "media-story" => 2
            )
            layouts = [layout.captures[1]
                       for slide in slides
                       for layout in eachmatch(r"data-lcm-layout=\"([^\"]+)\"", slide)]
            @test length(layouts) == 9
            @test Set(layouts) == Set(keys(slots))
            for slide in slides, layout in eachmatch(r"data-lcm-layout=\"([^\"]+)\"", slide)

                @test count(r"class=\"lcm-slot[ \"]", slide) == slots[layout.captures[1]]
            end
            notes = [note.captures[1]
                     for slide in slides
                     for note in eachmatch(r"data-lcm-math-target=\"([^\"]+)\"", slide)]
            @test Set(notes) == Set(["impedance-imag", "admittance-imag"])
            for slide in slides,
                note in eachmatch(r"data-lcm-math-target=\"([^\"]+)\"", slide)

                @test occursin("\\cssId{$(note.captures[1])}", slide)
            end

            cells = JSON.parse(String(HTTP.get("$address/presentations/specimen/cells.json").body))
            source = read(joinpath(@__DIR__, "fixtures", "specimen", "index.qmd"), String)
            blocks = collect(eachmatch(r"```\{\.julia \.lcm-cell([^}]*)\}\n(.*?)\n```"s, source))
            @test length(blocks) == 7
            @test [cell["source"] for cell in cells] ==
                  [block.captures[2] for block in blocks]
            @test [cell["index"] for cell in cells] == 1:length(blocks)
            @test [cell["slide"] for cell in cells] ==
                  [count(heading -> heading.offset < block.offset, eachmatch(r"^## "m, source))
                   for block in blocks]
            @test [cell["autorun"] for cell in cells] ==
                  [occursin("autorun=\"true\"", block.captures[1]) for block in blocks]
            @test [cell["echo"] for cell in cells] ==
                  [!occursin("echo=\"false\"", block.captures[1]) for block in blocks]
            # A cell that hides its source and ends in a semicolon has no value to show, and no frame.
            frames = collect(eachmatch(r"<iframe [^>]*data-lcm-src=\"live/cells/(\d+)\"[^>]*>", specimen))
            @test [parse(Int, frame.captures[1]) for frame in frames] == [3, 4, 5, 6, 7]
            @test !any(frame -> occursin(" src=", frame.match), frames)
            # The highlighted source of a cell has one line of markup per line of the source. The text of the slides
            # leaves out the scripts and the style sheets, which the page does not show.
            text = join(section.match
            for section in eachmatch(r"<section .*?</section>"s, specimen))
            text = replace(replace(text, r"<(script|style)\b.*?</\1>"s => ""), r"<[^>]*>" => "")
            text = replace(text, "&lt;" => "<", "&gt;" => ">",
                "&quot;" => "\"", "&#39;" => "'", "&amp;" => "&")
            shown = Set(strip.(split(text, '\n')))
            @test [line
                   for cell in cells
                   if !cell["echo"]
                   for line in strip.(split(cell["source"], '\n'))
                   if !isempty(line) && line in shown] == []

            # The citations of a presentation and its list of references take the style of IEEE. The list follows the
            # order of the first citations, and a citation gives the number of its entry in brackets, with its locator.
            armour = String(HTTP.get("$address/presentations/non-magnetic-armour/").body)
            @test [entry.captures[1]
                   for entry in
                       eachmatch(r"<div id=\"ref-([^\"]+)\" class=\"csl-entry\"", armour)] ==
                  ["bianchi1976", "iec60287_2006", "hatlo2024", "giussani2021"]
            @test [strip(number.captures[1])
                   for number in
                       eachmatch(r"<div class=\"csl-left-margin\">([^<]*)</div>", armour)] ==
                  ["[1]", "[2]", "[3]", "[4]"]
            @test occursin(r"data-cites=\"giussani2021\"><a [^>]*>\[4, Eq\. 8\]</a>", armour)

            live = "$address/presentations/specimen/live"
            @test HTTP.get("$live/cells/3", ["Host" => "other.example:$port"]; status_exception = false).status ==
                  403
            states = JSON.parse(String(HTTP.get("$address/api/presentations").body))
            @test states["specimen"] == Dict("state" => "stopped", "starts" => 0)
            @test states["starter"] == Dict("state" => "stopped", "starts" => 0)

            waiting = HTTP.get("$live/cells/3", ["Host" => "127.0.0.1:$port"]; status_exception = false)
            @test waiting.status == 503
            @test occursin("lc-widget-shell", String(copy(waiting.body)))
            @test occursin("Julia starting", String(waiting.body))
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"] ==
                  Dict("state" => "starting", "starts" => 1)
            timedwait(600; pollint = 1) do
                JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] !=
                "starting"
            end
            page = String(HTTP.get("$live/cells/3").body)
            @test occursin("lc-widget-shell", page)
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"] ==
                  Dict("state" => "running", "starts" => 1)
            # The process is running once it has served the page of each cell. Its log shows the runs at the start and
            # the pages served.
            log = String(HTTP.get("$address/presentations/specimen/log.txt").body)
            @test occursin(r"Bonito \d+\.\d+\.\d+", log)
            @test occursin(r"cell 1 of 7 ran in \d+\.\d s", log)
            @test occursin(r"the page of cell 7 of 7 served in \d+\.\d s", log)
            bundle = match(
                r"src=\"(/presentations/specimen/live/assets/[^\"]+-Bonito\.bundled\.js[^\"]*)\"", page)
            @test HTTP.get("$address$(bundle.captures[1])").status == 200
            @test HTTP.get("$address/presentations/unknown/live/cells/1"; status_exception = false).status ==
                  404
            closing = try
                HTTP.WebSockets.open(ws -> foreach(identity, ws),
                    "ws://127.0.0.1:$port/presentations/specimen/live/0")
                1000
            catch error
                error.message.code
            end
            @test closing == 4404
            refusal = try
                HTTP.WebSockets.open(ws -> foreach(identity, ws),
                    "ws://127.0.0.1:$port/presentations/specimen/live/0";
                    headers = [
                        "Host" => "other.example:$port", "Origin" => "http://other.example:$port"])
                "opened"
            catch error
                error.message.reason
            end
            @test refusal == "websocket handshake failed: status 403"

            @test HTTP.post("$address/api/presentations/specimen/restart",
                ["Origin" => "http://other.example"];
                status_exception = false).status == 403
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"] ==
                  Dict("state" => "running", "starts" => 1)
            @test HTTP.post("$address/api/presentations/specimen/restart").status == 202
            @test HTTP.post("$address/api/presentations/unknown/restart"; status_exception = false).status ==
                  404
            timedwait(600; pollint = 1) do
                JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] !=
                "starting"
            end
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"] ==
                  Dict("state" => "running", "starts" => 2)

            worker = parse(Int, readchomp(`pgrep -P $(getpid(server))`))
            run(`kill -9 $worker`)
            timedwait(10; pollint = 0.1) do
                JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] ==
                "stopped"
            end
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] ==
                  "stopped"
            @test HTTP.get("$address/presentations/specimen/").status == 200
            stopped = HTTP.get("$live/cells/3"; status_exception = false)
            @test stopped.status == 503
            @test occursin("Julia stopped", String(stopped.body))
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"] ==
                  Dict("state" => "stopped", "starts" => 2)

            @test HTTP.post("$address/api/presentations/specimen/restart", ["Origin" => address]).status ==
                  202
            timedwait(600; pollint = 1) do
                JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] !=
                "starting"
            end
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["specimen"]["state"] ==
                  "running"

            starter = "$address/presentations/starter"
            @test length(JSON.parse(String(HTTP.get("$starter/cells.json").body))) == 1
            # The first GET of a cell starts the process.
            HTTP.get("$starter/live/cells/1"; status_exception = false)
            timedwait(600; pollint = 1) do
                JSON.parse(String(HTTP.get("$address/api/presentations").body))["starter"]["state"] !=
                "starting"
            end
            @test JSON.parse(String(HTTP.get("$address/api/presentations").body))["starter"] ==
                  Dict("state" => "running", "starts" => 1)
            page = String(HTTP.get("$starter/live/cells/1").body)
            @test occursin("lc-widget-shell", page)
            @test occursin("<title>Julia cell 1</title>", page)

            workers = parse.(Int, readlines(`pgrep -P $(getpid(server))`))
            @test length(workers) == 2
            kill(server)
            wait(server)
            timedwait(() -> !any(worker -> isdir("/proc/$worker"), workers), 5; pollint = 0.1)
            @test !any(worker -> isdir("/proc/$worker"), workers)
        finally
            kill(server)
            wait(server)
        end
    end

    @testset "a presentation's process closes while it warms up" begin
        presentation = Playground.Presentation(joinpath(@__DIR__, "fixtures", "specimen"))
        @test !istaskdone(presentation.warm)
        @test @elapsed(close(presentation)) < 5
        @test !isopen(presentation)
    end

    @testset "a presentation's process warms up and refuses a request without its secret" begin
        presentation = Playground.Presentation(joinpath(@__DIR__, "fixtures", "specimen"))
        try
            @test fetch(presentation.warm) == "warm"
            cell = "http://127.0.0.1:$(presentation.port)/cells/1"
            @test HTTP.get(cell; status_exception = false).status == 403
            @test HTTP.get(cell, ["Playground-Secret" => presentation.secret]).status == 200
        finally
            @test @elapsed(close(presentation)) < 5
        end
        @test !isopen(presentation)
    end

    @testset "julia -m Playground refuses a presentation name the relay cannot carry" begin
        mktempdir() do folder
            mkdir(joinpath(folder, "Specimen_"))
            touch(joinpath(folder, "Specimen_", "index.qmd"))
            port, listener = Sockets.listenany(Sockets.localhost, 18094)
            close(listener)
            output = Pipe()
            command = `$(Base.julia_cmd()) --project=$root -m Playground --no-render --port $port $folder`
            process = run(pipeline(ignorestatus(command); stdout = output, stderr = output); wait = false)
            close(output.in)
            reading = @async read(output, String)
            try
                timedwait(() -> process_exited(process), 60; pollint = 0.1)
                @test process_exited(process)
            finally
                kill(process)
                wait(process)
            end
            @test process.exitcode != 0
            @test occursin(
                "the presentation 'Specimen_' needs a name of lowercase letters, digits and hyphens",
                fetch(reading))
        end
    end

    @testset "deck.lua refuses a deck it cannot lay out" begin
        refusals = [
            "unknown-layout.qmd" => "lcm-deck: unknown layout 'mosaic'",
            "missing-anchor.qmd" => "lcm-deck: missing \\cssId anchor for 'impedance-imag'",
            "anchor-elsewhere.qmd" => "lcm-deck: math note and anchor 'impedance-imag' must be on the same slide",
            "wrong-slots.qmd" => "lcm-deck: layout 'balanced' requires 2 direct .lcm-slot children; found 1",
            "julia-engine.qmd" => "lcm-deck: slide 'A slide': a {julia} block runs in Quarto's Julia engine; write a cell as {.julia .lcm-cell}",
            "cell-attribute.qmd" => "lcm-deck: slide 'A slide': a cell takes the attributes autorun and echo; found 'eval'",
            "cell-value.qmd" => "lcm-deck: slide 'A slide': the attribute autorun of a cell is true or false; found 'yes'",
            "cell-outside-slot.qmd" => "lcm-deck: slide 'A slide': a cell belongs inside a .lcm-slot",
            "cell-inside-math-note.qmd" => "lcm-deck: slide 'A slide': a cell belongs outside a .lcm-math-note",
            "cell-inside-speaker-notes.qmd" => "lcm-deck: slide 'A slide': a cell belongs outside the speaker notes",
            "cell-never-runs.qmd" => "lcm-deck: slide 'A slide': a cell with echo=\"false\" and a final ; has no frame, and runs only with autorun=\"true\""
        ]
        mktempdir(@__DIR__) do folder
            cp(joinpath(root, "_extensions"), joinpath(folder, "_extensions"))
            cp(joinpath(root, "assets"), joinpath(folder, "assets"))
            for (fixture, sentence) in refusals
                cp(joinpath(@__DIR__, "fixtures", fixture), joinpath(folder, fixture))
                output = IOBuffer()
                render = `$(quarto()) render $(joinpath(folder, fixture)) -M engine:markdown`
                process = run(pipeline(ignorestatus(render); stdout = output, stderr = output))
                @test process.exitcode != 0
                @test occursin(sentence, String(take!(output)))
            end
        end
    end

    @testset "no tracked name or line of the playground holds a refused word" begin
        # The brackets keep the words out of this file's own lines, which the check reads too.
        refused = r"c[o]ntract|pr[o]venance|b[o]undar"i
        files = readlines(`git -C $root ls-files`)
        @test filter(contains(refused), files) == String[]
        lines = [file => line
                 for file in files
                 for line in eachline(joinpath(root, file))
                 if contains(line, refused)]
        # Popper's option names the element whose box bounds the math note: geometry.
        @test lines == [file => line
               for file in ["_extensions/lcm-deck/math-notes.js"]
               for line in eachline(joinpath(root, file))
               if contains(line, r"options: \{ b[o]undary: stage, ")]
    end

    include("architecture.jl")
end
