using HTTP: HTTP
using JSON: JSON
using Test: @test, @testset
using quarto_jll: quarto

root = normpath(@__DIR__, "..")
playground = normpath(root, "..")

@testset "PlaygroundWorker" begin
    specimen = joinpath(playground, "test", "fixtures", "specimen")
    run(pipeline(`$(quarto()) render $(joinpath(specimen, "index.qmd")) -M engine:markdown`; stdout = devnull))
    # Cells 1 and 2 of the specimen have no frame, so only the start of the worker runs them. Cell 3 reads the Z of
    # cell 2. Marked autorun here, it runs before the worker serves its page.
    cells = JSON.parsefile(joinpath(
        playground, "_site", "test", "fixtures", "specimen", "cells.json"))
    cells[3]["autorun"] = true
    # The test finds the plot and the canvas probe by their source.
    plot = findfirst(cell -> occursin("Earth resistivity ρ", cell["source"]), cells)
    probe = findfirst(cell -> occursin("DOM.canvas", cell["source"]), cells)
    folder = mktempdir(@__DIR__)
    write(joinpath(folder, "cells.json"), JSON.json(cells))
    lists = [joinpath(@__DIR__, "fixtures", "cells.json"), joinpath(folder, "cells.json")]
    secret = ["Playground-Secret" => "a secret of the test"]
    logs = [Pipe() for list in lists]
    workers = [open(
                   pipeline(
                       addenv(
                           `$(Base.julia_cmd()) --threads=2,1 --project=$project -m PlaygroundWorker $list --prefix /live`,
                           "JULIA_LOAD_PATH" => "@:$root:@stdlib", "PLAYGROUND_SECRET" => secret[1][2]);
                       stderr = log),
                   "r+") for (project, list, log) in zip([root, specimen], lists, logs)]
    foreach(log -> close(log.in), logs)
    logged = [String[] for log in logs]
    printed = map(logs, logged) do log, lines
        @async begin
            for line in eachline(log; keep = true)
                push!(lines, line)
            end
            join(lines)
        end
    end
    try
        addresses = [replace(readline(worker), "ready " => "http://127.0.0.1:")
                     for worker in workers]
        fixture, presentation = addresses
        # The test requests its pages after the warm-up, whose runs would otherwise come between them.
        @testset "the worker prints warm once it has served the page of each cell, and logs each page" begin
            @test all(worker -> readline(worker) == "warm", workers)
            for (lines, count) in zip(logged, [9, length(cells)])
                @test timedwait(120) do
                    any(line -> occursin("the page of cell $count of $count served", line), lines)
                end == :ok
            end
        end
        @testset "the runs at the start write their output and their time to the log" begin
            @test any(line -> occursin("printed by cell 2", line), logged[1])
            @test any(line -> occursin(r"cell 2 of 9 ran in \d+\.\d s", line), logged[1])
        end
        # The text of a run stands in the pre of the output, inside the spans of its colors: (?:<[^>]+>)* passes them.
        # The first page of the fixture comes after the line, since during a run the line goes into that cell's output.
        @testset "a line that a task of a cell prints after the run reaches the log" begin
            @test timedwait(() -> "printed after the run\n" in logged[1], 120) == :ok
            @test occursin(r"<pre[^>]*>(?:<[^>]+>)*2(?:<[^>]+>)*</pre>",
                String(HTTP.get("$fixture/cells/1", secret).body))
        end
        @testset "the page of a cell holds the end of its output, then its value" begin
            page = String(HTTP.get("$fixture/cells/4", secret).body)
            @test occursin("\n99999\n100000\n5000050000", page)
        end
        timedwait(120; pollint = 0.5) do
            occursin("cell 3 fails", String(HTTP.get("$fixture/cells/3", secret).body))
        end
        pages = [String(HTTP.get("$fixture/cells/$index", secret).body) for index in 1:9]

        @testset "a value shows as the REPL prints it, in the pre of the output" begin
            @test occursin(r"<pre[^>]*>(?:<[^>]+>)*2(?:<[^>]+>)*</pre>", pages[1])
            @test !any(page -> occursin("text-plain", page), pages)
        end
        @testset "printed output is captured" begin
            @test occursin("printed by cell 2", pages[2])
        end
        @testset "a definition of cell 1 is read by cell 2" begin
            @test occursin(r"printed by cell 2\n5(?:<[^>]+>)*</pre>", pages[2])
        end
        @testset "an error shows ERROR:, its message and the line of the cell, with no frame of the worker" begin
            @test occursin(
                r"<span class=\"sgr91\"><span class=\"sgr1\">ERROR: </span></span>cell 3 fails\n", pages[3])
            @test occursin("<span class=\"sgr90\">   @ cell 3:2</span>", pages[3])
            @test !occursin("PlaygroundWorker.jl", pages[3])
            @test !occursin("LoadError", pages[3])
        end
        @testset "a 2×2 complex matrix shows its summary line and its two aligned rows in the pre" begin
            @test occursin(
                r"<pre[^>]*>(?:<[^>]+>)*2×2 Matrix\{ComplexF64\}:\n 0\.05\+0\.31im  0\.01\+0\.12im\n 0\.01\+0\.12im  0\.05\+0\.31im(?:<[^>]+>)*</pre>",
                pages[6])
        end
        @testset "a value with a text/latex form and no text/html form shows its text/plain form" begin
            @test occursin(r"<pre[^>]*>(?:<[^>]+>)*Formula\(\)(?:<[^>]+>)*</pre>", pages[7])
            @test !occursin("katex", pages[7])
        end
        @testset "what a cell prints, what it logs and its value show in that order, the log as the REPL gives it" begin
            @test occursin(
                r"printed first\n<span class=\"sgr36\"><span class=\"sgr1\">\[ Info: </span></span>logged second\n21",
                pages[8])
        end
        @testset "a 100×100 matrix shows the REPL's ellipses within 80 columns, the width before a page gives one" begin
            text = replace(match(r"<pre[^>]*>(.*?)</pre>"s, pages[9]).captures[1], r"<[^>]+>" => "")
            @test all(mark -> occursin(mark, text), ["…", "⋮", "⋱"])
            @test all(line -> textwidth(line) <= 80, split(text, '\n'))
        end
        @testset "a second session runs the cell again" begin
            @test occursin(r"printed by cell 2\n7(?:<[^>]+>)*</pre>",
                String(HTTP.get("$fixture/cells/2", secret).body))
        end
        @testset "the specimen's plot renders for two sessions without an error" begin
            plots = [String(HTTP.get("$presentation/cells/$plot", secret).body)
                     for session in 1:2]
            @test all(page -> occursin("Earth resistivity ρ", page), plots)
            @test all(page -> occursin("WGLMakie", page), plots)
            @test !any(page -> occursin("ERROR: ", page), plots)
        end
        @testset "the canvas probe renders for two sessions without an error" begin
            probes = [String(HTTP.get("$presentation/cells/$probe", secret).body)
                      for session in 1:2]
            found = [match(r"data-session-id=\"([^\"]+)\"", page) for page in probes]
            @test all(session -> session !== nothing, found)
            @test found[1].captures[1] != found[2].captures[1]
            @test !any(page -> occursin("ERROR: ", page), probes)
        end
        @testset "the cells without a frame ran at the start, and cell 3 shows R and L from Z in a live frame's page" begin
            page = String(HTTP.get("$presentation/cells/3", secret).body)
            @test occursin(r"<pre[^>]*>(?:<[^>]+>)*\(R = 0\.05, L = 0\.000986", page)
            @test !occursin("ERROR: ", page)
            @test occursin("lc-widget-shell", page)
            @test occursin("lcm:child-ready", page)
            @test occursin(read(joinpath(@__DIR__, "..", "..", "assets", "theme.css"), String), page)
        end
        @testset "a request without the secret is refused" begin
            @test HTTP.get("$fixture/cells/1"; status_exception = false).status == 403
            @test HTTP.get("$fixture/cells/1", ["Playground-Secret" => "another"];
                status_exception = false).status == 403
        end
        @testset "an upgrade without the secret is refused" begin
            session = match(r"init_session\(\"([^\"]+)\"",
                String(HTTP.get("$fixture/cells/1", secret).body)).captures[1]
            socket = "$(replace(fixture, "http" => "ws"))/$session"
            refusal = try
                HTTP.WebSockets.open(ws -> "admitted", socket)
            catch error
                sprint(showerror, error)
            end
            @test refusal ==
                  "websocket closed with status 1002: websocket handshake failed: status 403"
            @test HTTP.WebSockets.open(ws -> !HTTP.WebSockets.isclosed(ws), socket; headers = secret)
        end
    finally
        for worker in workers
            close(worker.in)
            wait(worker)
        end
    end
    @testset "the worker ends with status 0 at the end of its input" begin
        @test all(success, workers)
    end
    @testset "the standard output of the worker holds its ready and warm lines and nothing else" begin
        @test all(worker -> read(worker, String) == "", workers)
    end
    @testset "the worker logs the version of Bonito it loaded" begin
        @test all(log -> occursin(r"Bonito \d+\.\d+\.\d+", fetch(log)), printed)
    end
    @testset "a worker with an empty secret does not start" begin
        errors = IOBuffer()
        process = run(pipeline(
            ignorestatus(addenv(
                `$(Base.julia_cmd()) --project=$root -m PlaygroundWorker $(lists[1])`,
                "JULIA_LOAD_PATH" => "@:$root:@stdlib", "PLAYGROUND_SECRET" => ""));
            stdout = devnull, stderr = errors))
        @test process.exitcode != 0
        @test occursin(
            "the environment variable PLAYGROUND_SECRET is empty, and the worker starts only with a secret",
            String(take!(errors)))
    end
    @testset "a worker whose cell loops ends within 5 s of the end of its input" begin
        mktempdir(@__DIR__) do folder
            list = joinpath(folder, "cells.json")
            # The log of a cell goes to its output. The cell writes the line through the global logger, to the log.
            write(list,
                """[{"index": 1, "slide": 1, "source": "Base.CoreLogging.with_logger(Base.CoreLogging.global_logger()) do\\n    @info \\"the cell loops\\"\\nend\\nwhile true end",
                     "autorun": true, "echo": false}]""")
            log = Pipe()
            worker = open(
                pipeline(
                    addenv(
                        `$(Base.julia_cmd()) --threads=2,1 --project=$root -m PlaygroundWorker $list --prefix /live`,
                        "JULIA_LOAD_PATH" => "@:$root:@stdlib", "PLAYGROUND_SECRET" => secret[1][2]);
                    stderr = log),
                "r+")
            close(log.in)
            try
                readline(worker)
                readuntil(log, "the cell loops")
                close(worker.in)
                @test timedwait(() -> process_exited(worker), 5) == :ok
            finally
                process_exited(worker) || kill(worker, Base.SIGKILL)
                wait(worker)
            end
            @test success(worker)
        end
    end
end
