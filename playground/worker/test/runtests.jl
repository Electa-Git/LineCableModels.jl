using HTTP: HTTP
using JSON: JSON
using Test: @test, @testset
using quarto_jll: quarto

root = normpath(@__DIR__, "..")
playground = normpath(root, "..")

@testset "PlaygroundWorker" begin
    specimen = joinpath(playground, "presentations", "specimen")
    run(pipeline(`$(quarto()) render $(joinpath(specimen, "index.qmd")) -M engine:markdown`; stdout = devnull))
    # Cells 1 and 2 of the specimen have no frame, so only the start of the worker runs them. Cell 3 reads the Z of
    # cell 2. Marked autorun here, it runs before the worker serves its page.
    cells = JSON.parsefile(joinpath(
        playground, "_site", "presentations", "specimen", "cells.json"))
    cells[3]["autorun"] = true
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
        # The first page of the fixture comes after the line, since during a run the line goes into that cell's output.
        @testset "a line that a task of a cell prints after the run reaches the log" begin
            @test timedwait(() -> "printed after the run\n" in logged[1], 120) == :ok
            @test occursin(r"<span class=\"text-plain\"[^>]*>2</span>",
                String(HTTP.get("$fixture/cells/1", secret).body))
        end
        @testset "the page of a cell holds the end of its output and its value" begin
            page = String(HTTP.get("$fixture/cells/4", secret).body)
            @test occursin("\n99999\n100000\n", page)
            @test occursin(r"<span class=\"text-plain\"[^>]*>5000050000</span>", page)
        end
        timedwait(120; pollint = 0.5) do
            occursin("cell 3 fails", String(HTTP.get("$fixture/cells/3", secret).body))
        end
        pages = [String(HTTP.get("$fixture/cells/$index", secret).body) for index in 1:3]

        @testset "a value shows" begin
            @test occursin(r"<span class=\"text-plain\"[^>]*>2</span>", pages[1])
        end
        @testset "printed output is captured" begin
            @test occursin("printed by cell 2", pages[2])
        end
        @testset "a definition of cell 1 is read by cell 2" begin
            @test occursin(r"<span class=\"text-plain\"[^>]*>5</span>", pages[2])
        end
        @testset "an error shows its message and the line of the cell" begin
            @test occursin("cell 3 fails", pages[3])
            @test occursin("cell 3:2", pages[3])
            @test !occursin("PlaygroundWorker.jl", pages[3])
        end
        @testset "a second session runs the cell again" begin
            @test occursin(r"<span class=\"text-plain\"[^>]*>7</span>",
                String(HTTP.get("$fixture/cells/2", secret).body))
        end
        @testset "the specimen's plot renders for two sessions without an error" begin
            plots = [String(HTTP.get("$presentation/cells/4", secret).body)
                     for session in 1:2]
            @test all(page -> occursin("Earth resistivity ρ", page), plots)
            @test all(page -> occursin("WGLMakie", page), plots)
            @test !any(page -> occursin("--lc-danger", page), plots)
        end
        @testset "the canvas probe renders for two sessions without an error" begin
            probes = [String(HTTP.get("$presentation/cells/5", secret).body)
                      for session in 1:2]
            found = [match(r"data-session-id=\"([^\"]+)\"", page) for page in probes]
            @test all(session -> session !== nothing, found)
            @test found[1].captures[1] != found[2].captures[1]
            @test !any(page -> occursin("--lc-danger", page), probes)
        end
        @testset "the cells without a frame ran at the start, and cell 3 shows R and L from Z in a live frame's page" begin
            page = String(HTTP.get("$presentation/cells/3", secret).body)
            # Bonito writes the parentheses and the equal signs as character references.
            @test occursin("&#40;R &#61; 0.05, L &#61; 0.000986", page)
            @test !occursin("--lc-danger", page)
            @test occursin("lc-widget-shell", page)
            @test occursin("lcm:child-ready", page)
            @test occursin(r"href=\"/live/assets/[0-9a-f]+-brand\.css\"", page)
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
    @testset "the standard output of the worker holds its ready line and nothing else" begin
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
            write(list,
                """[{"index": 1, "slide": 1, "source": "@info \\"the cell loops\\"\\nwhile true end",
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
