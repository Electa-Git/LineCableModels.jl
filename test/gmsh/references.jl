# The reference systems against their finite-element rows: whether Gmsh and GetDP of this system
# mesh, solve and give the same answer. The rows have every tenth of the 101 frequencies, and
# this file solves at three of them, 0.1 Hz, 1 kHz and 1.6 MHz. It solves the Milliken conductor
# at 1 kHz alone, because GetDP takes 13 GB for it at 1.6 MHz and a machine of GitHub has 16 GB.
using Gmsh: Gmsh
using GetDP_jll: GetDP_jll
using LinearAlgebra: norm

@testset verbose=true "Gmsh references" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    formulation = FEM(; bundle = false, kron = false, transposition = false)
    # Bare wires in air, insulated wires in the earth, three cores in a magnetic pipe and a
    # sector. The other systems take one of these paths through Gmsh and GetDP.
    small = ("overhead_bare_wires", "two_insulated_wires", "three_cores_steel_pipe",
        "one_insulated_sector")
    solved = ENV["LINECABLEMODELS_FEM"] == "small" ?
             filter(case -> first(case) in small, REFERENCES) : REFERENCES
    @testset "$case" for (case, reference) in solved
        points = case == "milliken_solid_segments" ? [51] : [1, 51, 91]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = reference.frequencies[points])
        n, samples = length(problem.system.terminals), length(problem.frequencies)
        rows = Dict(quantity => fill(NaN * im, n, n, samples) for quantity in ("Z", "Y"))
        for line in eachline(joinpath(@__DIR__, "..", "references", case, "matrices.csv"))
            startswith(line, "fem,") || continue
            _, f, quantity, row, column, x, y = split(line, ',')
            k = findfirst(==(parse(Float64, f)), problem.frequencies)
            isnothing(k) && continue
            rows[quantity][parse(Int, row), parse(Int, column), k] = complex(
                parse(Float64, x), parse(Float64, y))
        end
        mktempdir() do folder
            cd(folder) do
                path = extension.directory(problem)
                @test dirname(path) == joinpath(pwd(), ".linecablemodels", "fem", case)
                @test occursin(r"^\d{8}-\d{6}-[a-z0-9]{4}$", basename(path))
                @test !ispath(path)
                result = compute(
                    problem, formulation; trace = true, keep_run_directory = true)
                @test result.frequencies == problem.frequencies
                @test result.terminals ==
                      ["cable:$k:$(terminal.name)"
                       for (k, design) in enumerate(problem.system.designs)
                       for terminal in terminals(design)]
                @test result.line_length == problem.system.line_length
                # Gmsh decides on the mesh in floating point, so that a build is the system and the
                # versions of Gmsh and GetDP. The rows are from one build. The others were at most
                # 6e-4 of the largest diagonal entry away: macOS on both processors, Windows, and
                # an older Gmsh on Linux.
                for (quantity, computed) in (("Z", result.Z), ("Y", result.Y))
                    fem = rows[quantity]
                    @testset "$quantity f=$f Hz" for (k, f) in
                                                     enumerate(problem.frequencies)
                        @test maximum(abs, computed[:, :, k] - fem[:, :, k]) <=
                              1e-3 * maximum(abs(fem[i, i, k]) for i in 1:n)
                    end
                end
                @test size(result.trace.Z) == size(result.trace.P) == (n, n, samples)
                # Without reductions, the trace has the series impedances of the result and
                # the potential coefficients in m/F, with Y = s P⁻¹.
                @test result.trace.Z == result.Z
                for (k, f) in enumerate(problem.frequencies)
                    s = 2π * f * im
                    @test norm(result.Y[:, :, k] - s * inv(result.trace.P[:, :, k])) <=
                          1e-12 * norm(result.Y[:, :, k])
                end
                # The backend does not split the finite-element solution into the matrices
                # inside the cables and those of the earth return.
                @test all(isempty,
                    (result.trace.Zin, result.trace.Pin, result.trace.Zg, result.trace.Pg))
                retained = only(readdir(dirname(path); join = true))
                for name in
                    (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
                    "logs", "work")
                    @test isdir(joinpath(retained, name))
                end
                sources = readdir(joinpath(@__DIR__, "..", "..", "ext",
                    "LineCableModelsGmshExt", "getdp"))
                @test readdir(joinpath(retained, "input", "getdp")) == sources
                for name in ("model_data.pro", "physical.geo")
                    @test isfile(joinpath(retained, "input", name))
                end
                # The run of samples without transverse wavenumbers does not write a derivative.
                @test readdir(joinpath(retained, "results")) == ["P.tsv", "Z.tsv", "jobs"]
                @test !any(endswith(r"-d[ZP]\.tsv"),
                    readdir(joinpath(retained, "results", "jobs")))
                for k in eachindex(problem.frequencies)
                    index = lpad(k, 4, '0')
                    @test isfile(joinpath(retained, "mesh", "sample-$index.msh"))
                    @test isfile(joinpath(retained, "logs", "sample-$index-gmsh.log"))
                    @test isfile(joinpath(retained, "logs", "sample-$index-getdp.log"))
                    for b in 1:n, suffix in ("-Z.tsv", "-P.tsv")

                        basis = lpad(b, 4, '0')
                        @test isfile(joinpath(retained, "results", "jobs",
                            "getdp-s$index-b$basis$suffix"))
                    end
                end
                @test isempty(readdir(joinpath(retained, "work")))
            end
        end
    end
    @testset "a run without a trace leaves no folder" begin
        reference = Dict(REFERENCES)["overhead_bare_wires"]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = reference.frequencies[1:1])
        mktempdir() do folder
            cd(folder) do
                result = compute(
                    problem, formulation; trace = false, keep_run_directory = false)
                @test size(result.trace.Z) == (0, 0, 0)
                @test size(result.trace.P) == (0, 0, 0)
                @test isempty(readdir(joinpath(folder, ".linecablemodels", "fem")))
            end
        end
    end
end
