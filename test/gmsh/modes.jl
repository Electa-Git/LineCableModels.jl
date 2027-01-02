using Gmsh: Gmsh
using GetDP_jll: GetDP_jll
using LinearAlgebra: Diagonal, norm, opnorm

@testset "Gmsh modes" begin
    reference = Dict(REFERENCES)["overhead_bare_wires"]
    problem = LineParametersProblem(reference.system, reference.earth;
        temperature = reference.temperature, frequencies = [1.0e4, 1.2e4])
    mktempdir() do folder
        cd(folder) do
            # With a formula in the slot `modes`, the finite-element computation gives the
            # line in its modes. Under a prescribed Γ, the line parameters are those of the
            # regular computation at the point, each from a run of its own. The modes are
            # eigenpairs of `Y Z`.
            regular = compute(problem, FEM(; Γ = 0); workers = 1)
            prescribed = compute(problem, FEM(; modes = :fan2009, Γ = 0); workers = 1)
            @test prescribed isa PropagationParameters
            @test prescribed.parameters.frequencies == problem.frequencies
            @test isapprox(prescribed.parameters.Z, regular.Z; rtol = 1e-6)
            @test isapprox(prescribed.parameters.Y, regular.Y; rtol = 1e-6)
            for k in eachindex(problem.frequencies)
                A = prescribed.parameters.Y[:, :, k] * prescribed.parameters.Z[:, :, k]
                Ti = prescribed.roots.Ti[:, :, k]
                Γ = prescribed.roots.Γ[:, k]
                @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-8 * opnorm(A) * norm(Ti)
            end
            # Where the loop solves Γ, the slot takes `:fan2009` alone. The computation refuses
            # the other formulas before its first run.
            for id in (:chrysochos2014, :vieira2026, :wedepohl1996)
                @test_throws "with no Γ prescribed, the modes take :fan2009" compute(
                    problem,
                    FEM(; modes = id); workers = 1)
            end
            # Where none is prescribed, the modes solve Γ from the finite-element runs alone.
            # The coaxial formulation solves the same line by its formulas. At 10 and 20 kHz
            # the roots of the two differ by at most 2.7e-4, and `Z` by 1.4e-3.
            solved = compute(problem, FEM(; modes = :fan2009); workers = 1,
                keep_run_directory = true)
            analytical = compute(problem, CoaxialFormulation(; modes = :fan2009))
            @test solved.parameters.frequencies == problem.frequencies
            @test !any(isnan, solved.roots.Γ)
            @test isapprox(solved.roots.Γ, analytical.roots.Γ; rtol = 1e-3)
            @test isapprox(solved.parameters.Z, analytical.parameters.Z; rtol = 5e-3)
            # Each evaluation of the loop is one sample on the run directory of the
            # computation, and no sample runs twice. The search of a mode steps by Newton's
            # method on the derivative of its run, at the transverse wavenumbers of its
            # start. This computation takes 11 samples.
            path = only(readdir(
                joinpath(folder, ".linecablemodels", "fem", problem.system.id); join = true))
            @test length(readdir(joinpath(path, "mesh"))) <= 11
            # At these roots the loop continues the principal transverse wavenumbers, which the
            # regular run takes. The regular run at each root then solves the modal equation of
            # its frequency, within the `rtol` of the loop, 1e-5, of its terms.
            for k in eachindex(problem.frequencies), mode in 1:2

                Γ = solved.roots.Γ[mode, k]
                q = solved.roots.Ti[:, mode, k]
                regular = compute(
                    LineParametersProblem(reference.system, reference.earth;
                        temperature = reference.temperature,
                        frequencies = problem.frequencies[k:k]),
                    FEM(; Γ); workers = 1)
                Z, Y = regular.Z[:, :, 1], regular.Y[:, :, 1]
                @test norm(Z * q - Γ^2 * (Y \ q)) <=
                      1e-5 * (opnorm(Z) + abs(Γ^2) * opnorm(inv(Y))) * norm(q)
            end
        end
    end
    # The wires of this line form three phases and an earth wire, 1 m deep in earth of 1000 Ω·m. The third
    # phase is a bundle of two wires. At 10 kHz the roots differ from those of the coaxial formulation by
    # 1.6e-4, `Z` by 5.5e-4 and `Y` by 1.9e-3. Without the reduction of `P` to the bundles, the roots
    # differ by 6.0e-2 and `Y` by 0.18.
    @testset "the modes of a buried line with a bundle" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Solid(:core_metal, Circular(0.0425), copper)))
        system = build(CableSystem, fill(wire, 5),
            [Placement(0.0, -1.0), Placement(1.0, -1.0), Placement(2.0, -1.0),
                Placement(2.0, -1.5), Placement(1.0, -2.0)];
            connections = [
                [:core => 1], [:core => 2], [:core => 3], [:core => 3], [:core => 4]],
            id = "buried-bundled")
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 1000.0, eps_r = 10.0));
            frequencies = [1.0e4])
        mktempdir() do folder
            cd(folder) do
                solved = compute(problem, FEM(; modes = :fan2009); workers = 1)
                analytical = compute(problem, CoaxialFormulation(; modes = :fan2009))
                @test solved.parameters.frequencies == problem.frequencies
                @test isapprox(solved.roots.Γ, analytical.roots.Γ; rtol = 1e-3)
                @test isapprox(solved.parameters.Z, analytical.parameters.Z; rtol = 5e-3)
                @test isapprox(solved.parameters.Y, analytical.parameters.Y; rtol = 5e-3)
            end
        end
    end
end
