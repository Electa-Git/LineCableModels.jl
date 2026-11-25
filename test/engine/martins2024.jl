using SpecialFunctions: besselk

@testset "Engine martins2024 earth" begin
    Engine = LineCableModels.Engine
    μ₀ = 4π * 1e-7
    reference = Dict(REFERENCES)["mixed_bare_wires"]
    section = (integral = (rtol = 1e-11,),)
    formulation = CoaxialFormulation(
        earth_impedance = (air = :wise1934, earth = :xue2018,
            mixed = :martins2024 => section),
        earth_admittance = (air = :wise1948, earth = :xue2018,
            mixed = :martins2024 => section))
    problem = LineParametersProblem(reference.system, homogeneous(rho = 100, eps_r = 10);
        frequencies = [1e3, 1e6])
    result = compute(problem, formulation; trace = true)
    for k in eachindex(problem.frequencies)
        @test isfinite(result.trace.Zg[1, 2, k])
        @test isfinite(result.trace.Pg[1, 2, k])
        @test result.trace.Zg[1, 2, k] == result.trace.Zg[2, 1, k]
        @test result.trace.Pg[1, 2, k] == result.trace.Pg[2, 1, k]
    end
    @test (@inferred compute(problem, formulation)) isa Engine.LineParameters

    design = reference.system.designs[1]
    placements = [Placement(0.0, 5.0), Placement(1.0, -0.5)]
    results = map((placements, reverse(placements))) do locations
        system = build(CableSystem, [design, design], locations;
            connections = [(core = 1,), (core = 2,)], id = "uneven", line_length = 1.0)
        compute(
            LineParametersProblem(system, problem.earth;
                frequencies = problem.frequencies),
            formulation; trace = true)
    end
    for k in eachindex(problem.frequencies)
        @test results[1].trace.Zg[1, 2, k] == results[1].trace.Zg[2, 1, k] ==
              results[2].trace.Zg[1, 2, k] == results[2].trace.Zg[2, 1, k]
        @test results[1].trace.Pg[1, 2, k] == results[1].trace.Pg[2, 1, k] ==
              results[2].trace.Pg[1, 2, k] == results[2].trace.Pg[2, 1, k]
    end

    @testset "Pollaczek limit" begin
        # At 1 Hz and 0.1 Ω m, ω ε₀ / σ₂ is 5.56e-12 for both displacement terms (εr = 1).
        low = LineParametersProblem(reference.system, homogeneous(rho = 0.1);
            frequencies = [1.0])
        classical = CoaxialFormulation(
            earth_impedance = (air = :wise1934, earth = :pollaczek1926 => section,
                mixed = :pollaczek1926 => section),
            earth_admittance = (air = :wise1948, earth = :xue2018,
                mixed = :martins2024 => section))
        result = compute(low, formulation; trace = true)
        target = compute(low, classical; trace = true)
        @test isapprox(result.trace.Zg[1, 2, 1], target.trace.Zg[1, 2, 1]; rtol = 1e-9)

        # Suppress both displacement currents for the exact limiting comparison.
        input = Engine.CoaxialInput(low, formulation.options)
        buffers = Engine.initialize_buffers(formulation, low, input)
        buffers.earth.ŷ .= (0.0, inv(low.earth.layers[2].rho))
        s = im * (2π * only(low.frequencies))
        buffers.earth.ẑ .= s * μ₀
        buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- buffers.Γx[]^2)
        Z = formulation.earth_impedance.mixed(Val(:Z), 1, 2,
            buffers, input, low.earth.layers, s)
        Z₀ = classical.earth_impedance.mixed(Val(:Z), 1, 2,
            buffers, input, low.earth.layers, s)
        # Each integral requests rtol = 1e-11.
        @test isapprox(Z, Z₀; rtol = 5e-11)
    end

    @testset "identical media with longitudinal propagation" begin
        # With identical media the mixed kernels reduce to K₀(κ D)/(2π).
        # Distinct Γ values check that the callable reads the wavenumber of the point.
        input = Engine.CoaxialInput(problem, formulation.options)
        buffers = Engine.initialize_buffers(formulation, problem, input)
        Γ = [0.03 + 0.02im, 0.3 + 0.1im]
        formula = formulation.earth_impedance.mixed
        for (k, frequency) in enumerate(problem.frequencies)
            s = im * (2π * frequency)
            buffers.earth.ẑ .= s * 2μ₀
            buffers.Γx[] = Γ[k]
            σ̃ = 0.01 + s * Engine.ε₀ * 10
            buffers.earth.ŷ .= σ̃
            buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- buffers.Γx[]^2)
            κ = sqrt(s * 2μ₀ * σ̃ - buffers.Γx[]^2)
            target = besselk(0, κ * sqrt(5.0)) / (2π)
            for (i, j) in ((1, 2), (2, 1))
                @test isapprox(
                    formula(Val(:Z), i, j, buffers,
                        input, problem.earth.layers, s),
                    s * 2μ₀ * target;
                    rtol = 5e-11)
                @test isapprox(
                    formula(Val(:P), i, j, buffers,
                        input, problem.earth.layers, s),
                    s / σ̃ * target;
                    rtol = 5e-11)
            end
        end
    end

    for slot in (:earth_impedance, :earth_admittance)
        @test_throws "treats no pair of a receiver in the air and a source in the air" compute(
            reference, CoaxialFormulation(; slot => :martins2024))
        @test_throws "treats no pair of a receiver in the earth and a source in the earth" compute(
            Dict(REFERENCES)["two_bare_wires"], CoaxialFormulation(; slot => :martins2024))
    end
    @test_throws ArgumentError CoaxialFormulation(
        earth_impedance = (mixed = :martins2024 => (integral = (rtol = -1.0,),)))
end
