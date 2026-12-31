using QuadGK: quadgk
using SpecialFunctions: besselk

@testset "Engine pettersson1999 earth" begin
    Engine = LineCableModels.Engine
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    wire = build(CableDesign, "wire",
        Terminal(:core, Solid(:core_metal, Circular(1e-3), copper)))
    frequencies = [1e3, 1e6]
    section = (integral = (rtol = 1e-11,),)
    formula = Engine.EarthReturn.Formula(Val(:pettersson1999); section...)
    earth = homogeneous(electric = (; rho = 100))

    @testset "equal-height mutual symmetry" begin
        system = build(
            CableSystem, [wire, wire], [Placement(0.0, 1.0), Placement(1.0, 1.0)];
            connections = [[:core => 1], [:core => 2]], id = "overhead", line_length = 1.0)
        problem = LineParametersProblem(system, earth; frequencies)
        for gamma in (0, EarthLayer(electric = (; rho = Inf, eps_r = 1.0201)))
            prescribed = Engine.EarthReturn.Formula(
                Val(:pettersson1999); section..., Γ = gamma)
            formulation = CoaxialFormulation(earth_impedance = prescribed,
                earth_admittance = prescribed)
            result = compute(problem, formulation; trace = true)
            for k in eachindex(frequencies)
                @test result.trace.Zg[1, 2, k] == result.trace.Zg[2, 1, k]
                @test result.trace.Pg[1, 2, k] == result.trace.Pg[2, 1, k]
            end
        end
    end

    @testset "Part I interface voltage in the filamentary limit" begin
        system = build(CableSystem, [wire], [Placement(0.0, 1.0)];
            connections = [[:core => 1]], id = "filament", line_length = 1.0)
        problem = LineParametersProblem(system, earth; frequencies)
        h, r = 1.0, 1e-3
        for gamma in (0, EarthLayer(electric = (; rho = Inf, eps_r = 1.0201)))
            prescribed = Engine.EarthReturn.Formula(
                Val(:pettersson1999); section..., Γ = gamma)
            formulation = CoaxialFormulation(earth_impedance = prescribed,
                earth_admittance = prescribed)
            result = compute(problem, formulation; trace = true)
            for (k, frequency) in enumerate(frequencies)
                s = im * 2π * frequency
                Γ = Engine.Γx(prescribed.options.Γ, s)
                σ₁, σ₂ = s * Engine.ε₀, 1 / 100 + s * Engine.ε₀
                κ₁² = s * Engine.μ₀ * σ₁ - Γ^2
                κ₂² = s * Engine.μ₀ * σ₂ - Γ^2
                Λ = besselk(0, sqrt(κ₁²) * r) - besselk(0, sqrt(κ₁²) * 2h)
                # Independent quadrature on a fixed 15-degree ray, rtol = 1e-12. It evaluates
                # the pair terms L, Φ and Θ of `Formula{:martins2026}` in their filament limit,
                # I₀ = J₀ = 1, each on its own.
                ζ = cis(π / 12)
                points = sort([0.0, abs(sqrt(κ₁²)), abs(sqrt(κ₂²)),
                    abs(sqrt(κ₂²) * σ₁ / σ₂), 1.0, 10.0, Inf])
                J = first(quadgk(
                    u -> begin
                        λ = ζ * u
                        a₁, a₂ = sqrt(λ^2 + κ₁²), sqrt(λ^2 + κ₂²)
                        ζ * exp(-2h * a₁) / (a₁ + a₂)
                    end, points...; rtol = 1e-12))
                M = first(quadgk(
                    u -> begin
                        λ = ζ * u
                        a₁, a₂ = sqrt(λ^2 + κ₁²), sqrt(λ^2 + κ₂²)
                        Δμ = Engine.μ₀ * (a₁ + a₂)
                        Δσ = σ₂ * a₁ + σ₁ * a₂
                        ζ * σ₁ * (Engine.μ₀ * a₁ + Engine.μ₀ * a₂) /
                        (Δμ * Δσ) * exp(-2h * a₁)
                    end,
                    points...;
                    rtol = 1e-12))
                Θ = first(quadgk(
                    u -> begin
                        λ = ζ * u
                        a₁, a₂ = sqrt(λ^2 + κ₁²), sqrt(λ^2 + κ₂²)
                        ζ * σ₁ * a₂ / (a₁ * (σ₂ * a₁ + σ₁ * a₂)) *
                        (exp(-h * a₁) - exp(-2h * a₁))
                    end,
                    points...;
                    rtol = 1e-12))
                L = Engine.μ₀ / (2π) * (Λ + 2J)
                Φ = s / (2π * σ₁) * (Λ + 2M)
                P = s / (2π * σ₁) * (Λ - 2Θ)
                Z = s * L + Γ^2 / s * (P - Φ)
                # Five times the feature's requested integral tolerance bounds the
                # combined coefficients. The independent integrals use a tolerance ten
                # times smaller.
                @test isapprox(result.trace.Zg[1, 1, k], Z; rtol = 5e-11)
                @test isapprox(result.trace.Pg[1, 1, k], P; rtol = 5e-11)
            end
        end
    end

    @testset "unequal-height axial-field reciprocity" begin
        system = build(
            CableSystem, [wire, wire], [Placement(0.0, 1.0), Placement(1.0, 2.0)];
            connections = [[:core => 1], [:core => 2]], id = "uneven", line_length = 1.0)
        prescribed = Engine.EarthReturn.Formula(
            Val(:pettersson1999); section..., Γ = EarthLayer(electric = (;
                rho = Inf, eps_r = 1.0201)))
        result = compute(LineParametersProblem(system, earth; frequencies),
            CoaxialFormulation(earth_impedance = prescribed, earth_admittance = prescribed);
            trace = true)
        for (k, frequency) in enumerate(frequencies)
            K = result.trace.Zg[:, :, k] -
                Engine.Γx(prescribed.options.Γ, im * 2π * frequency)^2 /
                (im * 2π * frequency) *
                result.trace.Pg[:, :, k]
            @test isapprox(K[1, 2], K[2, 1]; rtol = 5e-11)
        end
    end

    for slot in (:earth_impedance, :earth_admittance)
        @test_throws "treats no pair of a target conductor in the earth and a source in the earth" compute(
            Dict(REFERENCES)["two_bare_wires"], CoaxialFormulation(; slot => formula))
        @test_throws "treats no pair of a target conductor in the air and a source in the earth" compute(
            Dict(REFERENCES)["mixed_bare_wires"], CoaxialFormulation(;
                slot => (mixed = formula,)))
    end
end
