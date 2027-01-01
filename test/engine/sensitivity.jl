@testset "Influence of the inputs" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    formulation = CoaxialFormulation()
    # Wires with the radius `r` [m], insulated with the thickness `t` [m], at the positions `at` [m].
    function case(at...; r = 10.0e-3, t = 8.0e-3, eps_r = 2.3, rho = 100.0, f = 50.0)
        xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r))
        wire = @design "wire" begin
            @terminal :core begin
                core(copper; r)
            end
            insulation(below, xlpe; t)
        end
        system = build(
            CableSystem, fill(wire, length(at)), [Placement(x, y) for (x, y) in at];
            connections = [[:core => k] for k in eachindex(at)], id = "wires", line_length = 1.0)
        return LineParametersProblem(system, homogeneous(electric = (; rho));
            temperature = 20.0, frequencies = [f])
    end
    capacitance(line) = imag(line.Y[1, 1, 1]) / 100π # [F/m]

    # The capacitance of one wire, C = 2π ε₀ ε / ln(1 + t/r), is a product of a function of ε and one
    # of t, so its indices and correlations are ratios of their moments.
    @testset "capacitance of an insulated wire" begin
        r, t, ε = 10.0e-3, 8.0e-3, 2.3
        study = @parametric case((0.0, -1.0); t = t in percent(-50, 50),
            eps_r = ε in percent(-50, 50))
        factors = (t = t -> 1 / log(1 + t / r), eps_r = identity)
        ranges = (t = range(t / 2, 3t / 2; length = 10^5),
            eps_r = range(ε / 2, 3ε / 2; length = 10^5))
        average = map((f, x) -> mean(f, x), factors, ranges)
        square = map((f, x) -> mean(abs2 ∘ f, x), factors, ranges)
        variance = prod(square) - prod(average)^2

        random = compute(study, formulation, MonteCarlo(4000; rng = Xoshiro(1)))
        indices, correlations = sobol(capacitance, random), cor(capacitance, random)
        linear = compute(study, formulation, LinearError())
        slopes = (t = -t / ((r + t) * log(1 + t / r)), eps_r = 1.0) # of ln C over ln x
        for (name, other) in ((:t, :eps_r), (:eps_r, :t))
            f, x = factors[name], ranges[name]
            @test indices[name] ≈
                  (square[name] - average[name]^2) * average[other]^2 / variance atol = 0.03
            @test correlations[name] ≈
                  average[other] * mean(f.(x) .* (x .- mean(x))) /
                  (std(x) * sqrt(variance)) atol = 0.03
            # Both limits are ±50 %, so the relative deviations of the two inputs are equal.
            @test cor(capacitance, linear)[name] ≈ slopes[name] / hypot(slopes...)
        end
        @test sum(sobol(capacitance, linear)) ≈ 1

        # The quantity without axes has one vector, and that of the inputs is in the same order.
        C = draws(capacitance, random)
        @test C[] == capacitance.(random)
        @test draws(random).t == [point.t for point in random.inputs]
        unit = 2π * LineCableModels.ε₀
        @test mean.(C) ≈ unit * prod(average) rtol = 0.02
        @test std.(C) ≈ unit * sqrt(variance) rtol = 0.03
    end

    # A wire moves sideways under another one. Their mutual reactance has its maximum in the
    # middle, so the correlation and the derivative are zero and the position causes all of the variance.
    @testset "an influence without correlation" begin
        study = @parametric begin
            x = 0.0 in limits(-1, 1)
            case((0.0, -1.0), (x, -1.5))
        end
        mutual(line) = imag(line.Z[1, 2, 1])
        random = compute(study, formulation, MonteCarlo(1000; rng = Xoshiro(1)))
        @test sobol(mutual, random).x > 0.95
        @test abs(cor(mutual, random).x) < 0.1
    end

    # The axes are those of the quantity, of the lists and of the formulas. At 1 MHz the impedance of
    # the loop of two wires depends on the radius, the distance, the earth and its formula.
    @testset "lists and formulas" begin
        formulas = [formulation, CoaxialFormulation(earth_impedance = :saad1996)]
        soils = [10.0, 1000.0]
        study = @parametric begin
            x = 0.5 in limits(0.4, 0.6)
            case((0.0, -1.0), (x, -1.0); rho in soils,
                r = 10.0e-3 in percent(-10, 10), f = 1.0e6)
        end
        loop(line) = reim(line.Z[1, 1, 1] - line.Z[1, 2, 1])
        for method in (() -> MonteCarlo(20; rng = Xoshiro(1)), LinearError),
            f in (sobol, cor)

            values = f(loop, compute(study, formulas, method()))
            @test keys(values) == (:x, :r)
            @test size(values.x) == size(values.r) == (2, 2, 2)
            @test allunique(values.x[1, :, :])
            for (i, rho) in enumerate(soils), (j, formula) in enumerate(formulas)

                alone = @parametric begin
                    x = 0.5 in limits(0.4, 0.6)
                    case((0.0, -1.0), (x, -1.0); rho,
                        r = 10.0e-3 in percent(-10, 10), f = 1.0e6)
                end
                @test values.x[:, i, j] ≈ f(loop, compute(alone, formula, method())).x
            end
        end
        y = draws(loop, compute(study, formulas, MonteCarlo(20)))
        @test size(y) == (2, 2, 2) && all(==(20) ∘ length, y)
        @test size(quantile.(y, 0.95)) == size(y)
    end

    @testset "a study without random values" begin
        study = @parametric case((0.0, -1.0); t = 8.0e-3 in percent(-10, 10))
        message = "the results of the study Combinatorial have no random draws"
        nominal = compute(study, formulation)
        for f in (sobol, cor, draws)
            @test_throws message f(capacitance, nominal)
        end
        @test_throws "LinearError have no random draws" draws(
            capacitance, compute(study, formulation, LinearError()))
    end
end
