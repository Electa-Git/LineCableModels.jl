@testset "Parametric studies" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    # A cable with one insulated conductor, `t` the thickness of its insulation [m].
    function case(; t = 16.0e-3, rho = 100.0, temperature = 20.0)
        cable = @design "core" begin
            @terminal :core begin
                core(copper; r = 15.0e-3)
            end
            insulation(below, xlpe; t)
        end
        system = @system "pair" begin
            @at cable (-0.25, -1.0) core = 1
            @at cable (0.25, -1.0) core = 2
        end
        return LineParametersProblem(system, homogeneous(electric = (; rho));
            temperature, frequencies = [50.0, 1.0e5])
    end
    formulation = CoaxialFormulation()
    same(a, b) = a.Z == b.Z && a.Y == b.Y
    plain = compute(case(), formulation)

    @testset "one point is the ordinary result" begin
        study = @parametric case(t = 16.0e-3 in percent(-5, 10),
            rho = 100.0 in limits(10, 1000; scale = :log))
        # `compute` returned the result alone, without the inputs that `sobol` and `cor` take.
        results = compute(study, formulation)
        @test size(results) == ()
        @test typeof(results[]) === typeof(plain)
        @test same(results[], plain)
        @test results.inputs[] == (t = 16.0e-3, rho = 100.0)
        @test sprint(show, MIME"text/plain"(), results) == """
        ParametricResults with 1 LineParameters
          t: 0.016
          rho: 100.0"""
        @test (@parametric case()) isa LineParametersProblem
    end

    @testset "several points" begin
        study = @parametric case(t = 16.0e-3 in percent(-5, 10), rho in [10.0, 100.0])
        results = compute(study, formulation, Combinatorial(t = 2))
        @test results isa LineCableModels.ParametricResults
        @test size(results) == (3, 2) == size(results.inputs)
        @test all(zip(results, results.inputs)) do (result, input)
            same(result, compute(case(; input...), formulation))
        end
        @test sprint(show, MIME"text/plain"(), results) == """
        ParametricResults with 3×2 LineParameters
          t: [0.0152, 0.016, 0.0176]
          rho: [10.0, 100.0]"""
        # The two values of a pair were on two lines, as if each combination was computed.
        study = @parametric case(
            (rho, temperature) in [(10.0, 20.0), (100.0, 90.0)], t = 16.0e-3 in percent(-5, 10))
        @test sprint(show, MIME"text/plain"(), compute(study, formulation)) == """
        ParametricResults with 2 LineParameters
          (rho, temperature): [(10.0, 20.0), (100.0, 90.0)]
          t: 0.016"""
    end

    @testset "several formulations" begin
        formulas = @formulation begin
            earth_impedance in (:martins2026, :saad1996)
            insulation_admittance = :lossy
        end
        selected(earth_impedance) = CoaxialFormulation(;
            earth_impedance, insulation_admittance = :lossy)
        results = compute((@parametric case(rho in [10.0, 100.0, 1000.0])), formulas)
        @test size(results) == (3, 2)
        @test results.formulas ==
              [(earth_impedance = :martins2026,), (earth_impedance = :saad1996,)]
        @test same(results[3, 2], compute(case(rho = 1000.0), selected(:saad1996)))
        # One problem without inputs, and one point with an axis of formulations alone.
        for problem in (case(), @parametric case(rho = 100.0 in limits(10, 1000)))
            results = compute(problem, formulas)
            @test size(results) == (2,)
            @test same(results[2], compute(case(), selected(:saad1996)))
        end
        # A list, for formulas that are chosen in pairs.
        list = [selected(:saad1996), formulation]
        results = compute(case(), list)
        @test same(results[1], compute(case(), list[1])) && same(results[2], plain)
        @test results.formulas[2].formulation === formulation
        # The parameters of the two types filled a line of 17 000 characters.
        @test sprint(show, MIME"text/plain"(), results) == """
        ParametricResults with 2 LineParameters
          formulation: [:CoaxialFormulation, :CoaxialFormulation]"""
    end

    # The study varied the problem alone, and an option had its nominal value at each point.
    @testset "limits of an option" begin
        formulas = @formulation begin
            earth_properties = :datsios2019 => (epsilon_dry = 3.5 in limits(2.5, 5),)
        end
        @test_throws "the option `epsilon_dry` of the formulation has limits" compute(
            case(), formulas)
        formulas = @formulation begin
            earth_properties = :datsios2019 => (; epsilon_dry in [2.5, 5.0])
        end
        results = compute(case(), formulas)
        @test results.formulas == [(epsilon_dry = 2.5,), (epsilon_dry = 5.0,)]
        @test results[1].Z != results[2].Z
    end

    @testset "LinearError" begin
        study = @parametric case(t = 16.0e-3 in limits(15.0e-3, 17.0e-3))
        result = compute(study, formulation, LinearError())[]
        direct = compute(case(t = measurement(16.0e-3, 2.0e-3 / (2sqrt(3)))), formulation)
        @test result isa LineParameters
        @test Measurements.value.(imag(result.Y)) == Measurements.value.(imag(direct.Y))
        @test Measurements.uncertainty.(imag(result.Y)) ≈
              Measurements.uncertainty.(imag(direct.Y))
        @test Measurements.uncertainty(imag(result.Y[1, 1, 1])) > 0
    end

    # Each point had the same options, so a study by finite elements could not have the absorbing
    # layers of a wire in the air at one point and those of a buried wire at another.
    @testset "an option as a function of the point" begin
        study = @parametric case(rho in [10.0, 100.0], temperature in (20.0, 90.0))
        results = compute(study, formulation; trace = point -> point.rho > 50)
        @test [isempty(result.trace.Z) for result in results] == [true true; false false]
        @test same(results[2, 1], plain)
    end

    # The error of a point does not say which one it was among the draws of a study.
    @testset "a point that cannot be computed" begin
        study = @parametric case(t in [16.0e-3, -1.0e-3])
        @test_logs (:error, "the study stops at the point (t = -0.001,)") begin
            @test_throws DomainError compute(study, formulation)
        end
    end
end
