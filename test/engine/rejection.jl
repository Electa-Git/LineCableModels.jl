using LineCableModels.DataModel: OverlapError

# The cable of `test/manual/uq/cable_320kv_armour_fit_rejection.jl` at 50 Hz, with limits of ±10 %. Its
# 68 armor wires touch each other at the nominal dimensions, and do not fit on the bedding in half of the
# draws. Such a draw stopped the study, and a bedding made thicker for the wires has 2.3 times the standard
# deviation of the susceptance of the sheath.
@testset "Rejected draws" begin
    formulation = CoaxialFormulation(
        insulation_admittance = :lossy, semicon_admittance = :lossy)
    problem = @parametric begin
        strand_diameter = 3.66e-3 in percent(-10, 10) # [m]
        core_lay_ratio = 15.0 in percent(-10, 10)
        inner_semicon_thickness = 2.0e-3 in percent(-10, 10) # [m]
        insulation_thickness = 20.0e-3 in percent(-10, 10) # [m]
        outer_semicon_thickness = 1.5e-3 in percent(-10, 10) # [m]
        water_blocking_thickness = 0.3e-3 in percent(-10, 10) # [m]
        sheath_thickness = 3.3e-3 in percent(-10, 10) # [m]
        inner_sheath_thickness = 3.0e-3 in percent(-10, 10) # [m]
        bedding_thickness = 6.21e-3 in percent(-10, 10) # [m]
        armor_wire_diameter = 5.82e-3 in percent(-10, 10) # [m]
        armor_lay_ratio = 15.0 in percent(-10, 10)
        jacket_thickness = 10.0e-3 in percent(-10, 10) # [m]
        core_rho = 1.724e-8 in percent(-10, 10) # [Ω·m]
        core_mu_r = 1.0 in percent(-10, 10)
        core_alpha = 0.00393 in percent(-10, 10) # [1/°C]
        inner_semicon_rho = 1000.0 in percent(-10, 10) # [Ω·m]
        inner_semicon_eps_r = 1000.0 in percent(-10, 10)
        outer_semicon_rho = 500.0 in percent(-10, 10) # [Ω·m]
        outer_semicon_eps_r = 1000.0 in percent(-10, 10)
        insulation_rho = 1.0e14 in percent(-10, 10) # [Ω·m]
        insulation_eps_r = 2.3 in percent(-10, 10)
        insulation_mu_r = 1.0 in percent(-10, 10)
        sheath_rho = 2.14e-7 in percent(-10, 10) # [Ω·m]
        sheath_mu_r = 1.0 in percent(-10, 10)
        sheath_alpha = 0.004 in percent(-10, 10) # [1/°C]
        pe_rho = 1.97e14 in percent(-10, 10) # [Ω·m]
        pe_eps_r = 2.3 in percent(-10, 10)
        pp_rho = 1.0e15 in percent(-10, 10) # [Ω·m]
        pp_eps_r = 2.8 in percent(-10, 10)
        pp_mu_r = 1.0 in percent(-10, 10)
        armor_rho = 1.38e-7 in percent(-10, 10) # [Ω·m]
        armor_mu_r = 300.0 in percent(-10, 10)
        armor_alpha = 0.0045 in percent(-10, 10) # [1/°C]

        copper = Material(:conductor;
            electric = (; rho = core_rho, mu_r = core_mu_r, alpha = core_alpha))
        semicon_inner = Material(:semicon;
            electric = (; rho = inner_semicon_rho, eps_r = inner_semicon_eps_r))
        semicon_outer = Material(:semicon;
            electric = (; rho = outer_semicon_rho, eps_r = outer_semicon_eps_r))
        xlpe = Material(:insulator;
            electric = (; rho = insulation_rho, eps_r = insulation_eps_r,
                mu_r = insulation_mu_r))
        lead = Material(:conductor;
            electric = (; rho = sheath_rho, mu_r = sheath_mu_r, alpha = sheath_alpha))
        pe = Material(:insulator; electric = (; rho = pe_rho, eps_r = pe_eps_r))
        pp = Material(:insulator;
            electric = (; rho = pp_rho, eps_r = pp_eps_r, mu_r = pp_mu_r))
        steel = Material(:conductor;
            electric = (; rho = armor_rho, mu_r = armor_mu_r, alpha = armor_alpha))

        design = @design "armored" begin
            @terminal :core begin
                stranded(copper; shape = Circular(strand_diameter / 2),
                    n = (1, 6, 12, 18, 24, 30, 36), lay = LayRatio(core_lay_ratio),
                    boundary = Circular(13strand_diameter / 2), tag = :core)
            end
            screen(below, semicon_inner; t = inner_semicon_thickness, tag = :core_semicon_inner)
            insulation(below, xlpe; t = insulation_thickness, tag = :core_insulation)
            screen(below, semicon_outer; t = outer_semicon_thickness, tag = :core_semicon_outer)
            screen(below, semicon_outer; t = water_blocking_thickness,
                tag = :core_water_blocking)
            @terminal :sheath begin
                sheath(below, lead; t = sheath_thickness)
            end
            jacket(below, pe; t = inner_sheath_thickness, tag = :sheath_inner)
            bedding(below, pp; t = bedding_thickness, tag = :sheath_bedding)
            @terminal :armor begin
                wires(below, steel; shape = Circular(armor_wire_diameter / 2), n = 68,
                    lay = LayRatio(armor_lay_ratio), tag = :armor_wires)
            end
            jacket(below, pp; t = jacket_thickness, tag = :armor_jacket)
        end
        system = @system "armored" begin # [m]
            @at design (-0.5, -1.0) core=1 sheath=2 armor=3 # [m]
            @at design (0.5, -1.0) core=4 sheath=5 armor=6
        end
        earth = homogeneous(electric = (; rho = 1000.0, eps_r = 10.0)) # [Ω·m]
        LineParametersProblem(system, earth;
            temperature = 70.0, frequencies = [50.0]) # [°C]
    end
    study = MonteCarlo(1000; rng = Xoshiro(1), max_rejections = 5000)
    results = compute(problem, formulation, study)

    @testset "an armor on its bedding" begin
        b22 = 1e9 .* draws(line -> imag(line.Y[2, 2, 1]), results)[] # [nS/m]
        @test length(b22) == 1000
        @test results.rejections == 1004
        @test mean(b22) ≈ 346.55627 atol = 1e-5
        @test std(b22) ≈ 18.69794 atol = 1e-5
        @test endswith(sprint(show, MIME"text/plain"(), results), "\n  rejected draws: 1004")
    end

    # The first of these draws is accepted and the second is rejected.
    @testset "the limit of the rejections" begin
        for max_rejections in (0, 1)
            study = MonteCarlo(1000; rng = Xoshiro(1), max_rejections)
            @test_logs (:error, r"accepted draws: 1, rejected draws: 1$") begin
                @test_throws OverlapError compute(problem, formulation, study)
            end
        end
    end

    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    # A core with a screen of `n` wires of the diameter `d` [m] on an insulation of the thickness `t` [m].
    function screened(; n = 50, d = 1.0e-3, t = 3.0e-3, rho = 100.0)
        cable = @design "screened" begin
            @terminal :core begin
                core(copper; r = 5.0e-3)
            end
            insulation(below, xlpe; t)
            @terminal :screen begin
                wires(below, copper; shape = Circular(d / 2), n, lay = LayRatio(10))
            end
        end
        system = @system "screened" begin
            @at cable (0.0, -1.0) core=1 screen=2
        end
        return LineParametersProblem(system, homogeneous(electric = (; rho));
            temperature = 20.0, frequencies = [50.0, 1.0e5])
    end

    # The results of the two screens are compared draw by draw, so a draw in which 50 wires do not fit
    # is rejected for the screen of 40 wires too.
    @testset "lists and formulas" begin
        case = @parametric screened(n in [40, 50], rho in [10.0, 1000.0],
            d = 1.0e-3 in percent(-15, 15))
        formulas = [formulation, CoaxialFormulation(earth_impedance = :saad1996)]
        study = MonteCarlo(20; rng = Xoshiro(1), max_rejections = 100)
        results = compute(case, formulas, study)
        @test size(results) == (2, 2, 20, 2) && size(results.inputs) == (2, 2, 20)
        @test results.rejections > 0
        # A circle of the radius 8 mm + d/2 takes 50 wires of at most 1.072 mm.
        largest = 8.0e-3 * 2sinpi(1 / 50) / (1 - sinpi(1 / 50))
        every = LineCableModels.points(case.inputs, MonteCarlo(20 + results.rejections; rng = Xoshiro(1)))
        accepted = filter(k -> every[1, 1, k].d <= largest, axes(every, 3))
        @test results.inputs == every[:, :, accepted]
        @test draws(results).d == [every[1, 1, k].d for k in accepted]
        for k in CartesianIndices(results)
            i, j, draw, formula = Tuple(k)
            line = compute(screened(; results.inputs[i, j, draw]...), formulas[formula])
            @test results[k].Z == line.Z && results[k].Y == line.Y
        end
    end

    # A negative thickness is a fault of the limits, and not a cable whose wires do not fit.
    @testset "another error" begin
        case = @parametric screened(t = 3.0e-3 in limits(-9.0e-3, 4.0e-3), n = 10)
        study = MonteCarlo(20; rng = Xoshiro(1), max_rejections = 100)
        @test_logs (:error, r"^the study stops at the point \(t = -.*, rejected draws: 0$") begin
            @test_throws DomainError compute(case, formulation, study)
        end
    end
end
