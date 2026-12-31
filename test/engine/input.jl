@testset "Engine numerical input" begin
    (; initialize_buffers) = LineCableModels.Engine
    FormulationOptions = LineCableModels.FormulationOptions
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))
    options = FormulationOptions(CoaxialFormulation)

    @testset "the wires of the references" begin
        metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        for (design, outer) in (
            (build(CableDesign, "bare_wire", metal), 0.0425),
            (
                build(CableDesign, "insulated_wire", metal,
                    Solid(:core_insulation, offset(metal, 1.0e-3), polymer)),
                0.0435))
            system = build(CableSystem, [design, design],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = design.id, line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(electric = (; rho = 0.1)); frequencies = [50.0])
            (; data, cables, cable) = coaxial_input(problem)
            (; bundle, kron) = initialize_buffers(Float64, system, options)
            @test cable == [1, 2] && kron.terminals == ["cable:1:core", "cable:2:core"]
            @test getproperty.(conductors(data), :r_in) == [0.0, 0.0] &&
                  getproperty.(conductors(data), :r_ex) == [0.0425, 0.0425]
            @test [row.material.electric.ρ for row in conductors(data)] ≈
                  [copper.electric.ρ, copper.electric.ρ]
            @test [row.material.electric.μᵣ for row in conductors(data)] ≈ [1, 1]
            @test getproperty.(cables, :radius) ≈ [outer, outer]
            @test getproperty.(cables, :x) == [0.0, 1.0] &&
                  getproperty.(cables, :y) == [-1.0, -1.0]
            @test length.(data.members) == [1, 1]
            @test bundle.bundles == [[1], [2]] && kron.kept == [1, 2]
            @test isempty(bundle.kron.eliminated) && isempty(kron.eliminated)
        end
    end

    # On Julia 1.12.7, x86_64 Linux, gmd gives
    # the rectangular core permeability below.
    @testset "the coaxial cables of the references" begin
        for (strand, core) in (
            (Circular(1.5e-3),
                (2.3580693965940444e-8, 1.0588802203492307)),
            (Rectangular(3.0e-3, 3.0e-3),
                (1.8631839650067386e-8, 1.0034147138283984)))
            courses = [helical.(
                           repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                               CircularPattern(n; r = 3.0e-3k)),
                           LayRatio(12), 3.0e-3k)
                       for (k, n) in enumerate((6, 12, 18))]
            conductor = Terminal(:core,
                Stranded(:core_fill, Circular(10.5e-3), air,
                    [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
            semicon_inner = Solid(:core_semicon_inner, offset(conductor, 1.0e-3), semicon)
            main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
            semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
            sheath = Terminal(:sheath,
                Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
            bedding = Solid(:sheath_bedding, offset(sheath, 3.0e-3), polymer)
            armour = Terminal(:armour,
                Stranded(:armour_fill, offset(bedding, 4.0e-3), air,
                    helical.(
                        repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3)),
                        LayRatio(10), 26.5e-3)))
            design = build(CableDesign, "coaxial", conductor, semicon_inner, main,
                semicon_outer, sheath, bedding, armour,
                Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2, :armour => 3]], id = "coaxial",
                line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100, eps_r = 10));
                frequencies = [50.0])
            (; data, cables, cable) = coaxial_input(problem)
            (; bundle, kron) = initialize_buffers(Float64, system, options)
            @test getproperty.(conductors(data), :r_in) ≈ [0.0, 20.5e-3, 24.5e-3]
            @test getproperty.(conductors(data), :r_ex) ≈ [10.5e-3, 21.5e-3, 28.5e-3]
            values = [(row.material.electric.ρ, row.material.electric.μᵣ)
                      for row in conductors(data)]
            expected = [core, (copper.electric.ρ, 1.0),
                (2.4270115498150639e-7, 5.8715848278702119)]
            @test all(isapprox(value, target; rtol = 1.0e-12)
            for (row, targets) in zip(values, expected)
            for (value, target) in zip(row, targets))
            # At the lay ratio q, the strands of a course of radius R have 1 / (2 q R) turns
            # per unit length, and their field fills the circle of the course.
            laid = [first(placed
                    for placed in regions(design)
                    if placed.tag == Symbol(:core_strands_, k)).shape for k in 1:3]
            r = 3.0e-3 .* (1:3)
            a = area.(laid) ./ (π * 1.5e-3^2) ./ sqrt(1 + (π / 12)^2)
            w = 6 .* (1:3) .* a ./ (1 + 6sum((1:3) .* a))
            N = inv.(24 .* 3.0e-3 .* (1:3))
            @test [axial(row).turns for row in conductors(data)] ≈
                  [sum(w .* N), 0, 1 / (20 * 26.5e-3)]
            @test [axial(row).flux for row in conductors(data)] ≈
                  [sum(w .* N .* r .^ 2), 0, 26.5e-3 / 20]
            @test [axial(row).linkage for row in conductors(data)] ≈ [
                sum(w[i] * w[j] * N[i] * N[j] * min(r[i], r[j])^2
                for i in 1:3, j in 1:3), 0, 1 / 20^2]
            @test indexin(conductors(data), annuli(only(data.members))) == [1, 5, 7]
            @test getproperty.(dielectrics(data), :material) ==
                  [semicon, polymer, semicon, polymer, polymer]
            @test getproperty.(dielectrics(data), :r_in) ≈
                  [10.5e-3, 11.5e-3, 19.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(dielectrics(data), :r_ex) ≈
                  [11.5e-3, 19.5e-3, 20.5e-3, 24.5e-3, 32.5e-3]
            @test only(cables).x == 0.0 && only(cables).y == -1.0
            @test only(cables).radius == far(boundary(design)) &&
                  length(only(data.members)) == 3
            @test bundle.kron.kept == kron.kept == [1, 2, 3]
            @test kron.terminals == ["cable:1:core", "cable:1:sheath", "cable:1:armour"]
        end
    end

    @testset "the insulated sector's earth radius" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        span, t = deg2rad(119.0), 1.1e-3
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
        core = Terminal(:core, Solid(:core, sector, aluminum))
        main = Solid(:core_insulation, offset(core, t), pvc)
        design = build(CableDesign, "insulated_sector", core, main,
            Solid(:jacket, offset(main, 3.0e-3), pvc))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1]], id = "one_insulated_sector", line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100, eps_r = 10));
            frequencies = 10.0 .^ range(-1, 7; length = 101))
        (; radius) = only(coaxial_input(problem).cables)
        @test radius ≈ 9.949e-3 rtol = 1e-3
        @test radius < far(boundary(design))
    end

    @testset "the rows of the reductions" begin
        core = Terminal(:core, Solid(:core_metal, Circular(10.0e-3), copper))
        main = Solid(:core_insulation, offset(core, 10.0e-3), polymer)
        sheath = Terminal(:sheath, Solid(:sheath_copper, offset(main, 1.0e-3), copper))
        bedding = Solid(:sheath_bedding, offset(sheath, 3.0e-3), polymer)
        design = build(CableDesign, "three_tubes", core, main, sheath, bedding,
            Terminal(:armour, Solid(:armour_steel, offset(bedding, 4.0e-3), steel)))
        earth = homogeneous(electric = (; rho = 100, eps_r = 10))
        bonded = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :sheath => 0, :armour => 1]], id = "bonded",
            line_length = 1.0)
        problem = LineParametersProblem(bonded, earth; frequencies = [50.0])
        joined = "cable:1:core+cable:1:armour"
        # `merged` and `grounded` are the conductors that each reduction eliminates.
        for (selected, bundles, merged, grounded, kept, terminals) in (
            ((bundle = true, kron = true), [[1, 3], [2]], [3], [2], [1], [joined]),
            ((bundle = true, kron = false), [[1, 3], [2]], [3], Int[], [1, 2],
                [joined, "cable:1:sheath"]),
            ((bundle = false, kron = true), [[1], [3], [2]], Int[], [2], [1, 3],
                ["cable:1:core", "cable:1:armour"]),
            ((bundle = false, kron = false), [[1], [3], [2]], Int[], Int[], [1, 3, 2],
                ["cable:1:core", "cable:1:armour", "cable:1:sheath"]))
            choice = FormulationOptions(CoaxialFormulation; selected...)
            (; bundle, kron) = initialize_buffers(Float64, bonded, choice)
            @test bundle.bundles == bundles && bundle.kron.eliminated == merged
            @test bundle.kron.kept[kron.eliminated] == grounded
            @test bundle.kron.kept[kron.kept] == kept && kron.terminals == terminals
        end
        two = build(
            CableSystem, [design, design], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [
                [:core => 1, :sheath => 0, :armour => 0], [
                    :core => 2, :sheath => 0, :armour => 0]],
            id = "two_cables", line_length = 1.0)
        problem = LineParametersProblem(two, earth; frequencies = [50.0])
        (; data) = coaxial_input(problem)
        (; bundle, kron) = initialize_buffers(Float64, two, options)
        @test bundle.kron.kept[kron.kept] == [1, 4]
        @test kron.terminals == ["cable:1:core", "cable:2:core"]
        @test [indexin(conductors(cable), annuli(cable)) for cable in data.members] ==
              [[1, 3, 5], [1, 3, 5]]
    end
end
