@testset "Engine numerical input" begin
    (; initialize_buffers) = LineCableModels.Engine
    FormulationOptions = LineCableModels.FormulationOptions
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    semicon = Material(:semicon, 1000.0, 1000.0)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    air = material(kind = :insulator, rho = Inf)
    options = FormulationOptions(CoaxialFormulation)

    @testset "the wires of the references" begin
        metal = Terminal(:core, Region(:core_metal, Circular(0.0425), copper))
        for (design, outer) in (
            (build(CableDesign, "bare_wire", metal), 0.0425),
            (
                build(CableDesign, "insulated_wire", metal,
                    Region(:core_insulation, Offset(1.0e-3), polymer)),
                0.0435))
            system = build(CableSystem, [design, design],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = design.id, line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(rho = 0.1); frequencies = [50.0])
            (; data, cables, cable) = coaxial_input(problem)
            (; bundle, kron) = initialize_buffers(Float64, system, options)
            @test cable == [1, 2] && kron.terminals == ["cable:1:core", "cable:2:core"]
            @test getproperty.(data.conductors, :r_in) == [0.0, 0.0] &&
                  getproperty.(data.conductors, :r_ex) == [0.0425, 0.0425]
            @test [row.material.rho for row in data.conductors] ≈ [copper.rho, copper.rho]
            @test [row.material.mu_r for row in data.conductors] ≈ [1, 1] &&
                  getproperty.(data.conductors, :mu_r_ins) == [1, 1]
            @test getproperty.(data.conductors, :r_ins_ex) ≈ [outer, outer] &&
                  getproperty.(cables, :radius) ≈ [outer, outer]
            @test getproperty.(cables, :x) == [0.0, 1.0] &&
                  getproperty.(cables, :y) == [-1.0, -1.0]
            @test getproperty.(data.stacks[2:end], :conductors) == [1:1, 2:2]
            @test bundle.bundles == [[1], [2]] && kron.kept == [1, 2]
            @test isempty(bundle.kron.eliminated) && isempty(kron.eliminated)
        end
    end

    # On Julia 1.12.7, x86_64 Linux, gmd at τ = 1e-6 gives
    # the rectangular core permeability below.
    @testset "the coaxial cables of the references" begin
        for (strand, core) in (
            (Circular(1.5e-3),
                (2.3580693965940444e-8, 1.0588802203492307)),
            (Rectangular(3.0e-3, 3.0e-3),
                (1.8631839650067386e-8, 1.0034147138418703)))
            courses = [Lay(Helix(LayRatio(12)),
                           Repeat(CircularPattern(n; r = 3.0e-3k),
                               Region(Symbol(:core_strands_, k), strand, copper)))
                       for (k, n) in enumerate((6, 12, 18))]
            armour = Lay(Helix(LayRatio(10)),
                Repeat(CircularPattern(40; r = 26.5e-3),
                    Region(:armour_wires, Circular(2.0e-3), steel)))
            design = build(CableDesign, "coaxial",
                Terminal(:core,
                    Group(Region(:core_fill, Circular(10.5e-3), air),
                        Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
                Region(:core_semicon_inner, Offset(1.0e-3), semicon),
                Region(:core_insulation, Offset(8.0e-3), polymer),
                Region(:core_semicon_outer, Offset(1.0e-3), semicon),
                Terminal(:sheath, Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
                Region(:sheath_bedding, Offset(3.0e-3), polymer),
                Terminal(:armour,
                    Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
                Region(:armour_jacket, Offset(4.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2, :armour => 3]], id = "coaxial",
                line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(rho = 100, eps_r = 10);
                frequencies = [50.0])
            (; data, cables, cable) = coaxial_input(problem)
            (; bundle, kron) = initialize_buffers(Float64, system, options)
            @test getproperty.(data.conductors, :r_in) ≈ [0.0, 20.5e-3, 24.5e-3]
            @test getproperty.(data.conductors, :r_ex) ≈ [10.5e-3, 21.5e-3, 28.5e-3]
            values = [(row.material.rho, row.material.mu_r) for row in data.conductors]
            expected = [core, (copper.rho, 1.0),
                (2.4270115498150639e-7, 5.8715848278702119)]
            @test all(isapprox(value, target; rtol = 1.0e-12)
            for (row, targets) in zip(values, expected)
            for (value, target) in zip(row, targets))
            # At the lay ratio q, the strands of a course of radius r have 1 / (2 q r) turns
            # per unit length. A rectangular strand bends around its course, and its centroid
            # moves inwards.
            laid = [first(placed
                    for placed in design.regions
                    if placed.source.tag == Symbol(:core_strands_, k)).shape for k in 1:3]
            r = [hypot(centroid(shape)...) for shape in laid]
            a = area.(laid) ./ (π * 1.5e-3^2) ./ sqrt(1 + (π / 12)^2)
            w = 6 .* (1:3) .* a ./ (1 + 6sum((1:3) .* a))
            N = inv.(24 .* r)
            @test [row.turns for row in data.conductors] ≈
                  [sum(w .* N), 0, 1 / (20 * 26.5e-3)]
            @test [row.flux for row in data.conductors] ≈
                  [sum(w .* r) / 24, 0, 26.5e-3 / 20]
            @test [row.linkage for row in data.conductors] ≈ [
                sum(w[i] * w[j] * min(r[i], r[j]) / max(r[i], r[j])
                for i in 1:3, j in 1:3) / 24^2, 0, 1 / 20^2]
            @test all(isone, getproperty.(data.conductors, :mu_r_ins))
            @test getproperty.(data.conductors, :r_ins_ex) ≈ [20.5e-3, 24.5e-3, 32.5e-3]
            @test getproperty.(data.conductors, :layers) == [1:3, 4:4, 5:5]
            @test getproperty.(data.layers, :material) ==
                  [semicon, polymer, semicon, polymer, polymer]
            @test getproperty.(data.layers, :r_in) ≈
                  [10.5e-3, 11.5e-3, 19.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(data.layers, :r_ex) ≈
                  [11.5e-3, 19.5e-3, 20.5e-3, 24.5e-3, 32.5e-3]
            @test only(cables).x == 0.0 && only(cables).y == -1.0
            @test only(cables).radius == support(design.outer) &&
                  getproperty.(data.stacks[2:end], :conductors) == [1:3]
            @test bundle.kron.kept == kron.kept == [1, 2, 3]
            @test kron.terminals == ["cable:1:core", "cable:1:sheath", "cable:1:armour"]
        end
    end

    @testset "the insulated sector's earth radius" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        span, t = deg2rad(119.0), 1.1e-3
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
        design = build(CableDesign, "insulated_sector",
            Terminal(:core, Region(:core, sector, aluminum)),
            Region(:core_insulation, Offset(t), pvc),
            Region(:jacket, Offset(3.0e-3), pvc))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1]], id = "one_insulated_sector", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100, eps_r = 10);
            frequencies = 10.0 .^ range(-1, 7; length = 101))
        (; radius) = only(coaxial_input(problem).cables)
        @test radius ≈ 9.949e-3 rtol = 1e-3
        @test radius < support(design.outer)
    end

    @testset "the rows of the reductions" begin
        design = build(CableDesign, "three_tubes",
            Terminal(:core, Region(:core_metal, Circular(10.0e-3), copper)),
            Region(:core_insulation, Offset(10.0e-3), polymer),
            Terminal(:sheath, Region(:sheath_copper, Offset(1.0e-3), copper)),
            Region(:sheath_bedding, Offset(3.0e-3), polymer),
            Terminal(:armour, Region(:armour_steel, Offset(4.0e-3), steel)))
        earth = homogeneous(rho = 100, eps_r = 10)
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
        @test getproperty.(data.conductors, :layers) == [1:1, 2:2, 3:2, 3:3, 4:4, 5:4]
        @test getproperty.(data.stacks[2:end], :conductors) == [1:3, 4:6]
    end
end
