@testset "Cable data of designs" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    semicon = Material(:semicon, 1000.0, 1000.0)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    air = material(kind = :insulator, rho = Inf)

    @testset "a wire is its own tube" begin
        wire = CableData(build(CableDesign, "insulated_wire",
            Terminal(:core, Region(:core_metal, Circular(0.0425), copper)),
            Region(:core_insulation, Offset(1.0e-3), polymer)))
        tube = only(wire.conductors).material
        @test [only(wire.conductors).r_in, only(wire.conductors).r_ex] ≈ [0.0, 0.0425]
        @test tube.rho ≈ copper.rho && tube.mu_r ≈ 1
        @test [only(wire.layers).r_in, only(wire.layers).r_ex] ≈ [0.0425, 0.0435]
        @test getproperty.(wire.conductors, :mu_r_ins) == [1.0]
    end

    @testset "a thin annulus keeps its permeability" begin
        # Bounds measured on Julia 1.12.7, x86_64 Linux, with b = 30 mm.
        b = 0.03
        for (metal, ε) in ((copper, 1e-3), (copper, 1e-5), (copper, 1e-8), (steel, 1e-4))
            a = b * (1 - ε)
            design = build(CableDesign, "thin_tube",
                Region(:bore, Circular(a), polymer),
                Terminal(:core, Region(:tube, Tubular(a, b), metal)),
                Region(:jacket, Offset(1e-3), polymer))
            tube = only(CableData(design).conductors).material
            @test abs(tube.mu_r - metal.mu_r) <= 2eps(metal.mu_r)
        end
        a = b * (1 - 1e-5)
        design = build(CableDesign, "thin_tube",
            Region(:bore, Circular(a), polymer),
            Terminal(:core,
                Region(:tube, Tubular(a, ForwardDiff.Dual(b, 1.0)), copper)),
            Region(:jacket, Offset(1e-3), polymer))
        tube = only(CableData(design).conductors).material
        @test abs(only(ForwardDiff.partials(tube.mu_r))) < 1e-20
    end

    @testset "a wire inside a tube of its copper is a solid conductor" begin
        core = CableData(build(CableDesign, "wire_and_tube",
            Terminal(:core,
                Stack(Region(:core_wire, Circular(1.0e-3), copper),
                    Region(:core_tube, Offset(1.0e-3), copper)))))
        tube = only(core.conductors).material
        @test [only(core.conductors).r_in, only(core.conductors).r_ex] ≈ [0.0, 2.0e-3]
        @test tube.rho ≈ copper.rho && tube.mu_r ≈ 1
    end

    # On Julia 1.12.7, x86_64 Linux, the residue outer^2 - sum(area, shapes) / π
    # was negative at 52 of these 400 radii. It was positive at 58 and zero at 290.
    @testset "a solid core off the origin has zero inner radius" begin
        for r in range(1e-3, 60e-3; length = 400)
            design = build(CableDesign, "solid_core",
                Terminal(:core,
                    Region(:core_metal, Circular(r, Placement(20e-3 + r, 0.0)), copper)),
                Region(:ins, Offset(8e-3), polymer))
            core = CableData(design)
            tube = only(core.conductors).material
            @test only(core.conductors).r_in == 0
            @test tube.rho ≈ copper.rho && tube.mu_r ≈ 1
        end
    end

    @testset "a lay over a strand at the radius 0 keeps it straight" begin
        strand = Repeat(CircularPattern(1; r = 0),
            Region(:core_metal, Circular(0.0425), copper))
        laid = build(CableDesign, "laid_wire",
            Terminal(:core, Lay(Helix(LayRatio(12)), strand)),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        straight = build(CableDesign, "straight_wire", Terminal(:core, strand),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        @test only(LineCableModels.DataModel.strands(first(laid.tree.parts))).N == 0
        input, expected = CableData(laid), CableData(straight)
        @test only(input.conductors).material.rho == only(expected.conductors).material.rho
        @test getproperty.(input.conductors, :mu_r_ins) ==
              getproperty.(expected.conductors, :mu_r_ins) == [1.0]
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
            input = CableData(design)
            @test getproperty.(input.conductors, :r_in) ≈ [0.0, 20.5e-3, 24.5e-3]
            @test getproperty.(input.conductors, :r_ex) ≈ [10.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(input.layers, :material) ==
                  [semicon, polymer, semicon, polymer, polymer]
            @test getproperty.(input.conductors, :layers) == [1:3, 4:4, 5:5]
            @test getproperty.(input.layers, :r_in) ≈
                  [10.5e-3, 11.5e-3, 19.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(input.layers, :r_ex) ≈
                  [11.5e-3, 19.5e-3, 20.5e-3, 24.5e-3, 32.5e-3]
            values = [(row.material.rho, row.material.mu_r) for row in input.conductors]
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
            @test [row.turns for row in input.conductors] ≈
                  [sum(w .* N), 0, 1 / (20 * 26.5e-3)]
            @test [row.flux for row in input.conductors] ≈
                  [sum(w .* r) / 24, 0, 26.5e-3 / 20]
            @test [row.linkage for row in input.conductors] ≈ [
                sum(w[i] * w[j] * min(r[i], r[j]) / max(r[i], r[j])
                for i in 1:3, j in 1:3) / 24^2, 0, 1 / 20^2]
            @test all(isone, getproperty.(input.conductors, :mu_r_ins))
            @test [row.material.alpha for row in input.conductors] ≈
                  [0.00393, 0.00393, 0.0045]
            @test getproperty.(input.stacks, :conductors) == [1:3] &&
                  getproperty.(input.stacks, :axis) == [(0.0, 0.0)]
            @test isempty(only(input.stacks).interior)
        end
        # 37 round wires in parallel, the 36 laid ones longer by their overlength.
        wire = copper.rho / (π * 1.5e-3^2)
        resistance = wire / (1 + 36 / sqrt(1 + (π / 12)^2))
        @test resistance * π * 10.5e-3^2 ≈ 2.3580693965940444e-8
    end

    # The wires of 1.4 mm end 0.1 mm inside the fill of 10.5 mm. The conductor is the circle
    # of the fill, with the resistance of the wires. The fill is no layer.
    @testset "wires smaller than their boundary leave the conductor its outline" begin
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:core_strands_, k), Circular(1.4e-3), copper)))
                   for (k, n) in enumerate((6, 12, 18))]
        armour = Lay(Helix(LayRatio(10)),
            Repeat(CircularPattern(40; r = 26.5e-3),
                Region(:armour_wires, Circular(2.0e-3), steel)))
        input = CableData(build(CableDesign, "coaxial_circular_strands",
            Terminal(:core,
                Group(Region(:core_fill, Circular(10.5e-3), air),
                    Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
            Region(:core_semicon_inner, Offset(1.0e-3), semicon),
            Region(:core_insulation, Offset(8.0e-3), polymer),
            Region(:core_semicon_outer, Offset(1.0e-3), semicon),
            Terminal(:sheath, Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
            Region(:sheath_bedding, Offset(3.0e-3), polymer),
            Terminal(:armour, Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
            Region(:armour_jacket, Offset(4.0e-3), polymer)))
        l = first(input.conductors[1].layers)
        @test [input.conductors[1].r_in, input.conductors[1].r_ex] ≈ [0.0, 10.5e-3]
        @test [input.layers[l].r_in, input.layers[l].r_ex] ≈ [10.5e-3, 11.5e-3]
        @test input.layers[l].material == semicon
        wire = copper.rho / π
        @test input.conductors[1].material.rho / (π * 10.5e-3^2) ≈
              1 / (1.5e-3^2 / wire + 36 * 1.4e-3^2 / (wire * sqrt(1 + (π / 12)^2))) rtol = 1e-12
    end

    @testset "the fills of two wire courses lie inside the conductor" begin
        local polymer = Material(:insulator, 1.0e14, 2.5)
        local air = Material(:insulator, 1.0e14, 1.0)
        for eps_r in (1.0, 4.0)
            compound = Material(:insulator, 1.0e14, eps_r)
            input = CableData(build(CableDesign, "two_courses",
                Terminal(:core,
                    Stack(Region(:centre, Circular(2.0e-3), copper),
                        wires(copper; shape = Circular(1.0e-3), n = 6,
                            lay = LayRatio(12), fill = air, tag = :inner),
                        wires(copper; shape = Circular(1.0e-3), n = 12,
                            lay = LayRatio(12), fill = compound, tag = :outer))),
                Region(:ins, Offset(2.0e-3), polymer),
                Terminal(:screen, Region(:screen, Offset(0.5e-3), copper)),
                Region(:jacket, Offset(2.0e-3), polymer)))
            @test [getproperty.(input.conductors, :r_in) getproperty.(input.conductors, :r_ex)] ≈
                  [0.0 0.006; 0.008 0.0085] rtol = 1e-12
            @test getproperty.(input.conductors, :layers) == [1:1, 2:2]
            @test [getproperty.(input.layers, :r_in) getproperty.(input.layers, :r_ex)] ≈
                  [0.006 0.008; 0.0085 0.0105] rtol = 1e-12
            @test [row.material.eps_r for row in input.layers] == [2.5, 2.5]
        end
    end

    @testset "a fill under metal of its terminal stays inside the tube" begin
        local polymer = Material(:insulator, 1.0e14, 2.5)
        compound = Material(:insulator, 1.0e14, 4.0)
        input = CableData(build(CableDesign, "covered",
            Terminal(:core,
                Stack(
                    Group(Region(:fill, Circular(3.0e-3), compound),
                        Stack(Region(:centre, Circular(1.0e-3), copper),
                            Lay(Helix(LayRatio(12)),
                                Repeat(CircularPattern(6; r = 2.0e-3),
                                    Region(:w, Circular(1.0e-3), copper))))),
                    Region(:tube, Offset(1.0e-3), copper))),
            Region(:ins, Offset(2.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(0.5e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer)))
        @test [getproperty.(input.conductors, :r_in) getproperty.(input.conductors, :r_ex)] ≈
              [0.0 0.004; 0.006 0.006500000000000001] rtol = 1e-12
        @test getproperty.(input.conductors, :layers) == [1:1, 2:2]
        @test [getproperty.(input.layers, :r_in) getproperty.(input.layers, :r_ex)] ≈
              [0.004 0.006; 0.006500000000000001 0.0085] rtol = 1e-12
        @test [row.material.eps_r for row in input.layers] == [2.5, 2.5]
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, which takes Ametani's cylinder of its area and its perimeter, with
    # the resistance of the wire. The fill is no layer.
    @testset "a wire in a rectangular fill is the rectangle of the fill" begin
        local polymer = Material(:insulator, 1.0e14, 2.5)
        input = CableData(build(CableDesign, "square",
            Terminal(:core,
                Group(Region(:fill, Rectangular(20.0e-3, 20.0e-3), polymer),
                    Region(:wire, Circular(5.0e-3), copper))),
            Region(:ins, Offset(2.0e-3), polymer)))
        r_e = 80.0e-3 / 2π
        r_i = sqrt(r_e^2 - 400.0e-6 / π)
        @test [only(input.conductors).r_in, only(input.conductors).r_ex] ≈ [r_i, r_e] rtol = 1e-12
        @test only(input.conductors).material.rho / 400.0e-6 ≈ copper.rho / (π * 5.0e-3^2) rtol = 1e-12
        @test [getproperty.(input.layers, :r_in) getproperty.(input.layers, :r_ex)] ≈
              [r_e r_e+2.0e-3] rtol = 1e-12
        @test [row.material.eps_r for row in input.layers] == [2.5]
    end

    @testset "opposite lays cancel turns" begin
        aligned,
        opposed = map((1, -1)) do dir
            courses = [Lay(Helix(LayRatio(12); dir = k == 2 ? dir : 1),
                           Repeat(CircularPattern(n; r = 3.0e-3k),
                               Region(Symbol(:core_strands_, k), Circular(1.5e-3), copper)))
                       for (k, n) in enumerate((6, 12))]
            core = CableData(build(CableDesign, "core",
                Terminal(:core,
                    Group(Region(:core_fill, Circular(7.5e-3), air),
                        Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
                Region(:core_insulation, Offset(8.0e-3), polymer)))
            return only(core.conductors)
        end
        @test abs(opposed.turns) < aligned.turns
        @test opposed.linkage < aligned.linkage
    end

    # A rectangular fill contains a straight wire and a course of wires in a lay about it.
    # A wire of the course has the overlength of the lay and makes one turn per lay length.
    @testset "laid wires inside a rectangle keep their turns" begin
        a = 1.0e-3
        design = build(CableDesign, "bar",
            Terminal(:core,
                stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(14),
                    boundary = Rectangular(7.0e-3, 6.2e-3), fill = air)),
            Region(:insulation, Offset(1.0e-3), polymer))
        ℓ = hypot(1, π / 14)
        N = 6 / ℓ / (1 + 6 / ℓ) / (2 * 2a * 14)
        @test only(CableData(design).conductors).turns ≈ N rtol = 1e-12
    end

    @testset "designs without coaxial tubes" begin
        strands = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = 1.0e-3), Region(:core_wires, Circular(0.5e-3), copper)))
        core = Stack(
            Terminal(:core,
                Group(Region(:core_fill, Circular(1.5e-3), air),
                    Stack(Region(:core_centre, Circular(0.5e-3), copper), strands))),
            Region(:core_insulation, Offset(1.0e-3), polymer),
            Terminal(:screen, Region(:core_screen, Offset(0.5e-3), copper)))
        cores = Repeat(CircularPattern(3; r = 3.5e-3), core)
        pipe = Region(:pipe_fill, Circular(6.5e-3), polymer)
        three = CableData(build(CableDesign, "three_cores", Enclosure(pipe, cores)))
        @test getproperty.(three.stacks, :conductors) == [7:6, 1:2, 3:4, 5:6]
        @test length(three.stacks) == 4 && three.stacks[1].axis == (0.0, 0.0)
        @test getproperty.(three.layers[three.stacks[1].interior], :material) == [polymer]
        @test_throws ArgumentError CableData(build(CableDesign, "bonded",
            Terminal(:phase, Enclosure(pipe, cores))))
        warm = Material(:conductor, 1.7241e-8, 1, 1, 25, 0.00393)
        @test_throws ArgumentError CableData(build(CableDesign, "two_temperatures",
            Terminal(:core,
                Stack(Region(:core_wire, Circular(1.0e-3), copper),
                    Region(:core_tube, Offset(1.0e-3), warm)))))
    end

    # A sector conductor takes Ametani's tube of its area and perimeter. The layer around it
    # has the thickness of its offset.
    @testset "a sector core is the tube of its area and perimeter" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        input = CableData(build(CableDesign, "sector_core",
            Terminal(:core, Region(:core, sector, copper)),
            Region(:insulation, Offset(1.0e-3), polymer)))
        r_i, r_e = only(input.conductors).r_in, only(input.conductors).r_ex
        @test [r_i, r_e] ≈ [2.3105861599593243e-3, 5.652135443739411e-3] rtol = 1e-12
        @test π * (r_e^2 - r_i^2) ≈ 83.59095280005376e-6 rtol = 1e-12
        @test 2π * r_e ≈ 35.51341437429244e-3 rtol = 1e-12
        @test only(input.conductors).material.rho ≈ copper.rho rtol = 1e-12
        @test [only(input.layers).r_in, only(input.layers).r_ex] ≈
              [r_e, r_e + 1.0e-3] rtol = 1e-12
    end

    # A screen that an offset declares around a sector core is the tube of its thickness. The
    # tube has the resistance and the geometric mean radius of the cross-section of the
    # screen. `gmd` holds the logarithm of a geometric mean radius to 1e-6, and the tube's
    # permeability is four times that logarithm's difference, so it holds to 4e-6. The
    # values are those of the commit 3e15c5a1b.
    @testset "a screen around a sector core is the tube of its thickness" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        input = CableData(build(CableDesign, "screened_sector",
            Terminal(:core, Region(:core, sector, aluminum)),
            Region(:insulation, Offset(1.1e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(0.2e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer)))
        @test getproperty.(input.conductors, :r_in) ≈
              [2.584596240685967e-3, 6.948789605543471e-3] rtol = 1e-12
        @test getproperty.(input.conductors, :r_ex) ≈
              [5.84878960554347e-3, 7.1487896055434695e-3] rtol = 1e-12
        @test [row.material.rho for row in input.conductors] ≈ [2.8264e-8, 1.7241e-8] rtol = 1e-12
        @test [row.material.mu_r for row in input.conductors] ≈
              [1.749196663688495, 5.401337489441598] atol = 4e-6
    end

    # A sector core lies in a fill whose container is the outline of the sector at 2 mm. The
    # conductor is that container, with the resistance of the sector. Ametani's cylinder has
    # the perimeter of the container, and the fill is no layer.
    @testset "a sector core in a fill is the container of the fill" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        container = LineCableModels.resolve(sector, Offset(2.0e-3)).outer
        input = CableData(build(CableDesign, "inside",
            Terminal(:core,
                Group(Region(:fill, container, polymer), Region(:core, sector, copper))),
            Region(:insulation, Offset(1.0e-3), polymer)))
        r_e = perimeter(container) / 2π
        @test only(input.conductors).r_ex ≈ r_e rtol = 1e-12
        @test only(input.conductors).material.rho / area(container) ≈
              copper.rho / area(sector) rtol = 1e-12
        @test [getproperty.(input.layers, :r_in) getproperty.(input.layers, :r_ex)] ≈
              [r_e r_e+1.0e-3] rtol = 1e-12
    end

    # The sector core of a 1 kV cable of three cores has 17 round wires on four arcs about
    # the center of the sector. The conductor is the sector, with the tube of the solid
    # sector and the resistance of the wires. Wires 0.1 mm smaller at the same places leave
    # the tube where it is. The fill is no layer.
    @testset "the conductor of a stranded sector is the sector" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        wedge = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        function strands(a)
            wire = Region(:wires, Circular(a), aluminum)
            arcs = [Repeat(CircularPattern(n; r, start_angle = -φ, span = 2φ), wire)
                    for (n, r, φ) in (
                (3, 4.99e-3, 0.594), (5, 7.09e-3, 0.731), (8, 9.19e-3, 0.8029))]
            return Group(Region(:core_fill, wedge, air),
                Stack(Repeat(CircularPattern(1; r = 2.89e-3), wire), arcs...))
        end
        r_i, r_e = 2.584596240685967e-3, 5.84878960554347e-3
        for a in (1.05e-3, 0.95e-3)
            input = CableData(build(CableDesign, "sector", Terminal(:core, strands(a)),
                Region(:insulation, Offset(1.1e-3), pvc)))
            @test [only(input.conductors).r_in, only(input.conductors).r_ex] ≈ [r_i, r_e] rtol = 1e-9
            @test only(input.conductors).material.rho /
                  (π * (only(input.conductors).r_ex^2 - only(input.conductors).r_in^2)) ≈
                  aluminum.rho / (17π * a^2) rtol = 1e-12
            @test [getproperty.(input.layers, :r_in) getproperty.(input.layers, :r_ex)] ≈
                  [r_e r_e+1.1e-3] rtol = 1e-9
            @test getproperty.(input.layers, :material) == [pvc]
        end
        # A cable has such a core for each phase, under a neutral of 30 wires. Each core
        # has the tube of the core alone and lies about the centroid of its sector. The
        # tubes of the cores overlap. Order 0 computes the cable, and a higher order
        # refuses it.
        r_wire, r_center = 0.79e-3, 14.36e-3
        member = Terminal(:core,
            Stack(strands(1.05e-3), Region(:insulation, Offset(1.1e-3), pvc)))
        cable = build(CableDesign, "three_sectors",
            Enclosure(Region(:filler, Circular(r_center - r_wire), pvc),
                cores(member; r = 0, names = (:a, :b, :c))),
            Terminal(:neutral,
                Group(Region(:neutral_fill, Offset(2r_wire), pvc),
                    Repeat(CircularPattern(30; r = Offset(0)),
                        Region(:neutral_wires, Circular(r_wire), copper)))),
            Region(:jacket, Offset(2.1e-3), pvc))
        input = CableData(cable)
        @test [getproperty.(input.conductors[1:3], :r_in) getproperty.(input.conductors[1:3], :r_ex)] ≈
              repeat([r_i r_e], 3) rtol = 1e-9
        c = first(LineCableModels.centroid(wedge))
        @test [collect(p) for p in getproperty.(input.stacks[2:4], :axis)] ≈
              [[c * cos(φ), c * sin(φ)] for φ in (0, 2π / 3, 4π / 3)] rtol = 1e-9
        system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
            connections = [[:a => 1, :b => 2, :c => 3, :neutral => 4]], id = "three_sectors",
            line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [50.0, 1.0e4])
        @test size(compute(problem, CoaxialFormulation()).Z) == (4, 4, 2)
        @test_throws "the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them" compute(
            problem, CoaxialFormulation(shunt = :series => (order = 1,)))
    end

    # A circle is its own tube, and a solid ellipse takes Ametani's cylinder. The impedance
    # and the admittance of the ellipse approach those of the circle in proportion to ε,
    # the relative difference of its semi-axes. Measured on Julia 1.12.7, x86_64 Linux, as
    # the largest entry from ε = 1e-1 down to 1e-10: at most 0.065 ε for Z and 0.343 ε
    # for Y.
    @testset "a solid ellipse computes as the circle that it approaches" begin
        function result(shape)
            design = build(CableDesign, "core",
                Terminal(:core, Region(:core, shape, copper)),
                Region(:insulation, Offset(4.0e-3), polymer),
                Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
                Region(:jacket, Offset(2.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "core", line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e3, 1.0e5]),
                CoaxialFormulation())
        end
        a = 10.0e-3
        circle = result(Circular(a))
        for ε in (1.0e-2, 1.0e-6, 1.0e-10)
            ellipse = result(LineCableModels.Elliptic(a * (1 + ε), a))
            @test maximum(abs, ellipse.Z - circle.Z) <= 0.07ε * maximum(abs, circle.Z)
            @test maximum(abs, ellipse.Y - circle.Y) <= 0.35ε * maximum(abs, circle.Y)
        end
    end

    # A core has 37 laid wires of 1.4 mm in a round fill of 10.5 mm, and its conductor is the
    # circle of the fill. In an elliptical fill the conductor is the ellipse. The impedance
    # and the admittance approach those of the round fill in proportion to ε, the relative
    # difference of the semi-axes. Measured on Julia 1.12.7, x86_64 Linux, as the largest
    # entry from ε = 1e-2 down to 1e-10: at most 0.0631 ε for Z and 0.275 ε for Y.
    @testset "wires in an elliptical fill compute as in the circle that it approaches" begin
        function result(container)
            courses = [Lay(Helix(LayRatio(12)),
                           Repeat(CircularPattern(n; r = 3.0e-3k),
                               Region(Symbol(:wires_, k), Circular(1.4e-3), copper)))
                       for (k, n) in enumerate((6, 12, 18))]
            design = build(CableDesign, "core",
                Terminal(:core,
                    Group(Region(:core_fill, container, air),
                        Stack(Region(:center, Circular(1.4e-3), copper), courses...))),
                Region(:insulation, Offset(8.0e-3), polymer),
                Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
                Region(:jacket, Offset(3.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "core", line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e3, 1.0e5]),
                CoaxialFormulation())
        end
        b = 10.5e-3
        circle = result(Circular(b))
        for ε in (1.0e-2, 1.0e-6, 1.0e-10)
            ellipse = result(LineCableModels.Elliptic(b * (1 + ε), b))
            @test maximum(abs, ellipse.Z - circle.Z) <= 0.066ε * maximum(abs, circle.Z)
            @test maximum(abs, ellipse.Y - circle.Y) <= 0.28ε * maximum(abs, circle.Y)
        end
    end

    # A core of 1 + 6 wires, a tube and a screen of 12 wires. The current of a laid
    # conductor has the axial field H = N I inside each of its wires' helices. The field of the
    # screen crosses the core, and that of the core ends inside the screen. The terms are the
    # turns times the flux, by hand, and the sign of the mutual one is that of the two lays.
    # The same tubes without lays, declared as the regions of the data, have none.
    @testset "the axial fields of two laid conductors add their self and mutual terms" begin
        a, b, r_screen = 1.5e-3, 0.5e-3, 12.5e-3
        frequencies = [50.0, 1.0e4]
        function inside(design)
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :tube => 2, :screen => 3]], id = design.id,
                line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies), CoaxialFormulation(); trace = true).trace.Zin
        end
        for dir in (1, -1)
            design = build(CableDesign, "laid",
                Terminal(:core,
                    Group(Region(:core_fill, Circular(3a), air),
                        Stack(Region(:center, Circular(a), copper),
                            Lay(Helix(LayRatio(12)),
                                Repeat(CircularPattern(6; r = 2a),
                                    Region(:course, Circular(a), copper)))))),
                Region(:insulation, Offset(5.5e-3), polymer),
                Terminal(:tube, Region(:tube, Offset(1.0e-3), copper)),
                Region(:bedding, Offset(1.0e-3), polymer),
                Terminal(:screen,
                    Group(Region(:screen_fill, Offset(2b), air),
                        Lay(Helix(LayRatio(10); dir),
                            Repeat(CircularPattern(12; r = r_screen),
                                Region(:wires, Circular(b), copper))))),
                Region(:jacket, Offset(2.0e-3), polymer))
            straight = build(CableDesign, "straight",
                (placed.source.material isa LineCableModels.DataModel.CONDUCTOR ?
                 Terminal(placed.source.tag, placed.source) : placed.source
                for placed in CableData(design).regions)...)
            w = 6 / (6 + hypot(1, π / 12))
            N_c, N_s = w / (2 * 2a * 12), dir / (2 * r_screen * 10)
            Φ_c, Φ_s = N_c * (2a)^2, N_s * r_screen^2
            ΔZ = [N_c*Φ_c 0 N_s*Φ_c; 0 0 0; N_s*Φ_c 0 N_s*Φ_s]
            Δ = inside(design) - inside(straight)
            for (k, f) in enumerate(frequencies)
                @test Δ[:, :, k] ≈ im * 2π * f * 4π * 1e-7 * π * ΔZ rtol = 1e-8
            end
        end
    end

    # An open tape and its fill tile one layer. Under a radial field the two carry their
    # currents in parallel, and the admittivity of the layer is the area-weighted sum of theirs.
    @testset "an open dielectric tape is one layer of the composite material" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        input = CableData(build(CableDesign, "open_tape",
            Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            tape(polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound),
            Region(:insulation, Offset(1.0e-3), polymer)))
        @test length(getproperty.(input.layers, :material)) == 2
        layer = first(getproperty.(input.layers, :material))
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        @test layer isa Material{Float64, :insulator}
        @test [input.layers[1].r_in, input.layers[1].r_ex] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / layer.rho ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test layer.eps_r ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test layer.eps_r * layer.tan_delta ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        for ω in 2π .* (50.0, 1.0e3, 1.0e6)
            @test 1 / layer.rho +
                  ω * LineCableModels.ε₀ * layer.eps_r *
                  (layer.tan_delta + im) ≈
                  f * (1 / 1.0e15 + ω * LineCableModels.ε₀ * 3.3 * (2.0e-3 + im)) +
                  (1 - f) * (1 / 1.0e13 + ω * LineCableModels.ε₀ * 2.2 * (5.0e-4 + im)) rtol = 1e-12
        end
    end

    # The same tape and fill give one layer in an interval and outside the filler of an
    # interior. The interior is that of a cable without a conductor, alone and under the fill
    # and the wall of a duct.
    @testset "a tiled tape has the same layer in an interval and an interior" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        part = tape(polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound)
        interval = CableData(build(CableDesign, "interval_tape",
            Terminal(:core, Region(:core, Circular(7.0e-3), copper)),
            part, Region(:insulation, Offset(1.0e-3), polymer)))
        d = 2 * 3.0e-3 / sqrt(3)
        core = Stack(Terminal(:core, Region(:core, Circular(2.0e-3), copper)),
            Region(:insulation, Offset(1.0e-3), polymer))
        cable = Stack(
            Enclosure(Region(:cable_fill, Circular(7.0e-3), air),
                Tuple(Placement(d * cos(θ), d * sin(θ)) => core
                for θ in (π / 2, 7π / 6, 11π / 6))),
            part, Region(:cable_jacket, Offset(1.0e-3), polymer))
        interior = CableData(build(CableDesign, "interior_tape", cable))
        hosted = CableData(build(CableDesign, "hosted_tape", cable,
            Region(:duct_fill, Offset(3.8e-3), air),
            Terminal(:duct, Region(:duct, Offset(2.0e-3), steel)),
            Region(:coating, Offset(1.0e-3), polymer)))
        @test length(only(interval.conductors).layers) == 2
        @test length(interior.stacks[1].interior) == 3
        @test length(hosted.stacks[1].interior) == 4
        l = first(only(interval.conductors).layers)
        expected = interval.layers[l].material
        f = 10.0e-3 * 0.2e-3 / (π * (7.2e-3^2 - 7.0e-3^2))
        @test [interval.layers[l].r_in, interval.layers[l].r_ex] ≈ [7.0e-3, 7.2e-3] rtol = 1e-12
        @test expected.eps_r ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test 1 / expected.rho ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        for input in (interior, hosted)
            k = input.stacks[1].interior[2]
            @test input.layers[k].r_in == interval.layers[l].r_in
            @test input.layers[k].r_ex == interval.layers[l].r_ex
            @test input.layers[k].material.eps_r == expected.eps_r
            @test input.layers[k].material.rho == expected.rho
        end
    end

    @testset "two dielectrics combine into the class of their merged material" begin
        values = (
            1.0e13, 2.4, polymer.mu_r, polymer.T0, polymer.alpha, polymer.rho_thermal,
            polymer.theta_max, 1.0e-4, polymer.sigma_solar)
        @test Material(polymer, air, values...) === Material(Val(:insulator), values...)
        @test Material(polymer, semicon, values...) === Material(Val(:semicon), values...)
        @test Material(semicon, semicon, values...) === Material(Val(:semicon), values...)
        @test_throws MethodError Material(copper, polymer, values...)
    end

    # Construction 10. The cores lie at their centroids. The root has no conductor, so its fill
    # and its common jacket form its interior.
    @testset "the cores of a three-core sector cable sit at their centroids" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = first(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        angles = (0, 2π / 3, 4π / 3)
        input = CableData(build(CableDesign, "three_sector_cores",
            Stack(
                Enclosure(Region(:fill, Circular(11.0e-3), air),
                    Tuple(Placement(c * cos(φ),
                              c * sin(φ),
                              φ) => Stack(
                              Terminal(name, Region(:core, core, copper)),
                              Region(:insulation, Offset(1.0e-3), polymer))
                    for (φ, name) in zip(angles, (:phase_a, :phase_b, :phase_c)))),
                Region(:jacket, Offset(3.0e-3), polymer))))
        @test all(isapprox([row.r_in, row.r_ex],
                      [2.3105861599593243e-3, 5.652135443739411e-3]; rtol = 1e-12)
        for row in input.conductors)
        @test [collect(p) for p in getproperty.(input.stacks, :axis)] ≈
              vcat([[0.0, 0.0]], [[c * cos(φ), c * sin(φ)] for φ in angles]) rtol = 1e-12
        @test isempty(input.stacks[1].conductors)
        @test getproperty.(input.stacks[2:4], :conductors) == [1:1, 2:2, 3:3]
        @test getproperty.(input.conductors, :layers) == [1:1, 2:2, 3:3]
        @test input.stacks[1].interior == 4:5 &&
              all(isempty, getproperty.(input.stacks[2:4], :interior))
        @test getproperty.(input.layers, :material) ==
              [polymer, polymer, polymer, air, polymer]
        @test all(isapprox(input.layers[l].r_ex, input.layers[l].r_in + 1.0e-3;
                      rtol = 1e-12) for l in 1:3)
    end

    # Construction 15: three coaxials in a trefoil, each on the wall of a steel pipe. The
    # members' conductors precede the pipe's, and the fill is the interior of the root.
    @testset "the data of three coaxials in a pipe have their rows" begin
        d = 2 * 22.0e-3 / sqrt(3)
        θs = (π / 2, 7π / 6, 11π / 6)
        coax = Stack(Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            Region(:insulation, Offset(8.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), copper)),
            Region(:jacket, Offset(3.0e-3), polymer))
        design = build(CableDesign, "pipe",
            Stack(
                Enclosure(Region(:fill, Circular(22.0e-3 * (1 + 2 / sqrt(3))), air),
                    Tuple(Placement(d * cos(θ), d * sin(θ)) => coax for θ in θs)),
                Terminal(:pipe, Region(:pipe, Offset(8.0e-3), steel)),
                Region(:coating, Offset(3.0e-3), polymer)))
        input = CableData(design)
        R = 0.04740341184434353
        @test [[row.r_in, row.r_ex] for row in input.conductors] ≈
              [[0, 0.010], [0.018, 0.019], [0, 0.010], [0.018, 0.019], [0, 0.010],
            [0.018, 0.019], [R, R + 0.008]] rtol = 1e-12
        @test [[row.r_in, row.r_ex] for row in input.layers] ≈
              [[0.010, 0.018], [0.019, 0.022], [0.010, 0.018], [0.019, 0.022],
            [0.010, 0.018], [0.019, 0.022], [0, R], [R + 0.008, R + 0.011]] rtol = 1e-12
        @test getproperty.(input.layers, :material) ==
              [polymer, polymer, polymer, polymer, polymer, polymer, air, polymer]
        @test getproperty.(input.conductors, :layers) == [1:1, 2:2, 3:3, 4:4, 5:5, 6:6, 8:8]
        @test getproperty.(input.stacks, :conductors) == [7:7, 1:2, 3:4, 5:6]
        @test getproperty.(input.stacks, :interior) == [7:7, 1:0, 3:2, 5:4]
        @test [collect(p) for p in getproperty.(input.stacks, :axis)] ≈
              vcat([[0.0, 0.0]], [[d * cos(θ), d * sin(θ)] for θ in θs]) rtol = 1e-12
        @test getproperty.(input.conductors, :mu_r_ins) ≈ ones(7) rtol = 1e-12
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1, :screen => 0, :pipe => 0]], id = "pipe", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [50.0])
        # The jackets touch each other and the pipe, in air. Measured against order 80, as the
        # largest entry, Zin differs by 4.2e-13 at order 20 and Pin by 5.6e-8 at order 40. The
        # asymmetry of Pin is 4.9e-16, and Zin has none.
        results = Dict(order => compute(problem,
                           CoaxialFormulation(
                               internal_impedance = :schelkunoff1934 => (; order),
                               insulation_impedance = :ametani1980 => (; order),
                               shunt = :series => (; order)); trace = true)
        for order in (20, 40, 80))
        (; Zin, Pin) = results[80].trace
        @test maximum(abs, results[20].trace.Zin - Zin) <= 1.0e-12 * maximum(abs, Zin)
        @test maximum(abs, results[40].trace.Pin - Pin) <= 1.0e-7 * maximum(abs, Pin)
        @test maximum(abs, Pin[:, :, 1] - transpose(Pin[:, :, 1])) <=
              1.0e-15 * maximum(abs, Pin)
        # Each field at its own order computes what each computes at that order alone.
        mixed = compute(problem,
            CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,),
                insulation_impedance = :ametani1980 => (order = 20,),
                shunt = :series => (order = 40,)); trace = true)
        @test mixed.trace.Zin == results[20].trace.Zin
        @test mixed.trace.Pin == results[40].trace.Pin
        @test maximum(abs, Zin[:, :, 1] - transpose(Zin[:, :, 1])) <=
              1.0e-15 * maximum(abs, Zin)
    end

    # Construction 16: three round cores in a steel pipe, the geometry of the reference
    # case `three_cores_steel_pipe`. Each member is at the origin, turned, with its core's
    # circle off its origin. The member lies about the circle's center, the centroid of its
    # terminal. Cores at their own centers give the same input, equal to the bit on
    # Julia 1.12.7.
    @testset "a member lies about the centroid of its first terminal" begin
        offset = 2 * 28.0e-3 / sqrt(3)
        angles = (0.0, 2π / 3, 4π / 3)
        names = (:a, :b, :c)
        off = Circular(19.5e-3, Placement(offset, 0.0))
        turned = Tuple(Placement(0.0,
                           0.0,
                           θ) => Stack(
                           Terminal(name, Region(name, off, copper)),
                           Region(Symbol(name, :_insulation), Offset(8.5e-3), polymer))
        for (name, θ) in zip(names, angles))
        placed = Tuple(Placement(offset * cos(θ),
                           offset * sin(θ),
                           θ) => Stack(
                           Terminal(name, Region(name, Circular(19.5e-3), copper)),
                           Region(Symbol(name, :_insulation), Offset(8.5e-3), polymer))
        for (name, θ) in zip(names, angles))
        pipe,
        own = [CableData(build(CableDesign, "pipe_type",
                   Enclosure(Region(:filler, Circular(62.0e-3), polymer), members),
                   Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
                   Region(:jacket, Offset(5.0e-3), polymer)))
               for members in (turned, placed)]
        centers = vcat([[0.0, 0.0]], [[offset * cos(θ), offset * sin(θ)] for θ in angles])
        @test [collect(p) for p in getproperty.(pipe.stacks, :axis)] ≈ centers rtol = 1e-12
        @test [getproperty.(pipe.conductors, :r_in) getproperty.(pipe.conductors, :r_ex)] ≈
              [0 19.5e-3; 0 19.5e-3; 0 19.5e-3; 62.0e-3 65.0e-3] rtol = 1e-12
        @test [getproperty.(pipe.layers, :r_in) getproperty.(pipe.layers, :r_ex)] ≈
              [19.5e-3 28.0e-3; 19.5e-3 28.0e-3; 19.5e-3 28.0e-3; 0 62.0e-3;
               65.0e-3 70.0e-3] rtol = 1e-12
        @test getproperty.(pipe.stacks, :conductors) == [4:4, 1:1, 2:2, 3:3]
        @test getproperty.(pipe.stacks, :interior) == [4:4, 1:0, 2:1, 3:2]
        @test getproperty.(pipe.conductors, :layers) == [1:1, 2:2, 3:3, 5:5]
        @test getproperty.(pipe.stacks, :members) == [[2, 3, 4], Int[], Int[], Int[]]
        @test own.conductors == pipe.conductors
        @test own.layers == pipe.layers
        @test own.stacks == pipe.stacks
    end

    # Construction 17: three wires around a central rod in a fill, under a binder tape. The
    # rod and the fill form the filler, one layer from the center to the tape. Its material
    # weighs the two by their areas, π mm² and 13.3125π mm², equal to the bit on Julia 1.12.7.
    # The tape is the annulus outside the filler.
    @testset "an interior is its filler and the annuli outside it" begin
        wire = Stack(Terminal(:core, Region(:core, Circular(0.5e-3), copper)),
            Region(:insulation, Offset(0.25e-3), polymer))
        input = CableData(build(
            CableDesign, "rod", Region(:rod, Circular(1.0e-3), polymer),
            Enclosure(Region(:fill, Offset(3.0e-3), air),
                Tuple(Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)) => wire
                for θ in (0.0, 2π / 3, 4π / 3))),
            Region(:binder, Offset(0.2e-3), polymer)))
        span = input.stacks[1].interior
        filler, binder = getproperty.(input.layers[span], :material)
        @test [getproperty.(input.layers[span], :r_in) getproperty.(input.layers[span], :r_ex)] ≈
              [0 4.0e-3; 4.0e-3 4.2e-3] rtol = 1e-12
        @test filler.eps_r ≈ (polymer.eps_r + 13.3125 * air.eps_r) / 14.3125 rtol = 1e-14
        @test filler.rho ≈ 14.3125 * polymer.rho rtol = 1e-14
        @test binder == polymer
    end

    # Construction 18: a three-core cable without a metallic layer inside a steel duct. The
    # cable is a member of the duct's stack, off the duct's axis and then on it. It has no
    # terminal, so its cores are members of the duct's stack at their own centers. Its fill
    # and jacket join the duct's filler. The filler weighs the air, 102π mm², and the jacket,
    # 15π mm², equal to the bit on Julia 1.12.7.
    #
    # The same cable on the duct's axis, declared as the layers of one stack, has its fill as
    # the filler. Its jacket and the duct's fill are then annuli outside the filler.
    @testset "a sub-cable with no conductor of its own gives its members and regions to its container" begin
        d = 2 * 3.0e-3 / sqrt(3)
        angles = (π / 2, 7π / 6, 11π / 6)
        core = Stack(Terminal(:core, Region(:core, Circular(2.0e-3), copper)),
            Region(:insulation, Offset(1.0e-3), polymer))
        cable = Stack(
            Enclosure(Region(:cable_fill, Circular(7.0e-3), air),
                Tuple(Placement(d * cos(θ), d * sin(θ)) => core for θ in angles)),
            Region(:cable_jacket, Offset(1.0e-3), polymer))
        for x in (2.0e-3, 0.0)
            input = CableData(build(CableDesign, "duct",
                Enclosure(Region(:duct_fill, Circular(12.0e-3), air),
                    (Placement(x, 0.0) => cable,)),
                Terminal(:duct, Region(:duct, Offset(2.0e-3), steel)),
                Region(:coating, Offset(1.0e-3), polymer)))
            @test getproperty.(input.stacks, :members) == [[2, 3, 4], Int[], Int[], Int[]]
            @test [collect(p) for p in getproperty.(input.stacks[2:4], :axis)] ≈
                  [[x + d * cos(θ), d * sin(θ)] for θ in angles] rtol = 1e-12
            f = only(input.stacks[1].interior)
            @test [input.layers[f].r_in, input.layers[f].r_ex] ≈ [0, 12.0e-3] rtol = 1e-12
            @test input.layers[f].material.eps_r ≈
                  (102 * air.eps_r + 15 * polymer.eps_r) / 117 rtol = 1e-14
        end
        centered = CableData(build(CableDesign, "duct", cable,
            Region(:duct_fill, Offset(4.0e-3), air),
            Terminal(:duct, Region(:duct, Offset(2.0e-3), steel)),
            Region(:coating, Offset(1.0e-3), polymer)))
        span = centered.stacks[1].interior
        @test [getproperty.(centered.layers[span], :r_in) getproperty.(centered.layers[span], :r_ex)] ≈
              [0 7.0e-3; 7.0e-3 8.0e-3; 8.0e-3 12.0e-3] rtol = 1e-12
        @test [row.material.eps_r for row in centered.layers[span]] ≈
              [air.eps_r, polymer.eps_r, air.eps_r] rtol = 1e-14
    end

    # A sub-cable before a core gives the pipe's members in conductor order.
    # The pipe lists the stacks 2, 3 and 4, in that order.
    @testset "a sub-cable before a core gives its container members in conductor order" begin
        wires = [Stack(Terminal(name, Region(name, Circular(1.5e-3), copper)),
                     Region(Symbol(name, :_insulation), Offset(0.5e-3), polymer))
                 for name in (:w1, :w2)]
        cable = Stack(
            Enclosure(Region(:t_fill, Circular(6.0e-3), air),
                (Placement(3.0e-3, 0.0) => wires[1],
                    Placement(-3.0e-3, 0.0) => wires[2])),
            Region(:t_jacket, Offset(1.0e-3), air))
        core = Stack(Terminal(:core, Region(:core, Circular(6.0e-3), copper)),
            Region(:core_insulation, Offset(2.0e-3), polymer))
        members = [Placement(-12.0e-3, 0.0) => cable,
            Placement(14.0e-3, 0.0) => core]
        input = CableData(build(CableDesign, "pipe",
            Enclosure(Region(:fill, Circular(30.0e-3), air), Tuple(members)),
            Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
            Region(:coating, Offset(2.0e-3), polymer)))
        @test getproperty.(input.stacks, :members) == [[2, 3, 4], Int[], Int[], Int[]]
        @test getproperty.(input.stacks[2:4], :conductors) == [1:1, 2:2, 3:3]
        @test [first(row.axis) for row in input.stacks[2:4]] ≈ [-9.0e-3, -15.0e-3, 14.0e-3]
    end

    # Construction 19: a terminal of two courses of 6 and 12 wires at the lay ratio 12. The
    # courses lie around a polymer rod in one group. The rod and the fill lie inside the
    # container of the group, and the tube of the terminal starts at the axis. The tube has
    # the resistance of the 18 wires, each longer by its overlength. It is an equivalent
    # tube, as Ametani's is.
    @testset "a fill around a rod and the wires of a terminal gives a tube from the axis" begin
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circular(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        input = CableData(build(CableDesign, "rod",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.5e-3), air),
                    Stack(Region(:rod, Circular(1.5e-3), polymer), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer)))
        @test [only(input.conductors).r_in, only(input.conductors).r_ex] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.rho * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test only(input.conductors).material.rho / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    # Construction 21: one insulated core in a steel pipe, on its axis and 6 mm off it. The
    # pipe's fill is the filler of the root, from its axis to the pipe.
    @testset "a single core in a pipe has the pipe's fill as its filler" begin
        core = Stack(Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            Region(:insulation, Offset(2.0e-3), polymer))
        for offset in (0.0, 6.0e-3)
            input = CableData(build(CableDesign, "pipe",
                Enclosure(Region(:fill, Circular(30.0e-3), air),
                    (Placement(offset, 0.0) => core,)),
                Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
                Region(:coating, Offset(2.0e-3), polymer)))
            @test [getproperty.(input.conductors, :r_in) getproperty.(input.conductors, :r_ex)] ≈
                  [0.0 10.0e-3; 30.0e-3 33.0e-3] rtol = 1e-12
            f = only(input.stacks[1].interior)
            @test [input.layers[f].r_in, input.layers[f].r_ex] ≈ [0, 30.0e-3] rtol = 1e-12
            @test input.layers[f].material == air
            @test collect(input.stacks[2].axis) ≈ [offset, 0.0] rtol = 1e-12
        end
    end

    # Construction 20: one coaxial in a steel pipe, on its axis and 5 mm off it. The filler is
    # the pipe's fill, from the axis to the pipe.
    @testset "the filler of a pipe reaches from its axis to the pipe" begin
        coax = Stack(Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            Region(:insulation, Offset(8.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), copper)),
            Region(:jacket, Offset(3.0e-3), polymer))
        for offset in (0.0, 5.0e-3)
            enclosure = Enclosure(Region(:fill, Circular(30.0e-3), air),
                (Placement(offset, 0.0) => coax,))
            input = CableData(build(CableDesign, "pipe",
                Stack(enclosure, Terminal(:pipe, Region(:pipe, Offset(8.0e-3), steel)),
                    Region(:coating, Offset(3.0e-3), polymer))))
            f = only(input.stacks[1].interior)
            @test [input.layers[f].r_in, input.layers[f].r_ex] ≈ [0, 30.0e-3] rtol = 1e-12
        end
    end

    # The cores of these cables lie in one filler and one jacket, with no metallic layer
    # around them. The flexible cable has three phase cores that touch each other and three
    # earth cores in the gaps between them. The second cable has six cores around a pilot
    # wire. The control cable has 8 and 16 cores in two layers.
    @testset "the cores of one jacket compute as cables of their own at their places" begin
        pvc = Material(:insulator, 1.0e13, 4.0)
        phase = Stack(core(copper; r = 1.5e-3), insulation(pvc; t = 0.8e-3))
        earth = Stack(core(copper; r = 0.4e-3), insulation(pvc; t = 0.3e-3))
        signal = Stack(core(copper; r = 0.7e-3), insulation(pvc; t = 0.5e-3))
        r, g = 2.3e-3 / sinpi(1 / 3), 3.6e-3
        flexible = [Placement(d * cospi(θ), d * sinpi(θ)) => Terminal(name, part)
                    for (name, part, d, θ) in (
            (:a, phase, r, 0), (:b, phase, r, 2 / 3), (:c, phase, r, 4 / 3),
            (:e1, earth, g, 1 / 3), (:e2, earth, g, 1), (:e3, earth, g, 5 / 3))]
        around = cores(Terminal(:core, signal); r = 2.4e-3,
            names = (:c1, :c2, :c3, :c4, :c5, :c6))
        pilot = [Placement(0.0, 0.0) => Terminal(:pilot, signal); around...]
        layers = [cores(Terminal(:core, signal); r = 1.2e-3 / sinpi(1 / n),
                      names = Tuple(Symbol(prefix, k) for k in 1:n))
                  for (prefix, n) in ((:inner, 8), (:outer, 16))]
        control = [first(layers)..., last(layers)...]
        for (members, container) in ((flexible, 5.5e-3), (pilot, 4.0e-3), (control, 8.0e-3))
            names = [member.name for (place, member) in members]
            cable = build(CableDesign, "cores",
                Enclosure(Region(:filler, Circular(container), pvc), Tuple(members)),
                jacket(pvc; t = 1.5e-3))
            @test [row.name for row in cable.terminals] == names
            at = Placement(0.0, -1.0)
            whole = build(CableSystem, [cable], [at];
                connections = [[name => k for (k, name) in enumerate(names)]],
                id = "whole", line_length = 1.0)
            apart = build(CableSystem,
                [build(CableDesign, String(name), member.second)
                 for (name, member) in zip(names, members)],
                [at * place for (place, member) in members];
                connections = [[name => k] for (k, name) in enumerate(names)],
                id = "apart", line_length = 1.0)
            results = map((whole, apart)) do system
                return compute(
                    LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                        frequencies = [50.0, 1.0e4]),
                    CoaxialFormulation())
            end
            @test size(first(results).Z) == (length(names), length(names), 2)
            @test first(results).Z ≈ last(results).Z rtol = 1e-12
            @test first(results).Y ≈ last(results).Y rtol = 1e-12
        end
    end

    # A rectangular duct of 60 mm by 30 mm contains three insulated cores side by side. With
    # a wall of polymer, or with none, no conductor surrounds the cores, and they compute as
    # cables of their own at their places.
    #
    # A wall of aluminum makes the duct a pipe. Its filler ends at the outer radius of
    # Ametani's cylinder of the rectangle, which is 180 mm / 2π. The tube of the wall begins
    # there and has the thickness of the wall. That tube is Ametani's cylinder of the wall,
    # with its area and its outer perimeter. The pipe computes as the round pipe of that
    # tube, with the resistance and the geometric mean radius of the wall. Each pair of
    # results is equal to the bit on Julia 1.12.7.
    @testset "a rectangular duct is the pipe of its perimeter" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        part = Stack(core(copper; r = 5.0e-3), insulation(polymer; t = 3.0e-3))
        members = [Placement(x, 0.0) => Terminal(name, part)
                   for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
        components = Tuple(members)
        w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
        ducts = [build(
                     CableDesign, "duct", duct(air; shape = Rectangular(w, h), components),
                     layers...) for layers in ((jacket(polymer; t, tag = :wall),), ())]
        trunk = build(
            CableDesign, "trunk", duct(air; shape = Rectangular(w, h), components),
            Terminal(:trunk, sheath(aluminum; t, tag = :trunk)), jacket(polymer; t = 2.0e-3))
        input = CableData(trunk)
        c = (w + h) / π
        f = only(input.stacks[1].interior)
        @test [input.layers[f].r_in, input.layers[f].r_ex] ≈ [0, c] rtol = 1e-12
        @test [input.conductors[4].r_in, input.conductors[4].r_ex] ≈ [c, c + t] rtol = 1e-12
        @test [input.layers[end].r_in, input.layers[end].r_ex] ≈
              [c + t, c + t + 2.0e-3] rtol = 1e-12
        wall = only(placed for placed in trunk.regions if placed.source.tag == :trunk)
        @test π * (input.conductors[4].r_ex^2 - input.conductors[4].r_in^2) ≈
              area(wall.shape) rtol = 1e-12
        @test 2π * input.conductors[4].r_ex ≈ perimeter(boundary(wall.shape)) rtol = 1e-12
        tube = build(CableDesign, "tube", duct(air; shape = Circular(c), components),
            Terminal(:trunk,
                Region(:trunk, Tubular(c, c + t), aluminum.rho / area(wall.shape),
                    LineCableModels.DataModel.gmr(wall.shape, aluminum.mu_r),
                    aluminum.T0, aluminum.alpha)),
            jacket(polymer; t = 2.0e-3))
        at = Placement(0.0, -1.0)
        apart = build(CableSystem,
            [build(CableDesign, String(member.name), member) for (place, member) in members],
            [at * place for (place, member) in members];
            connections = [[:a => 1], [:b => 2], [:c => 3]], id = "apart", line_length = 1.0)
        systems = [apart;
                   [build(CableSystem, [design], [at];
                        connections = [[name => k for (k, name) in enumerate(names)]],
                        id = design.id, line_length = 1.0)
                    for (design, names) in (
                       (first(ducts), (:a, :b, :c)), (last(ducts), (:a, :b, :c)),
                       (trunk, (:a, :b, :c, :trunk)), (tube, (:a, :b, :c, :trunk)))]]
        cables, walled,
        bare,
        piped,
        expected = map(systems) do system
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation())
        end
        for result in (walled, bare)
            @test result.Z ≈ cables.Z rtol = 1e-12
            @test result.Y ≈ cables.Y rtol = 1e-12
        end
        @test size(piped.Z) == (4, 4, 2)
        @test piped.Z ≈ expected.Z rtol = 1e-12
        @test piped.Y ≈ expected.Y rtol = 1e-12
    end

    # These cables have one core, and the builders declare them from the inside out. The
    # first four are a solid wire, an insulated core, a core with tubes of conductors and
    # insulators, and a tube around a filler. The next five have a conductor of wires
    # inside a circle, with a fill and a lay, about a central wire or around a filler. The
    # last one adds a ring of wires under a tape, with a terminal of its own. Each cable
    # reduces to circles and annuli. The cable that declares the regions of its data has the
    # same data.
    @testset "the cables of one core reduce to circles and annuli" begin
        oil = Material(:insulator, 1.0e12, 2.2)
        a, b, w, t = 1.5e-3, 0.5e-3, 10.0e-3, 0.1e-3
        strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
            boundary = Circular(5a), fill = air)
        hollow = stranded(copper; shape = Circular(a), n = (12, 18), lay = LayRatio(12),
            boundary = Offset(4a), fill = oil)
        solid_wire = @design "solid_wire" begin
            @terminal :core begin
                core(copper; r = 4.0e-3)
            end
        end
        insulated_wire = @design "insulated_wire" begin
            @terminal :core begin
                core(copper; r = 4.0e-3)
                insulation(polymer; t = 1.0e-3)
            end
        end
        core_and_tubes = @design "core_and_tubes" begin
            @terminal :core begin
                core(copper; r = 10.0e-3)
                screen(semicon; t = 1.0e-3)
                insulation(polymer; t = 8.0e-3)
                screen(semicon; t = 1.0e-3)
            end
            @terminal :sheath begin
                sheath(copper; t = 1.0e-3)
                bedding(polymer; t = 2.0e-3)
            end
            @terminal :armor begin
                sheath(steel; t = 3.0e-3, tag = :armor)
                jacket(polymer; t = 4.0e-3)
            end
        end
        tube_and_filler = @design "tube_and_filler" begin
            filler(oil; shape = Circular(5.0e-3))
            @terminal :core begin
                solid(copper; shape = Offset(5.0e-3))
                insulation(polymer; t = 8.0e-3)
            end
        end
        bare_strands = @design "bare_strands" begin
            @terminal :core begin
                strands
            end
        end
        bare_rods = @design "bare_rods" begin
            @terminal :core begin
                core(copper; r = a)
                stranded(
                    copper; shape = Rectangular(2a, 2a), n = (6, 12), lay = LayRatio(12),
                    boundary = Offset(4a), fill = air)
            end
        end
        strands_and_filler = @design "strands_and_filler" begin
            filler(oil; shape = Circular(4a))
            @terminal :core begin
                hollow
            end
        end
        insulated_strands = @design "insulated_strands" begin
            @terminal :core begin
                strands
                insulation(polymer; t = 8.0e-3)
            end
        end
        insulated_hollow = @design "insulated_strands_and_filler" begin
            filler(oil; shape = Circular(4a))
            @terminal :core begin
                hollow
                insulation(polymer; t = 8.0e-3)
            end
        end
        screened_strands = @design "screened_strands" begin
            @terminal :core begin
                strands
                tape(semicon; w = 20.0e-3, t = 0.5e-3, lay = LayRatio(10), fill = air,
                    tag = :binder)
                insulation(polymer; t = 8.0e-3)
            end
            @terminal :screen begin
                wires(copper; shape = Circular(b), n = 40, lay = LayRatio(10), fill = air,
                    tag = :screen)
                tape(copper; w, t, lay = LayRatio(10))
                jacket(polymer; t = 2.0e-3)
            end
        end
        # Each cable with the radii of its tubes, the radii of its layers and the resistance
        # of each conductor. The wires of a conductor carry its current in parallel. `wire`
        # is the resistance of one wire and `ℓ` the overlength of its lay.
        wire = copper.rho / (π * a^2)
        ℓ = hypot(1, π / 12)
        cases = [
            (solid_wire, [0.0 4.0e-3], zeros(0, 2), [copper.rho / (π * 4.0e-3^2)]),
            (insulated_wire, [0.0 4.0e-3], [4.0e-3 5.0e-3], [copper.rho / (π * 4.0e-3^2)]),
            (core_and_tubes, [0.0 10.0e-3; 20.0e-3 21.0e-3; 23.0e-3 26.0e-3],
                [10.0e-3 11.0e-3; 11.0e-3 19.0e-3; 19.0e-3 20.0e-3; 21.0e-3 23.0e-3;
                 26.0e-3 30.0e-3],
                [copper.rho / (π * 10.0e-3^2), copper.rho / (π * 41.0e-6),
                    steel.rho / (π * 147.0e-6)]),
            (tube_and_filler, [5.0e-3 10.0e-3], [10.0e-3 18.0e-3],
                [copper.rho / (π * 75.0e-6)]),
            (bare_strands, [0.0 5a], zeros(0, 2), [wire / (1 + 18 / ℓ)]),
            (bare_rods, [0.0 5a], zeros(0, 2), [copper.rho / (π * a^2 + 18 * 4a^2 / ℓ)]),
            (strands_and_filler, [4a 8a], zeros(0, 2), [wire * ℓ / 30]),
            (insulated_strands, [0.0 5a], [5a 5a+8.0e-3], [wire / (1 + 18 / ℓ)]),
            (insulated_hollow, [4a 8a], [8a 8a+8.0e-3], [wire * ℓ / 30]),
            (screened_strands, [0.0 5a; 16.0e-3 17.1e-3],
                [5a 8.0e-3; 8.0e-3 16.0e-3; 17.1e-3 19.1e-3],
                [wire / (1 + 18 / ℓ), copper.rho * hypot(1, π / 10) / (40π * b^2 + w * t)])]
        for (design, tubes, layers, R) in cases
            # The regions of the data of a round cable are circles and annuli.
            input = CableData(design)
            @test all(placed -> placed.shape isa Union{Circular, Tubular}, input.regions)
            # A cable that declares the regions of the data has the same data, except the
            # axial field of each laid conductor, which no region contains.
            declared = build(CableDesign, design.id,
                (placed.source.material isa LineCableModels.DataModel.CONDUCTOR ?
                 Terminal(placed.source.tag, placed.source) : placed.source
                for placed in input.regions)...)
            again = CableData(declared)
            axial = (; turns = 0.0, flux = 0.0, linkage = 0.0)
            @test again.conductors == [(; row..., axial...) for row in input.conductors]
            @test all(getfield(again, field) == getfield(input, field)
            for field in fieldnames(typeof(input)) if field != :conductors)
            @test [getproperty.(input.conductors, :r_in) getproperty.(input.conductors, :r_ex)] ≈
                  tubes rtol = 1e-12
            @test [[row.r_in for row in input.layers] [row.r_ex for row in input.layers]] ≈
                  layers rtol = 1e-12
            @test [row.material.rho / (π * (row.r_ex^2 - row.r_in^2))
                   for row in input.conductors] ≈ R rtol = 1e-12
            names = Tuple(row.name for row in design.terminals)
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[name => k for (k, name) in enumerate(names)]],
                id = design.id, line_length = 1.0)
            result = compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation())
            @test size(result.Z) == (length(names), length(names), 2)
        end
    end

    # A tube of 1 mm lies on a rectangular filler of 10 mm by 5 mm. No conductor and no
    # layer lies before it, and it takes Ametani's cylinder of its own cross-section. The
    # inner radius of the cylinder is the perimeter of the filler over 2π. A layer that an
    # offset declares on such a filler is a region of the data. It lies inside the tube and
    # is in no interval.
    #
    # A tube of 2 mm on an elliptical filler approaches the tube on the round filler in
    # proportion to ε, the relative difference of the semi-axes. Measured on Julia 1.12.7,
    # x86_64 Linux, as the largest entry from ε = 1e-1 down to 1e-10: at most 0.044 ε for Z
    # and 0.218 ε for Y.
    @testset "a tube on a filler that is not round is the cylinder of its cross-section" begin
        bar = filler(polymer; shape = Rectangular(10.0e-3, 5.0e-3))
        tube = Terminal(:tube, sheath(copper; t = 1.0e-3))
        design = build(CableDesign, "hollow_bar", bar, tube, jacket(polymer; t = 2.0e-3))
        input = CableData(design)
        r = 30.0e-3 / 2π
        @test [only(input.conductors).r_in, only(input.conductors).r_ex] ≈ [r, r + 1.0e-3] rtol = 1e-12
        @test only(input.conductors).material.rho / (π * ((r + 1.0e-3)^2 - r^2)) ≈
              copper.rho / area(design.regions[2].shape) rtol = 1e-12
        @test [only(input.layers).r_in, only(input.layers).r_ex] ≈
              [r + 1.0e-3, r + 3.0e-3] rtol = 1e-12
        lined = build(CableDesign, "lined_bar", bar,
            insulation(polymer; t = 0.5e-3, tag = :liner), tube)
        input = CableData(lined)
        @test [placed.source.tag for placed in input.regions] == [:filler, :liner, :tube]
        @test only(input.conductors).r_in ≈ r + 0.5e-3 rtol = 1e-12
        @test isempty(input.layers)
        function result(shape)
            hollow = build(CableDesign, "hollow", filler(polymer; shape),
                Terminal(:core, solid(copper; shape = Offset(2.0e-3))),
                insulation(polymer; t = 4.0e-3),
                Terminal(:sheath, sheath(copper; t = 1.0e-3)), jacket(polymer; t = 2.0e-3))
            system = build(CableSystem, [hollow], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "hollow", line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e3, 1.0e5]),
                CoaxialFormulation())
        end
        a = 5.0e-3
        circle = result(Circular(a))
        for ε in (1.0e-2, 1.0e-6, 1.0e-10)
            ellipse = result(LineCableModels.Elliptic(a * (1 + ε), a))
            @test maximum(abs, ellipse.Z - circle.Z) <= 0.05ε * maximum(abs, circle.Z)
            @test maximum(abs, ellipse.Y - circle.Y) <= 0.22ε * maximum(abs, circle.Y)
        end
    end

    # The test computes a rod with a tube on it in one terminal. It also computes the two
    # as terminals on one connection, with a film of 1 μm between them. Metals of one
    # permeability agree. Measured on Julia 1.12.7, x86_64 Linux, at 50 Hz and 1 kHz: the
    # resistance within 2.2 % and the reactance within 1.2 %. A tube of iron around copper
    # shields it. At 50 Hz the merged region has less than a tenth of the resistance of the
    # layers, and `CableData` warns.
    @testset "one region stands for metals of one permeability" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        lead = Material(:conductor, 2.14e-7, 1, 1, 20, 0.004)
        iron = Material(:conductor, 1.0e-7, 1, 300, 20, 0.005)
        function results(rod, tube)
            inner = Region(:rod, Circular(10.0e-3), rod)
            outer = Region(:tube, Offset(2.0e-3), tube)
            merged = build(CableDesign, "merged", Terminal(:core, Stack(inner, outer)),
                Region(:insulation, Offset(5.0e-3), polymer))
            layers = build(CableDesign, "layers", Terminal(:core, inner),
                Region(:film, Offset(1.0e-6), polymer), Terminal(:tube, outer),
                Region(:insulation, Offset(5.0e-3), polymer))
            return map(((merged, [:core => 1]), (layers, [:core => 1, :tube => 1]))) do case
                system = build(CableSystem, [first(case)], [Placement(0.0, -1.0)];
                    connections = [last(case)], id = first(case).id, line_length = 1.0)
                return compute(
                    LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                        frequencies = [50.0, 1.0e3]),
                    CoaxialFormulation()).Z[1, 1, :]
            end
        end
        for (rod, tube) in ((copper, aluminum), (copper, lead), (aluminum, copper))
            merged, layers = @test_logs results(rod, tube)
            @test real(merged) ≈ real(layers) rtol = 2.5e-2
            @test imag(merged) ≈ imag(layers) rtol = 1.5e-2
        end
        merged,
        layers = @test_logs (:warn, r"merges metals of different relative permeability") results(
            copper, iron)
        @test real(merged[1]) < 0.1 * real(layers[1])
    end
end
