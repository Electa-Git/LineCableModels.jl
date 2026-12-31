using LinearAlgebra: Diagonal
using LineCableModels: resolve

@testset "Cable data of designs" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))

    @testset "a wire is its own tube" begin
        core = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        wire = CableData(build(CableDesign, "insulated_wire", core,
            Solid(:core_insulation, offset(core, 1.0e-3), polymer)))
        tube = only(conductors(wire)).material
        @test [only(conductors(wire)).r_in, only(conductors(wire)).r_ex] ≈ [0.0, 0.0425]
        @test tube.electric.ρ ≈ copper.electric.ρ && tube.electric.μᵣ ≈ 1
        @test [only(dielectrics(wire)).r_in, only(dielectrics(wire)).r_ex] ≈
              [0.0425, 0.0435]
    end

    # The series term of an interval is the sum over its layers, each with its permeability.
    @testset "a magnetic layer adds its own term to the impedance" begin
        f = 50.0
        Zin = map((1.0, 4.0)) do mu_r
            core = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
            inner = Solid(:inner, offset(core, 2.0e-3), polymer)
            design = build(CableDesign, "layers", core, inner,
                Solid(:outer, offset(inner, 3.0e-3),
                    Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3, mu_r))))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1]], id = "layers", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0));
                frequencies = [f])
            only(compute(problem, CoaxialFormulation(); trace = true).trace.Zin)
        end
        @test Zin[2] - Zin[1] ≈
              im * 2π * f * LineCableModels.Engine.μ₀ / 2π * 3 * log(15 / 12) rtol = 1e-10
    end

    @testset "a thin annulus keeps its permeability" begin
        # Bounds measured on Julia 1.12.7, x86_64 Linux, with b = 30 mm.
        b = 0.03
        for (metal, ε) in ((copper, 1e-3), (copper, 1e-5), (copper, 1e-8), (steel, 1e-4))
            a = b * (1 - ε)
            wall = Terminal(:core, Solid(:tube, Tubular(a, b), metal))
            design = build(CableDesign, "thin_tube",
                Solid(:bore, Circular(a), polymer), wall,
                Solid(:jacket, offset(wall, 1e-3), polymer))
            tube = only(conductors(CableData(design))).material
            @test abs(tube.electric.μᵣ - metal.electric.μᵣ) <= 2eps(metal.electric.μᵣ)
        end
        a = b * (1 - 1e-5)
        wall = Terminal(:core,
            Solid(:tube, Tubular(a, ForwardDiff.Dual(b, 1.0)), copper))
        design = build(CableDesign, "thin_tube",
            Solid(:bore, Circular(a), polymer), wall,
            Solid(:jacket, offset(wall, 1e-3), polymer))
        tube = only(conductors(CableData(design))).material
        @test abs(only(ForwardDiff.partials(tube.electric.μᵣ))) < 1e-20
    end

    @testset "a wire inside a tube of its copper is a solid conductor" begin
        wire = Solid(:core_wire, Circular(1.0e-3), copper)
        core = CableData(build(CableDesign, "wire_and_tube",
            Terminal(:core,
                Group(wire, Solid(:core_tube, offset(wire, 1.0e-3), copper)))))
        tube = only(conductors(core)).material
        @test [only(conductors(core)).r_in, only(conductors(core)).r_ex] ≈ [0.0, 2.0e-3]
        @test tube.electric.ρ ≈ copper.electric.ρ && tube.electric.μᵣ ≈ 1
    end

    # On Julia 1.12.7, x86_64 Linux, the residue outer^2 - sum(area, shapes) / π
    # was negative at 52 of these 400 radii. It was positive at 58 and zero at 290.
    @testset "a solid core off the origin has zero inner radius" begin
        for r in range(1e-3, 60e-3; length = 400)
            metal = Terminal(:core,
                Solid(:core_metal, Circular(r, Placement(20e-3 + r, 0.0)), copper))
            design = build(CableDesign, "solid_core", metal,
                Solid(:ins, offset(metal, 8e-3), polymer))
            core = CableData(design)
            tube = only(conductors(core)).material
            @test only(conductors(core)).r_in == 0
            @test tube.electric.ρ ≈ copper.electric.ρ && tube.electric.μᵣ ≈ 1
        end
    end

    @testset "a lay over a strand at the radius 0 keeps it straight" begin
        # A strand of one wire has its course at the radius 0, and `stranded` gives that
        # course no helix.
        strand = stranded(copper; shape = Circular(0.0425), n = (1,), lay = LayRatio(12),
            boundary = Circular(0.0425), tag = :core_metal)
        laid = build(CableDesign, "laid_wire", Terminal(:core, strand),
            Solid(:core_insulation, offset(strand, 1.0e-3), polymer))
        wire = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        straight = build(CableDesign, "straight_wire", wire,
            Solid(:core_insulation, offset(wire, 1.0e-3), polymer))
        @test isempty(first(regions(laid)).helices)
        input, expected = CableData(laid), CableData(straight)
        @test only(conductors(input)).material.electric.ρ ==
              only(conductors(expected)).material.electric.ρ
        @test dielectrics(input) == dielectrics(expected)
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
            input = CableData(design)
            @test getproperty.(conductors(input), :r_in) ≈ [0.0, 20.5e-3, 24.5e-3]
            @test getproperty.(conductors(input), :r_ex) ≈ [10.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(dielectrics(input), :material) ==
                  [semicon, polymer, semicon, polymer, polymer]
            @test indexin(conductors(input), annuli(input)) == [1, 5, 7]
            @test getproperty.(dielectrics(input), :r_in) ≈
                  [10.5e-3, 11.5e-3, 19.5e-3, 21.5e-3, 28.5e-3]
            @test getproperty.(dielectrics(input), :r_ex) ≈
                  [11.5e-3, 19.5e-3, 20.5e-3, 24.5e-3, 32.5e-3]
            values = [(row.material.electric.ρ, row.material.electric.μᵣ)
                      for row in conductors(input)]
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
            @test [axial(row).turns for row in conductors(input)] ≈
                  [sum(w .* N), 0, 1 / (20 * 26.5e-3)]
            @test [axial(row).flux for row in conductors(input)] ≈
                  [sum(w .* N .* r .^ 2), 0, 26.5e-3 / 20]
            @test [axial(row).linkage for row in conductors(input)] ≈ [
                sum(w[i] * w[j] * N[i] * N[j] * min(r[i], r[j])^2
                for i in 1:3, j in 1:3), 0, 1 / 20^2]
            @test [row.material.electric.α for row in conductors(input)] ≈
                  [0.00393, 0.00393, 0.0045]
            @test isempty(input.members) && centroid(input) == 0.0
        end
        # 37 round wires in parallel, the 36 laid ones longer by their overlength.
        wire = copper.electric.ρ / (π * 1.5e-3^2)
        resistance = wire / (1 + 36 / sqrt(1 + (π / 12)^2))
        @test resistance * π * 10.5e-3^2 ≈ 2.3580693965940444e-8
    end

    # The wires of 1.4 mm end 0.1 mm inside the fill of 10.5 mm. The conductor is the circle
    # of the fill, with the resistance of the wires. The fill is no layer.
    @testset "wires smaller than their boundary leave the conductor its outline" begin
        courses = [helical.(
                       repeat(
                           Solid(Symbol(:core_strands_, k), Circular(1.4e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)),
                       LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        core = Terminal(:core,
            Stranded(:core_fill, Circular(10.5e-3), air,
                [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
        semicon_inner = Solid(:core_semicon_inner, offset(core, 1.0e-3), semicon)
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
        input = CableData(build(CableDesign, "coaxial_circular_strands", core,
            semicon_inner, main, semicon_outer, sheath, bedding, armour,
            Solid(:armour_jacket, offset(armour, 4.0e-3), polymer)))
        @test [conductors(input)[1].r_in, conductors(input)[1].r_ex] ≈ [0.0, 10.5e-3]
        @test [annuli(input)[2].r_in, annuli(input)[2].r_ex] ≈ [10.5e-3, 11.5e-3]
        @test annuli(input)[2].material == semicon
        wire = copper.electric.ρ / π
        @test conductors(input)[1].material.electric.ρ / (π * 10.5e-3^2) ≈
              1 / (1.5e-3^2 / wire + 36 * 1.4e-3^2 / (wire * sqrt(1 + (π / 12)^2))) rtol = 1e-12
    end

    @testset "the fills of two wire courses lie inside the conductor" begin
        local polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
        local air = Material(:insulator; electric = (; rho = 1.0e14))
        for eps_r in (1.0, 4.0)
            compound = Material(:insulator; electric = (; rho = 1.0e14, eps_r))
            centre = Solid(:centre, Circular(2.0e-3), copper)
            inner = wires(centre, copper; shape = Circular(1.0e-3), n = 6,
                lay = LayRatio(12), fill = air, tag = :inner)
            outer = wires(inner, copper; shape = Circular(1.0e-3), n = 12,
                lay = LayRatio(12), fill = compound, tag = :outer)
            core = Terminal(:core, Group(centre, inner, outer))
            main = Solid(:ins, offset(core, 2.0e-3), polymer)
            metal = Terminal(:screen, Solid(:screen, offset(main, 0.5e-3), copper))
            input = CableData(build(CableDesign, "two_courses", core, main, metal,
                Solid(:jacket, offset(metal, 2.0e-3), polymer)))
            @test [getproperty.(conductors(input), :r_in) getproperty.(conductors(input), :r_ex)] ≈
                  [0.0 0.006; 0.008 0.0085] rtol = 1e-12
            @test indexin(conductors(input), annuli(input)) == [1, 3]
            @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
                  [0.006 0.008; 0.0085 0.0105] rtol = 1e-12
            @test [row.material.electric.εᵣ for row in dielectrics(input)] == [2.5, 2.5]
        end
    end

    @testset "a fill under metal of its terminal stays inside the tube" begin
        local polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
        compound = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 4.0))
        strand = Stranded(:fill, Circular(3.0e-3), compound,
            [Solid(:centre, Circular(1.0e-3), copper);
             helical.(
                 repeat(Solid(:w, Circular(1.0e-3), copper),
                     CircularPattern(6; r = 2.0e-3)),
                 LayRatio(12), 2.0e-3)])
        core = Terminal(:core,
            Group(strand, Solid(:tube, offset(strand, 1.0e-3), copper)))
        main = Solid(:ins, offset(core, 2.0e-3), polymer)
        metal = Terminal(:screen, Solid(:screen, offset(main, 0.5e-3), copper))
        input = CableData(build(CableDesign, "covered", core, main, metal,
            Solid(:jacket, offset(metal, 2.0e-3), polymer)))
        @test [getproperty.(conductors(input), :r_in) getproperty.(conductors(input), :r_ex)] ≈
              [0.0 0.004; 0.006 0.006500000000000001] rtol = 1e-12
        @test indexin(conductors(input), annuli(input)) == [1, 3]
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [0.004 0.006; 0.006500000000000001 0.0085] rtol = 1e-12
        @test [row.material.electric.εᵣ for row in dielectrics(input)] == [2.5, 2.5]
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, which takes Ametani's cylinder of its area and its perimeter, with
    # the resistance of the wire. The fill is no layer.
    @testset "a wire in a rectangular fill is the rectangle of the fill" begin
        local polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
        core = Terminal(:core,
            Stranded(:fill, Rectangular(20.0e-3, 20.0e-3), polymer,
                [Solid(:wire, Circular(5.0e-3), copper)]))
        input = CableData(build(CableDesign, "square", core,
            Solid(:ins, offset(core, 2.0e-3), polymer)))
        r_e = 80.0e-3 / 2π
        r_i = sqrt(r_e^2 - 400.0e-6 / π)
        @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈ [r_i, r_e] rtol = 1e-12
        @test only(conductors(input)).material.electric.ρ / 400.0e-6 ≈
              copper.electric.ρ / (π * 5.0e-3^2) rtol = 1e-12
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [r_e r_e+2.0e-3] rtol = 1e-12
        @test [row.material.electric.εᵣ for row in dielectrics(input)] == [2.5]
    end

    @testset "opposite lays cancel turns" begin
        aligned,
        opposed = map((1, -1)) do dir
            courses = [helical.(
                           repeat(
                               Solid(Symbol(:core_strands_, k), Circular(1.5e-3), copper),
                               CircularPattern(n; r = 3.0e-3k)),
                           LayRatio(12), 3.0e-3k; dir = k == 2 ? dir : 1)
                       for (k, n) in enumerate((6, 12))]
            conductor = Terminal(:core,
                Stranded(:core_fill, Circular(7.5e-3), air,
                    [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
            core = CableData(build(CableDesign, "core", conductor,
                Solid(:core_insulation, offset(conductor, 8.0e-3), polymer)))
            return axial(only(conductors(core)))
        end
        @test abs(opposed.turns) < aligned.turns
        @test opposed.linkage < aligned.linkage
    end

    # A rectangular fill contains a straight wire and a course of wires in a lay about it.
    # A wire of the course has the overlength of the lay and makes one turn per lay length.
    @testset "laid wires inside a rectangle keep their turns" begin
        a = 1.0e-3
        core = Terminal(:core,
            stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(14),
                boundary = Rectangular(7.0e-3, 6.2e-3), fill = air))
        design = build(CableDesign, "bar", core,
            Solid(:insulation, offset(core, 1.0e-3), polymer))
        ℓ = hypot(1, π / 14)
        N = 6 / ℓ / (1 + 6 / ℓ) / (2 * 2a * 14)
        @test axial(only(conductors(CableData(design)))).turns ≈ N rtol = 1e-12
    end

    @testset "designs without coaxial tubes" begin
        strands = helical.(
            repeat(Solid(:core_wires, Circular(0.5e-3), copper),
                CircularPattern(6; r = 1.0e-3)),
            LayRatio(12), 1.0e-3)
        conductor = Terminal(:core,
            Stranded(:core_fill, Circular(1.5e-3), air,
                [Solid(:core_centre, Circular(0.5e-3), copper); strands]))
        main = Solid(:core_insulation, offset(conductor, 1.0e-3), polymer)
        core = Group(conductor, main,
            Terminal(:screen, Solid(:core_screen, offset(main, 0.5e-3), copper)))
        members = repeat(core, CircularPattern(3; r = 3.5e-3))
        three = CableData(build(CableDesign, "three_cores",
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer, members)))
        @test length.(three.members) == [2, 2, 2] && centroid(three) == 0.0
        @test getproperty.(annuli(three), :material) == [polymer]
        @test_throws ArgumentError CableData(build(CableDesign, "bonded",
            Terminal(:phase, Enclosure(:pipe_fill, Circular(6.5e-3), polymer, members))))
        warm = Material(:conductor;
            electric = (; rho = 1.7241e-8, T0 = 25, alpha = 0.00393))
        wire = Solid(:core_wire, Circular(1.0e-3), copper)
        @test_throws ArgumentError CableData(build(CableDesign, "two_temperatures",
            Terminal(:core,
                Group(wire, Solid(:core_tube, offset(wire, 1.0e-3), warm)))))
    end

    # A sector conductor takes Ametani's tube of its area and perimeter. The layer around it
    # has the thickness of its offset.
    @testset "a sector core is the tube of its area and perimeter" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        core = Terminal(:core, Solid(:core, sector, copper))
        input = CableData(build(CableDesign, "sector_core", core,
            Solid(:insulation, offset(core, 1.0e-3), polymer)))
        r_i, r_e = only(conductors(input)).r_in, only(conductors(input)).r_ex
        @test [r_i, r_e] ≈ [2.3105861599593243e-3, 5.652135443739411e-3] rtol = 1e-12
        @test π * (r_e^2 - r_i^2) ≈ 83.59095280005376e-6 rtol = 1e-12
        @test 2π * r_e ≈ 35.51341437429244e-3 rtol = 1e-12
        @test only(conductors(input)).material.electric.ρ ≈ copper.electric.ρ rtol = 1e-12
        @test [only(dielectrics(input)).r_in, only(dielectrics(input)).r_ex] ≈
              [r_e, r_e + 1.0e-3] rtol = 1e-12
    end

    # A screen that an offset declares around a sector core is the tube of its thickness. The
    # tube has the resistance and the geometric mean radius of the cross-section of the
    # screen. `gmd` holds the logarithm of a geometric mean radius to 1e-6, and the tube's
    # permeability is four times that logarithm's difference, so it holds to 4e-6. The
    # values are those of the commit 3e15c5a1b.
    @testset "a screen around a sector core is the tube of its thickness" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        core = Terminal(:core, Solid(:core, sector, aluminum))
        main = Solid(:insulation, offset(core, 1.1e-3), polymer)
        metal = Terminal(:screen, Solid(:screen, offset(main, 0.2e-3), copper))
        input = CableData(build(CableDesign, "screened_sector", core, main, metal,
            Solid(:jacket, offset(metal, 2.0e-3), polymer)))
        @test getproperty.(conductors(input), :r_in) ≈
              [2.584596240685967e-3, 6.948789605543471e-3] rtol = 1e-12
        @test getproperty.(conductors(input), :r_ex) ≈
              [5.84878960554347e-3, 7.1487896055434695e-3] rtol = 1e-12
        @test [row.material.electric.ρ for row in conductors(input)] ≈
              [2.8264e-8, 1.7241e-8] rtol = 1e-12
        @test [row.material.electric.μᵣ for row in conductors(input)] ≈
              [1.749196663688495, 5.401337489441598] atol = 4e-6
    end

    # A sector core lies in a fill whose container is the outline of the sector at 2 mm. The
    # conductor is that container, with the resistance of the sector. Ametani's cylinder has
    # the perimeter of the container, and the fill is no layer.
    @testset "a sector core in a fill is the container of the fill" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        container = offset(sector, 2.0e-3).outer
        core = Terminal(:core,
            Stranded(:fill, container, polymer, [Solid(:core, sector, copper)]))
        input = CableData(build(CableDesign, "inside", core,
            Solid(:insulation, offset(core, 1.0e-3), polymer)))
        r_e = perimeter(container) / 2π
        @test only(conductors(input)).r_ex ≈ r_e rtol = 1e-12
        @test only(conductors(input)).material.electric.ρ / area(container) ≈
              copper.electric.ρ / area(sector) rtol = 1e-12
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [r_e r_e+1.0e-3] rtol = 1e-12
    end

    # The sector core of a 1 kV cable of three cores has 17 round wires on four arcs about
    # the center of the sector. The conductor is the sector, with the tube of the solid
    # sector and the resistance of the wires. Wires 0.1 mm smaller at the same places leave
    # the tube where it is. The fill is no layer.
    @testset "the conductor of a stranded sector is the sector" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        wedge = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        function strands(a)
            wire = Solid(:wires, Circular(a), aluminum)
            arcs = [repeat(wire, CircularPattern(n; r, start_angle = -φ, span = 2φ))
                    for (n, r, φ) in (
                (3, 4.99e-3, 0.594), (5, 7.09e-3, 0.731), (8, 9.19e-3, 0.8029))]
            return Stranded(:core_fill, wedge, air,
                [repeat(wire, CircularPattern(1; r = 2.89e-3)); arcs...])
        end
        r_i, r_e = 2.584596240685967e-3, 5.84878960554347e-3
        for a in (1.05e-3, 0.95e-3)
            core = Terminal(:core, strands(a))
            input = CableData(build(CableDesign, "sector", core,
                Solid(:insulation, offset(core, 1.1e-3), pvc)))
            @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈ [r_i, r_e] rtol = 1e-9
            @test only(conductors(input)).material.electric.ρ /
                  (π * (only(conductors(input)).r_ex^2 - only(conductors(input)).r_in^2)) ≈
                  aluminum.electric.ρ / (17π * a^2) rtol = 1e-12
            @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
                  [r_e r_e+1.1e-3] rtol = 1e-9
            @test getproperty.(dielectrics(input), :material) == [pvc]
        end
        # A cable has such a core for each phase, under a neutral of 30 wires. Each core
        # has the tube of the core alone and lies about the centroid of its sector. The
        # tubes of the cores overlap, and the cable computes at the default orders. The impedances
        # have circles in the place of the cores, with a warning.
        r_wire, r_center = 0.79e-3, 14.36e-3
        phases = map((:a, :b, :c)) do name
            conductor = Terminal(name, strands(1.05e-3))
            return Group(conductor, Solid(:insulation, offset(conductor, 1.1e-3), pvc))
        end
        bundle = Enclosure(:filler, Circular(r_center - r_wire), pvc, cores(phases; r = 0))
        neutral = Terminal(:neutral,
            Stranded(:neutral_fill, offset(bundle, 2r_wire), pvc,
                repeat(Solid(:neutral_wires, Circular(r_wire), copper),
                    CircularPattern(30, boundary(bundle), Circular(r_wire)))))
        cable = build(CableDesign, "three_sectors", bundle, neutral,
            Solid(:jacket, offset(neutral, 2.1e-3), pvc))
        input = CableData(cable)
        @test [getproperty.(conductors(input)[1:3], :r_in) getproperty.(conductors(input)[1:3], :r_ex)] ≈
              repeat([r_i r_e], 3) rtol = 1e-9
        c = real(LineCableModels.centroid(wedge))
        @test [centroid(member) for member in input.members] ≈
              [c * cis(φ) for φ in (0, 2π / 3, 4π / 3)] rtol = 1e-9
        system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
            connections = [[:a => 1, :b => 2, :c => 3, :neutral => 4]], id = "three_sectors",
            line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [50.0, 1.0e4])
        result = @test_logs compute(problem, CoaxialFormulation())
        @test size(result.Z) == (4, 4, 2)
    end

    # A circle is its own tube, and a solid ellipse takes Ametani's cylinder. The impedance
    # and the admittance of the ellipse approach those of the circle in proportion to ε,
    # the relative difference of its semi-axes. Measured on Julia 1.12.7, x86_64 Linux, as
    # the largest entry from ε = 1e-1 down to 1e-10: at most 0.065 ε for Z and 0.343 ε
    # for Y.
    @testset "a solid ellipse computes as the circle that it approaches" begin
        function result(shape)
            core = Terminal(:core, Solid(:core, shape, copper))
            main = Solid(:insulation, offset(core, 4.0e-3), polymer)
            metal = Terminal(:sheath, Solid(:sheath, offset(main, 1.0e-3), copper))
            design = build(CableDesign, "core", core, main, metal,
                Solid(:jacket, offset(metal, 2.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "core", line_length = 1.0)
            return compute(
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
            courses = [helical.(
                           repeat(Solid(Symbol(:wires_, k), Circular(1.4e-3), copper),
                               CircularPattern(n; r = 3.0e-3k)),
                           LayRatio(12), 3.0e-3k)
                       for (k, n) in enumerate((6, 12, 18))]
            core = Terminal(:core,
                Stranded(:core_fill, container, air,
                    [Solid(:center, Circular(1.4e-3), copper); courses...]))
            main = Solid(:insulation, offset(core, 8.0e-3), polymer)
            metal = Terminal(:sheath, Solid(:sheath, offset(main, 1.0e-3), copper))
            design = build(CableDesign, "core", core, main, metal,
                Solid(:jacket, offset(metal, 3.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "core", line_length = 1.0)
            return compute(
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                    frequencies), CoaxialFormulation(); trace = true).trace.Zin
        end
        for dir in (1, -1)
            core = Terminal(:core,
                Stranded(:core_fill, Circular(3a), air,
                    [Solid(:center, Circular(a), copper);
                     helical.(
                         repeat(Solid(:course, Circular(a), copper),
                             CircularPattern(6; r = 2a)),
                         LayRatio(12), 2a)]))
            main = Solid(:insulation, offset(core, 5.5e-3), polymer)
            tube = Terminal(:tube, Solid(:tube, offset(main, 1.0e-3), copper))
            cushion = Solid(:bedding, offset(tube, 1.0e-3), polymer)
            metal = Terminal(:screen,
                Stranded(:screen_fill, offset(cushion, 2b), air,
                    helical.(
                        repeat(Solid(:wires, Circular(b), copper),
                            CircularPattern(12; r = r_screen)),
                        LayRatio(10), r_screen; dir)))
            design = build(CableDesign, "laid", core, main, tube, cushion, metal,
                Solid(:jacket, offset(metal, 2.0e-3), polymer))
            straight = build(CableDesign, "straight",
                (placed.material isa LineCableModels.DataModel.CONDUCTOR ?
                 Terminal(placed.tag, placed) : placed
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
        polyester = Material(:insulator;
            electric = (; rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3))
        compound = Material(:insulator;
            electric = (; rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4))
        core = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        binder = tape(
            core, polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound)
        input = CableData(build(CableDesign, "open_tape", core, binder,
            Solid(:insulation, offset(binder, 1.0e-3), polymer)))
        @test length(getproperty.(dielectrics(input), :material)) == 2
        layer = first(getproperty.(dielectrics(input), :material))
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        @test layer isa Material{Float64, :insulator}
        @test [dielectrics(input)[1].r_in, dielectrics(input)[1].r_ex] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / layer.electric.ρ ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test layer.electric.εᵣ ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test layer.electric.εᵣ * layer.electric.tanδ ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        for ω in 2π .* (50.0, 1.0e3, 1.0e6)
            @test 1 / layer.electric.ρ +
                  ω * LineCableModels.ε₀ * layer.electric.εᵣ *
                  (layer.electric.tanδ + im) ≈
                  f * (1 / 1.0e15 + ω * LineCableModels.ε₀ * 3.3 * (2.0e-3 + im)) +
                  (1 - f) * (1 / 1.0e13 + ω * LineCableModels.ε₀ * 2.2 * (5.0e-4 + im)) rtol = 1e-12
        end
    end

    # The same tape and fill give one layer in an interval and outside the filler of an
    # interior. The interior is that of a cable without a conductor, alone and under the fill
    # and the wall of a duct.
    @testset "a tiled tape has the same layer in an interval and an interior" begin
        polyester = Material(:insulator;
            electric = (; rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3))
        compound = Material(:insulator;
            electric = (; rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4))
        part = tape(Circular(7.0e-3), polyester; w = 10.0e-3, t = 0.2e-3,
            lay = LayRatio(10), fill = compound)
        interval = CableData(build(CableDesign, "interval_tape",
            Terminal(:core, Solid(:core, Circular(7.0e-3), copper)),
            part, Solid(:insulation, offset(part, 1.0e-3), polymer)))
        d = 2 * 3.0e-3 / sqrt(3)
        wire = Terminal(:core, Solid(:core, Circular(2.0e-3), copper))
        core = Group(wire, Solid(:insulation, offset(wire, 1.0e-3), polymer))
        cable = Group(
            Enclosure(:cable_fill, Circular(7.0e-3), air,
                [resolve(Placement(d * cos(θ), d * sin(θ)), core)
                 for θ in (π / 2, 7π / 6, 11π / 6)]),
            part, Solid(:cable_jacket, offset(part, 1.0e-3), polymer))
        interior = CableData(build(CableDesign, "interior_tape", cable))
        room = Solid(:duct_fill, offset(cable, 3.8e-3), air)
        wall = Terminal(:duct, Solid(:duct, offset(room, 2.0e-3), steel))
        hosted = CableData(build(CableDesign, "hosted_tape", cable, room, wall,
            Solid(:coating, offset(wall, 1.0e-3), polymer)))
        @test length.((annuli(interval), annuli(interior), annuli(hosted))) == (3, 3, 6)
        layer = annuli(interval)[2]
        expected = layer.material
        f = 10.0e-3 * 0.2e-3 / (π * (7.2e-3^2 - 7.0e-3^2))
        @test [layer.r_in, layer.r_ex] ≈ [7.0e-3, 7.2e-3] rtol = 1e-12
        @test expected.electric.εᵣ ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test 1 / expected.electric.ρ ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        for input in (interior, hosted)
            (; r_in, r_ex, material) = annuli(input)[2]
            @test r_in == layer.r_in && r_ex == layer.r_ex
            @test material.electric.εᵣ == expected.electric.εᵣ &&
                  material.electric.ρ == expected.electric.ρ
        end
    end

    @testset "two dielectrics combine into the class of their merged material" begin
        electric = (; rho = 1.0e13, eps_r = 2.4, tan_delta = 1.0e-4)
        @test Material(polymer, air; electric) === Material(:insulator; electric)
        @test Material(polymer, semicon; electric) === Material(:semicon; electric)
        @test Material(semicon, semicon; electric) === Material(:semicon; electric)
        @test_throws MethodError Material(copper, polymer; electric)
    end

    # Construction 10. The cores lie at their centroids. The root has no conductor, so its fill
    # and its common jacket form its interior.
    @testset "the cores of a three-core sector cable sit at their centroids" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = real(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        angles = (0, 2π / 3, 4π / 3)
        members = map(angles, (:phase_a, :phase_b, :phase_c)) do φ, name
            conductor = Terminal(name, Solid(:core, core, copper))
            return resolve(Placement(c * cos(φ), c * sin(φ), φ),
                Group(conductor, Solid(:insulation, offset(conductor, 1.0e-3), polymer)))
        end
        bundle = Enclosure(:fill, Circular(11.0e-3), air, collect(members))
        input = CableData(build(CableDesign, "three_sector_cores",
            Group(bundle, Solid(:jacket, offset(bundle, 3.0e-3), polymer))))
        @test all(isapprox([row.r_in, row.r_ex],
                      [2.3105861599593243e-3, 5.652135443739411e-3]; rtol = 1e-12)
        for row in conductors(input))
        @test [centroid(node) for node in nodes(input)] ≈
              [[c * cis(φ) for φ in angles]; 0] rtol = 1e-12
        @test [getproperty.(annuli(member), :material)[2:end] for member in input.members] ==
              [[polymer], [polymer], [polymer]]
        @test getproperty.(annuli(input), :material) == [air, polymer]
        @test getproperty.(dielectrics(input), :material) ==
              [polymer, polymer, polymer, air, polymer]
        @test all(isapprox(dielectrics(input)[l].r_ex, dielectrics(input)[l].r_in + 1.0e-3;
                      rtol = 1e-12) for l in 1:3)
    end

    # Construction 15: three coaxials in a trefoil, each on the wall of a steel pipe. The
    # members' conductors precede the pipe's, and the fill is the interior of the root.
    @testset "the data of three coaxials in a pipe have their rows" begin
        d = 2 * 22.0e-3 / sqrt(3)
        θs = (π / 2, 7π / 6, 11π / 6)
        wire = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        main = Solid(:insulation, offset(wire, 8.0e-3), polymer)
        metal = Terminal(:screen, Solid(:screen, offset(main, 1.0e-3), copper))
        coax = Group(wire, main, metal, Solid(:jacket, offset(metal, 3.0e-3), polymer))
        bundle = Enclosure(:fill, Circular(22.0e-3 * (1 + 2 / sqrt(3))), air,
            [resolve(Placement(d * cos(θ), d * sin(θ)), coax) for θ in θs])
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 8.0e-3), steel))
        design = build(CableDesign, "pipe",
            Group(bundle, pipe, Solid(:coating, offset(pipe, 3.0e-3), polymer)))
        input = CableData(design)
        R = 0.04740341184434353
        @test [[row.r_in, row.r_ex] for row in conductors(input)] ≈
              [[0, 0.010], [0.018, 0.019], [0, 0.010], [0.018, 0.019], [0, 0.010],
            [0.018, 0.019], [R, R + 0.008]] rtol = 1e-12
        @test [[row.r_in, row.r_ex] for row in dielectrics(input)] ≈
              [[0.010, 0.018], [0.019, 0.022], [0.010, 0.018], [0.019, 0.022],
            [0.010, 0.018], [0.019, 0.022], [0, R], [R + 0.008, R + 0.011]] rtol = 1e-12
        @test getproperty.(dielectrics(input), :material) ==
              [polymer, polymer, polymer, polymer, polymer, polymer, air, polymer]
        @test [findall(in(conductors(input)), annuli(node)) for node in nodes(input)] ==
              [[1, 3], [1, 3], [1, 3], [2]]
        @test [centroid(node) for node in nodes(input)] ≈
              [[d * cis(θ) for θ in θs]; 0] rtol = 1e-12
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1, :screen => 0, :pipe => 0]], id = "pipe", line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [50.0])
        # The jackets touch each other and the pipe, in air. Measured against order 80, as the
        # largest entry, Zin differs by 4.2e-13 at order 20 and Pin by 5.6e-8 at order 40. The
        # asymmetry of Pin is 4.9e-16, and Zin has none.
        results = Dict(order => compute(problem,
                           CoaxialFormulation(
                               internal_impedance = :schelkunoff1934 => (; order),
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
        a = 2 * 28.0e-3 / sqrt(3)
        angles = (0.0, 2π / 3, 4π / 3)
        names = (:a, :b, :c)
        off = Circular(19.5e-3, Placement(a, 0.0))
        turned = [resolve(Placement(0.0, 0.0, θ),
                      Group(Terminal(name, Solid(name, off, copper)),
                          Solid(Symbol(name, :_insulation), offset(off, 8.5e-3), polymer)))
                  for (name, θ) in zip(names, angles)]
        placed = [resolve(Placement(a * cos(θ), a * sin(θ), θ),
                      Group(Terminal(name, Solid(name, Circular(19.5e-3), copper)),
                          Solid(Symbol(name, :_insulation),
                              offset(Circular(19.5e-3), 8.5e-3), polymer)))
                  for (name, θ) in zip(names, angles)]
        pipe,
        own = map((turned, placed)) do members
            bundle = Enclosure(:filler, Circular(62.0e-3), polymer, members)
            wall = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
            return CableData(build(CableDesign, "pipe_type", bundle, wall,
                Solid(:jacket, offset(wall, 5.0e-3), polymer)))
        end
        centers = [[a * cis(θ) for θ in angles]; 0]
        @test [centroid(node) for node in nodes(pipe)] ≈ centers rtol = 1e-12
        @test [getproperty.(conductors(pipe), :r_in) getproperty.(conductors(pipe), :r_ex)] ≈
              [0 19.5e-3; 0 19.5e-3; 0 19.5e-3; 62.0e-3 65.0e-3] rtol = 1e-12
        @test [getproperty.(dielectrics(pipe), :r_in) getproperty.(dielectrics(pipe), :r_ex)] ≈
              [19.5e-3 28.0e-3; 19.5e-3 28.0e-3; 19.5e-3 28.0e-3; 0 62.0e-3;
               65.0e-3 70.0e-3] rtol = 1e-12
        @test [findall(in(conductors(pipe)), annuli(node)) for node in nodes(pipe)] ==
              [[1], [1], [1], [2]]
        @test tubes(own) == tubes(pipe)
        @test centroid.(nodes(own)) == centroid.(nodes(pipe))
    end

    # Construction 17: three wires around a central rod in a fill, under a binder tape. The
    # rod and the fill form the filler, one layer from the center to the tape. Its material
    # weighs the two by their areas, π mm² and 13.3125π mm², equal to the bit on Julia 1.12.7.
    # The tape is the annulus outside the filler.
    @testset "an interior is its filler and the annuli outside it" begin
        conductor = Terminal(:core, Solid(:core, Circular(0.5e-3), copper))
        wire = Group(conductor, Solid(:insulation, offset(conductor, 0.25e-3), polymer))
        rod = Solid(:rod, Circular(1.0e-3), polymer)
        bundle = Enclosure(:fill, offset(rod, 3.0e-3), air,
            [resolve(Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)), wire)
             for θ in (0.0, 2π / 3, 4π / 3)])
        input = CableData(build(CableDesign, "rod", rod, bundle,
            Solid(:binder, offset(bundle, 0.2e-3), polymer)))
        filler, binder = getproperty.(annuli(input), :material)
        @test [getproperty.(annuli(input), :r_in) getproperty.(annuli(input), :r_ex)] ≈
              [0 4.0e-3; 4.0e-3 4.2e-3] rtol = 1e-12
        @test filler.electric.εᵣ ≈
              (polymer.electric.εᵣ + 13.3125 * air.electric.εᵣ) / 14.3125 rtol = 1e-14
        @test filler.electric.ρ ≈ 14.3125 * polymer.electric.ρ rtol = 1e-14
        @test binder == polymer
    end

    # Construction 18: a three-core cable without a metallic layer inside a steel duct, off the
    # duct's axis and then on it. The cable is one member of the duct, and its cores are its own
    # members. Its fill and its jacket are its own tubes, and the duct's filler is the air alone.
    # Up to be00c7e57 the cores were members of the duct, and the jacket was mixed into the air
    # of the duct. The capacitance of the same cable then depended on how it was declared.
    #
    # The same cable on the duct's axis, declared as the layers of one group, has its fill as
    # the filler. Its jacket and the duct's fill are then annuli outside the filler.
    @testset "a cable with no conductor of its own is a member of its container" begin
        d = 2 * 3.0e-3 / sqrt(3)
        angles = (π / 2, 7π / 6, 11π / 6)
        wire = Terminal(:core, Solid(:core, Circular(2.0e-3), copper))
        core = Group(wire, Solid(:insulation, offset(wire, 1.0e-3), polymer))
        bundle = Enclosure(:cable_fill, Circular(7.0e-3), air,
            [resolve(Placement(d * cos(θ), d * sin(θ)), core) for θ in angles])
        cable = Group(bundle, Solid(:cable_jacket, offset(bundle, 1.0e-3), polymer))
        for x in (2.0e-3, 0.0)
            room = Enclosure(:duct_fill, Circular(12.0e-3), air,
                [resolve(Placement(x, 0.0), cable)])
            wall = Terminal(:duct, Solid(:duct, offset(room, 2.0e-3), steel))
            input = CableData(build(CableDesign, "duct", room, wall,
                Solid(:coating, offset(wall, 1.0e-3), polymer)))
            inside = only(input.members)
            @test centroid(inside) ≈ x atol = 1e-15
            @test length.(inside.members) == [1, 1, 1]
            @test [centroid(member) for member in inside.members] ≈
                  [x + d * cis(θ) for θ in angles] rtol = 1e-12
            @test [getproperty.(annuli(inside), :r_in) getproperty.(annuli(inside), :r_ex)] ≈
                  [0 7.0e-3; 7.0e-3 8.0e-3] rtol = 1e-12
            @test getproperty.(annuli(inside), :material) == [air, polymer]
            filler = first(annuli(input))
            @test [filler.r_in, filler.r_ex] ≈ [0, 12.0e-3] rtol = 1e-12
            @test filler.material == air
        end
        room = Solid(:duct_fill, offset(cable, 4.0e-3), air)
        wall = Terminal(:duct, Solid(:duct, offset(room, 2.0e-3), steel))
        centered = CableData(build(CableDesign, "duct", cable, room, wall,
            Solid(:coating, offset(wall, 1.0e-3), polymer)))
        inside = annuli(centered)[1:3]
        @test [getproperty.(inside, :r_in) getproperty.(inside, :r_ex)] ≈
              [0 7.0e-3; 7.0e-3 8.0e-3; 8.0e-3 12.0e-3] rtol = 1e-12
        @test [row.material.electric.εᵣ for row in inside] ≈
              [air.electric.εᵣ, polymer.electric.εᵣ, air.electric.εᵣ] rtol = 1e-14
    end

    # A sub-cable before a core gives the pipe's members in conductor order. The fill and the
    # jacket of the sub-cable are of the pipe's own air, so no surface bounds it.
    @testset "a sub-cable before a core gives its container members in conductor order" begin
        pair = [Group(Terminal(name, Solid(name, Circular(1.5e-3), copper)),
                    Solid(Symbol(name, :_insulation),
                        offset(Circular(1.5e-3), 0.5e-3), polymer))
                for name in (:w1, :w2)]
        twin = Enclosure(:t_fill, Circular(6.0e-3), air,
            [resolve(Placement(3.0e-3, 0.0), pair[1]),
                resolve(Placement(-3.0e-3, 0.0), pair[2])])
        cable = Group(twin, Solid(:t_jacket, offset(twin, 1.0e-3), air))
        metal = Terminal(:core, Solid(:core, Circular(6.0e-3), copper))
        core = Group(metal, Solid(:core_insulation, offset(metal, 2.0e-3), polymer))
        bundle = Enclosure(:fill, Circular(30.0e-3), air,
            [resolve(Placement(-12.0e-3, 0.0), cable),
                resolve(Placement(14.0e-3, 0.0), core)])
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
        input = CableData(build(CableDesign, "pipe", bundle, pipe,
            Solid(:coating, offset(pipe, 2.0e-3), polymer)))
        @test length.(input.members) == [1, 1, 1]
        @test [real(centroid(member)) for member in input.members] ≈
              [-9.0e-3, -15.0e-3, 14.0e-3]
    end

    # Construction 19: a terminal of two courses of 6 and 12 wires at the lay ratio 12. The
    # courses lie around a polymer rod in one fill. The rod and the fill lie inside the
    # container of the strands, and the tube of the terminal starts at the axis. The tube has
    # the resistance of the 18 wires, each longer by its overlength. It is an equivalent
    # tube, as Ametani's is.
    @testset "a fill around a rod and the wires of a terminal gives a tube from the axis" begin
        courses = [helical.(
                       repeat(Solid(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)),
                       LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        core = Terminal(:core,
            Stranded(:core_fill, Circular(7.5e-3), air,
                [Solid(:rod, Circular(1.5e-3), polymer); courses...]))
        input = CableData(build(CableDesign, "rod", core,
            Solid(:insulation, offset(core, 3.0e-3), polymer)))
        @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.electric.ρ * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test only(conductors(input)).material.electric.ρ / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    # Construction 21: one insulated core in a steel pipe, on its axis and 6 mm off it. The
    # pipe's fill is the filler of the root, from its axis to the pipe.
    @testset "a single core in a pipe has the pipe's fill as its filler" begin
        wire = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        core = Group(wire, Solid(:insulation, offset(wire, 2.0e-3), polymer))
        for x in (0.0, 6.0e-3)
            room = Enclosure(:fill, Circular(30.0e-3), air, [resolve(Placement(x, 0.0), core)])
            pipe = Terminal(:pipe, Solid(:pipe, offset(room, 3.0e-3), steel))
            input = CableData(build(CableDesign, "pipe", room, pipe,
                Solid(:coating, offset(pipe, 2.0e-3), polymer)))
            @test [getproperty.(conductors(input), :r_in) getproperty.(conductors(input), :r_ex)] ≈
                  [0.0 10.0e-3; 30.0e-3 33.0e-3] rtol = 1e-12
            filler = first(annuli(input))
            @test [filler.r_in, filler.r_ex] ≈ [0, 30.0e-3] rtol = 1e-12
            @test filler.material == air
            @test centroid(only(input.members)) ≈ x rtol = 1e-12
        end
    end

    # Construction 20: one coaxial in a steel pipe, on its axis and 5 mm off it. The filler is
    # the pipe's fill, from the axis to the pipe.
    @testset "the filler of a pipe reaches from its axis to the pipe" begin
        wire = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        main = Solid(:insulation, offset(wire, 8.0e-3), polymer)
        metal = Terminal(:screen, Solid(:screen, offset(main, 1.0e-3), copper))
        coax = Group(wire, main, metal, Solid(:jacket, offset(metal, 3.0e-3), polymer))
        for x in (0.0, 5.0e-3)
            room = Enclosure(:fill, Circular(30.0e-3), air, [resolve(Placement(x, 0.0), coax)])
            pipe = Terminal(:pipe, Solid(:pipe, offset(room, 8.0e-3), steel))
            input = CableData(build(CableDesign, "pipe",
                Group(room, pipe, Solid(:coating, offset(pipe, 3.0e-3), polymer))))
            filler = first(annuli(input))
            @test [filler.r_in, filler.r_ex] ≈ [0, 30.0e-3] rtol = 1e-12
        end
    end

    # The cores of these cables lie in one filler and one jacket, with no metallic layer
    # around them. The flexible cable has three phase cores that touch each other and three
    # earth cores in the gaps between them. The second cable has six cores around a pilot
    # wire. The control cable has 8 and 16 cores in two layers.
    #
    # The insulation, the filler and the jacket are one lossless polymer of the permeability of
    # vacuum. At order 0 the impedances and the potential coefficients have the logarithms of the
    # same distances, out to the outer radius of the cable. The earth begins at that radius. `Z` differs
    # from that of the cores laid alone in the earth by up to 1.8e-5 at 10 kHz. Up to be00c7e57 the
    # polymer of the filler and of the jacket was missing from `Y`.
    @testset "the cores of one jacket have the medium of the jacket and its surface in the earth" begin
        pvc = Material(:insulator; electric = (; rho = 1.0e13, eps_r = 4.0))
        # Each kind of core is its wire and the insulation around it. A member is the wire
        # under the name of its terminal, with that insulation, at its place.
        phase, earth,
        signal = map(((1.5e-3, 0.8e-3), (0.4e-3, 0.3e-3), (0.7e-3, 0.5e-3))) do (a, t)
            wire = core(copper; r = a)
            return (wire, insulation(wire, pvc; t))
        end
        r, g = 2.3e-3 / sinpi(1 / 3), 3.6e-3
        flexible = [Placement(
                        d *
                        cospi(θ), d *
                                  sinpi(θ)) => Group(Terminal(name, first(part)), last(part))
                    for (name, part, d, θ) in (
            (:a, phase, r, 0), (:b, phase, r, 2 / 3), (:c, phase, r, 4 / 3),
            (:e1, earth, g, 1 / 3), (:e2, earth, g, 1), (:e3, earth, g, 5 / 3))]
        # The cores of a ring lie at the places of `cores`, each turned by its angle.
        rings = [[Placement(d * cos(2π * k / n),
                      d * sin(2π * k / n),
                      2π * k / n) => Group(Terminal(Symbol(prefix, k + 1), first(signal)), last(signal))
                  for k in 0:(n - 1)]
                 for (prefix, n, d) in
                     ((:c, 6, 2.4e-3), (:inner, 8, 1.2e-3 / sinpi(1 / 8)),
            (:outer, 16, 1.2e-3 / sinpi(1 / 16)))]
        pilot = [Placement(0.0, 0.0) => Group(Terminal(:pilot, first(signal)), last(signal));
                 rings[1]]
        control = [rings[2]; rings[3]]
        for (members, container) in ((flexible, 5.5e-3), (pilot, 4.0e-3), (control, 8.0e-3))
            names = [first(member.parts).name for (place, member) in members]
            bundle = Enclosure(:filler, Circular(container), pvc,
                [resolve(place, member) for (place, member) in members])
            cable = build(CableDesign, "cores", bundle, jacket(bundle, pvc; t = 1.5e-3))
            @test [t.name for t in terminals(cable)] == names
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
                    LineParametersProblem(
                        system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                        frequencies = [50.0, 1.0e4]),
                    CoaxialFormulation(
                        internal_impedance = :schelkunoff1934 => (order = 0,),
                        shunt = :series => (order = 0,)); trace = true)
            end
            @test size(first(results).Z) == (length(names), length(names), 2)
            @test first(results).Z ≈ last(results).Z rtol = 1e-4
            places = first.(members)
            wires = [far(first(member.parts).part.shape) for (place, member) in members]
            r = [i == j ? wires[i] :
                 hypot(places[i].x - places[j].x, places[i].y - places[j].y)
                 for i in eachindex(members), j in eachindex(members)]
            (; Y, trace) = first(results)
            # The term of a core laid alone ends at the radius of its insulation.
            layers = [log(far(last(member.parts).shape) / a)
                      for ((place, member), a) in zip(members, wires)]
            for (k, f) in enumerate((50.0, 1.0e4))
                L = log.((container + 1.5e-3) ./ r)
                P = L ./ (2π * LineCableModels.ε₀ * 4.0)
                @test 2im * π * f * inv(Y[:, :, k]) ≈ P .+ only(trace.Pg[:, :, k]) rtol = 1e-9
                Z = im * f * LineCableModels.μ₀ .* (L .- Diagonal(layers))
                @test trace.Zin[:, :, k] ≈
                      Diagonal(last(results).trace.Zin[:, :, k]) .+ Z rtol = 1e-12
                @test allequal(trace.Zg[:, :, k])
            end
        end
    end

    # A rectangular duct of 60 mm by 30 mm contains three insulated cores side by side. Where
    # the wall is of polymer, or there is none, the cores have no conductor around them. Their
    # potential coefficients at order 0 are those of the insulation, of the air out to the radius of
    # Ametani's cylinder and of the wall, and that of the duct in the earth. Their `Z` differs from
    # that of cores laid alone in the earth at their places by 2.2e-6 at 10 kHz, because the earth
    # begins outside the duct.
    #
    # A wall of aluminum makes the duct a pipe. Its filler ends at the outer radius of
    # Ametani's cylinder of the rectangle, which is 180 mm / 2π. The tube of the wall begins
    # there and has the thickness of the wall. That tube is Ametani's cylinder of the wall,
    # with its area and its outer perimeter. The pipe computes as the round pipe of that
    # tube, with the resistance and the geometric mean radius of the wall. Each pair of
    # results is equal to the bit on Julia 1.12.7.
    @testset "a rectangular duct is the pipe of its perimeter" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        wire = core(copper; r = 5.0e-3)
        layer = insulation(wire, polymer; t = 3.0e-3)
        members = [Placement(x, 0.0) => Group(Terminal(name, wire), layer)
                   for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
        components = [resolve(place, member) for (place, member) in members]
        w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
        box = duct(air; shape = Rectangular(w, h), components)
        ducts = [build(CableDesign, "duct", box, layers...)
                 for layers in ((jacket(box, polymer; t, tag = :wall),), ())]
        metal = Terminal(:trunk, sheath(box, aluminum; t, tag = :trunk))
        trunk = build(CableDesign, "trunk", box, metal, jacket(metal, polymer; t = 2.0e-3))
        input = CableData(trunk)
        c = (w + h) / π
        @test [first(annuli(input)).r_in, first(annuli(input)).r_ex] ≈ [0, c] rtol = 1e-12
        @test [conductors(input)[4].r_in, conductors(input)[4].r_ex] ≈ [c, c + t] rtol = 1e-12
        @test [dielectrics(input)[end].r_in, dielectrics(input)[end].r_ex] ≈
              [c + t, c + t + 2.0e-3] rtol = 1e-12
        wall = only(placed for placed in regions(trunk) if placed.tag == :trunk)
        @test π * (conductors(input)[4].r_ex^2 - conductors(input)[4].r_in^2) ≈
              area(wall.shape) rtol = 1e-12
        @test 2π * conductors(input)[4].r_ex ≈ perimeter(boundary(wall.shape)) rtol = 1e-12
        pipe = Terminal(:trunk,
            Solid(:trunk, Tubular(c, c + t),
                LineCableModels.DataModel.equivalent_material(
                    Tubular(c, c + t), aluminum.electric.ρ / area(wall.shape),
                    LineCableModels.DataModel.gmr(wall.shape, aluminum.electric.μᵣ),
                    aluminum.electric.T₀, aluminum.electric.α)))
        tube = build(CableDesign, "tube", duct(air; shape = Circular(c), components), pipe,
            jacket(pipe, polymer; t = 2.0e-3))
        at = Placement(0.0, -1.0)
        apart = build(CableSystem,
            [build(CableDesign, String(first(member.parts).name), member)
             for (place, member) in members],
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
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 0,),
                    shunt = :series => (order = 0,)); trace = true)
        end
        for (result, wall) in ((walled, t), (bare, 0.0))
            @test result.Z ≈ cables.Z rtol = 1e-5
            r = [i == j ? 8.0e-3 : 18.0e-3 * abs(i - j) for i in 1:3, j in 1:3]
            p(material) = 1 / (2π * LineCableModels.ε₀ * material.electric.εᵣ)
            P = p(polymer) * log(8 / 5) .* (r .== 8.0e-3) .+ p(air) .* log.(c ./ r) .+
                p(polymer) * log((c + wall) / c)
            for (k, f) in enumerate((50.0, 1.0e4))
                @test 2im * π * f * inv(result.Y[:, :, k]) ≈
                      P .+ only(result.trace.Pg[:, :, k]) rtol = 1e-9
            end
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
        oil = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 2.2))
        a, b, w, t = 1.5e-3, 0.5e-3, 10.0e-3, 0.1e-3
        strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
            boundary = Circular(5a), fill = air)
        # The courses of a conductor around a part lie on its outline: 12 and 18 round
        # wires around the oil duct, and 6 and 12 rectangular strands around a central wire.
        bore = filler(oil, Circular(4a))
        centre = core(copper; r = a)
        hollow,
        rods = map(((bore, Circular(a), (12, 18), oil),
            (centre, Rectangular(2a, 2a), (6, 12), air))) do (inside, shape, n, medium)
            strand = Solid(:stranded, shape, copper)
            pattern = CircularPattern(n[1], boundary(inside), shape)
            inner = helical.(repeat(strand, pattern), LayRatio(12), pattern.r)
            pattern = CircularPattern(
                n[2], Circular(maximum(part -> far(part.shape), inner)), shape)
            outer = helical.(repeat(strand, pattern), LayRatio(12), pattern.r)
            return Stranded(:stranded_fill, offset(inside, 4a), medium, [inner; outer])
        end
        solid_wire = @design "solid_wire" begin
            @terminal :core begin
                core(copper; r = 4.0e-3)
            end
        end
        insulated_wire = @design "insulated_wire" begin
            @terminal :core begin
                core(copper; r = 4.0e-3)
            end
            insulation(below, polymer; t = 1.0e-3)
        end
        core_and_tubes = @design "core_and_tubes" begin
            @terminal :core begin
                core(copper; r = 10.0e-3)
            end
            screen(below, semicon; t = 1.0e-3)
            insulation(below, polymer; t = 8.0e-3)
            screen(below, semicon; t = 1.0e-3)
            @terminal :sheath begin
                sheath(below, copper; t = 1.0e-3)
            end
            bedding(below, polymer; t = 2.0e-3)
            @terminal :armor begin
                sheath(below, steel; t = 3.0e-3, tag = :armor)
            end
            jacket(below, polymer; t = 4.0e-3)
        end
        tube_and_filler = @design "tube_and_filler" begin
            filler(oil, Circular(5.0e-3))
            @terminal :core begin
                sheath(below, copper; t = 5.0e-3, tag = :core)
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        bare_strands = @design "bare_strands" begin
            @terminal :core begin
                strands
            end
        end
        bare_rods = @design "bare_rods" begin
            @terminal :core begin
                centre
                rods
            end
        end
        strands_and_filler = @design "strands_and_filler" begin
            bore
            @terminal :core begin
                hollow
            end
        end
        insulated_strands = @design "insulated_strands" begin
            @terminal :core begin
                strands
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        insulated_hollow = @design "insulated_strands_and_filler" begin
            bore
            @terminal :core begin
                hollow
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        screened_strands = @design "screened_strands" begin
            @terminal :core begin
                strands
            end
            tape(below, semicon; w = 20.0e-3, t = 0.5e-3, lay = LayRatio(10), fill = air,
                tag = :binder)
            insulation(below, polymer; t = 8.0e-3)
            @terminal :screen begin
                wires(below, copper; shape = Circular(b),
                    n = 40, lay = LayRatio(10), fill = air,
                    tag = :screen)
                tape(below, copper; w, t, lay = LayRatio(10))
            end
            jacket(below, polymer; t = 2.0e-3)
        end
        # Each cable with the radii of its tubes, the radii of its layers and the resistance
        # of each conductor. The wires of a conductor carry its current in parallel. `wire`
        # is the resistance of one wire and `ℓ` the overlength of its lay.
        wire = copper.electric.ρ / (π * a^2)
        ℓ = hypot(1, π / 12)
        R_screen = copper.electric.ρ * hypot(1, π / 10) / (40π * b^2 + w * t)
        cases = [
            (solid_wire, [0.0 4.0e-3], zeros(0, 2), [copper.electric.ρ / (π * 4.0e-3^2)]),
            (insulated_wire, [0.0 4.0e-3], [4.0e-3 5.0e-3],
                [copper.electric.ρ / (π * 4.0e-3^2)]),
            (core_and_tubes, [0.0 10.0e-3; 20.0e-3 21.0e-3; 23.0e-3 26.0e-3],
                [10.0e-3 11.0e-3; 11.0e-3 19.0e-3; 19.0e-3 20.0e-3; 21.0e-3 23.0e-3;
                 26.0e-3 30.0e-3],
                [copper.electric.ρ / (π * 10.0e-3^2), copper.electric.ρ / (π * 41.0e-6),
                    steel.electric.ρ / (π * 147.0e-6)]),
            (tube_and_filler, [5.0e-3 10.0e-3], [0.0 5.0e-3; 10.0e-3 18.0e-3],
                [copper.electric.ρ / (π * 75.0e-6)]),
            (bare_strands, [0.0 5a], zeros(0, 2), [wire / (1 + 18 / ℓ)]),
            (bare_rods, [0.0 5a], zeros(0, 2),
                [copper.electric.ρ / (π * a^2 + 18 * 4a^2 / ℓ)]),
            (strands_and_filler, [4a 8a], [0.0 4a], [wire * ℓ / 30]),
            (insulated_strands, [0.0 5a], [5a 5a+8.0e-3], [wire / (1 + 18 / ℓ)]),
            (insulated_hollow, [4a 8a], [0.0 4a; 8a 8a+8.0e-3], [wire * ℓ / 30]),
            (screened_strands, [0.0 5a; 16.0e-3 17.1e-3],
                [5a 8.0e-3; 8.0e-3 16.0e-3; 17.1e-3 19.1e-3],
                [wire / (1 + 18 / ℓ), R_screen])]
        for (design, tubes, layers, R) in cases
            # The regions of the data of a round cable are circles and annuli.
            input = CableData(design)
            @test all(placed -> placed.shape isa Union{Circular, Tubular}, input.regions)
            # A cable that declares the regions of the data has the same data, except the
            # axial field of each laid conductor, which no region contains.
            declared = build(CableDesign, design.id,
                (placed.material isa LineCableModels.DataModel.CONDUCTOR ?
                 Terminal(placed.tag, placed) : placed
                for placed in input.regions)...)
            again = CableData(declared)
            @test conductors(again) ==
                  [(; row..., helices = empty(row.helices)) for row in conductors(input)]
            @test dielectrics(again) == dielectrics(input) && again.regions == input.regions
            @test [getproperty.(conductors(input), :r_in) getproperty.(conductors(input), :r_ex)] ≈
                  tubes rtol = 1e-12
            @test [[row.r_in for row in dielectrics(input)] [row.r_ex
                                                             for row in dielectrics(input)]] ≈
                  layers rtol = 1e-12
            @test [row.material.electric.ρ / (π * (row.r_ex^2 - row.r_in^2))
                   for row in conductors(input)] ≈ R rtol = 1e-12
            names = Tuple(t.name for t in terminals(design))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[name => k for (k, name) in enumerate(names)]],
                id = design.id, line_length = 1.0)
            result = compute(
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
        bar = filler(polymer, Rectangular(10.0e-3, 5.0e-3))
        tube = Terminal(:tube, sheath(bar, copper; t = 1.0e-3))
        design = build(CableDesign, "hollow_bar", bar, tube,
            jacket(tube, polymer; t = 2.0e-3))
        input = CableData(design)
        # The tube of the filler is the cylinder of its area and its perimeter too.
        r = 30.0e-3 / 2π
        hole = sqrt(r^2 - 10.0e-3 * 5.0e-3 / π)
        @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈ [r, r + 1.0e-3] rtol = 1e-12
        @test only(conductors(input)).material.electric.ρ / (π * ((r + 1.0e-3)^2 - r^2)) ≈
              copper.electric.ρ / area(regions(design)[2].shape) rtol = 1e-12
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [hole r; r+1.0e-3 r+3.0e-3] rtol = 1e-12
        liner = insulation(bar, polymer; t = 0.5e-3, tag = :liner)
        lined = build(CableDesign, "lined_bar", bar, liner,
            Terminal(:tube, sheath(liner, copper; t = 1.0e-3)))
        input = CableData(lined)
        @test [placed.tag for placed in input.regions] == [:filler, :liner, :tube]
        @test only(conductors(input)).r_in ≈ r + 0.5e-3 rtol = 1e-12
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [hole r; r r+0.5e-3] rtol = 1e-12
        function result(shape)
            bore = filler(polymer, shape)
            core = Terminal(:core, sheath(bore, copper; t = 2.0e-3, tag = :core))
            main = insulation(core, polymer; t = 4.0e-3)
            metal = Terminal(:sheath, sheath(main, copper; t = 1.0e-3))
            hollow = build(CableDesign, "hollow", bore, core, main, metal,
                jacket(metal, polymer; t = 2.0e-3))
            system = build(CableSystem, [hollow], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "hollow", line_length = 1.0)
            return compute(
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        lead = Material(:conductor; electric = (; rho = 2.14e-7, alpha = 0.004))
        iron = Material(:conductor; electric = (; rho = 1.0e-7, mu_r = 300, alpha = 0.005))
        function results(rod, tube)
            inner = Solid(:rod, Circular(10.0e-3), rod)
            outer = Solid(:tube, offset(inner, 2.0e-3), tube)
            merged = build(CableDesign, "merged", Terminal(:core, Group(inner, outer)),
                Solid(:insulation, offset(outer, 5.0e-3), polymer))
            film = Solid(:film, offset(inner, 1.0e-6), polymer)
            apart = Terminal(:tube, Solid(:tube, offset(film, 2.0e-3), tube))
            layers = build(CableDesign, "layers", Terminal(:core, inner), film, apart,
                Solid(:insulation, offset(apart, 5.0e-3), polymer))
            return map(((merged, [:core => 1]), (layers, [:core => 1, :tube => 1]))) do case
                system = build(CableSystem, [first(case)], [Placement(0.0, -1.0)];
                    connections = [last(case)], id = first(case).id, line_length = 1.0)
                return compute(
                    LineParametersProblem(
                        system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
