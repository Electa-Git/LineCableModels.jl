using LineCableModels.BaseGeometry: Contour

@testset "DataModel builders" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))

    @testset "the wires of the references" begin
        bare = @design "bare_wire" begin
            @terminal :core begin
                core(copper; r = 0.0425)
            end
        end
        insulated = @design "insulated_wire" begin
            @terminal :core begin
                core(copper; r = 0.0425)
            end
            insulation(below, polymer; t = 1.0e-3)
        end
        @test [t.name => regions(t) for t in terminals(bare)] ==
              [:core => regions(bare)[[1]]]
        @test r_ex(boundary(bare)) == 0.0425
        @test [(placed.tag, placed.material) for placed in regions(insulated)] ==
              [(:core, copper), (:insulation, polymer)]
        @test [t.name => regions(t) for t in terminals(insulated)] ==
              [:core => regions(insulated)[[1]]]
        @test r_ex(boundary(insulated)) ≈ 0.0435
    end

    @testset "the coaxial cables of the references" begin
        for (case, strand) in (("coaxial_circular_strands", Circular(1.5e-3)),
            ("coaxial_rectangular_strands", Rectangular(3.0e-3, 3.0e-3)))
            design = @design "coaxial" begin
                @terminal :core begin
                    core(copper; r = 1.5e-3)
                    stranded(
                        below, copper; shape = strand, n = (6, 12, 18), lay = LayRatio(12),
                        boundary = Tubular(1.5e-3, 10.5e-3), fill = air)
                end
                screen(below, semicon; t = 1.0e-3)
                insulation(below, polymer; t = 8.0e-3)
                screen(below, semicon; t = 1.0e-3)
                @terminal :sheath begin
                    sheath(below, copper; t = 1.0e-3)
                end
                bedding(below, polymer; t = 3.0e-3)
                @terminal :armour begin
                    wires(
                        below, steel; shape = Circular(2.0e-3), n = 40, lay = LayRatio(10),
                        fill = air, tag = :armor)
                end
                jacket(below, polymer; t = 4.0e-3)
            end
            # The reference cable declares its central wire inside the fill of its core, with
            # the radii of its courses and its sheath.
            reference = first(Dict(REFERENCES)[case].system.designs)

            @test [placed.material for placed in regions(design)] ==
                  [placed.material for placed in regions(reference)]
            @test all(isapprox(f(a.shape), f(b.shape); rtol = 1.0e-12, atol = 1.0e-15)
            for (a, b) in zip(regions(design), regions(reference))
            for f in (area, far, distance, shape -> real(centroid(shape)),
                shape -> imag(centroid(shape))))
            @test [placed.tag
                   for placed in regions(design)
                   if placed.shape isa LineCableModels.PerforatedShape] ==
                  [:stranded_fill, :armor_fill]
            @test [t.name => length(regions(t)) for t in terminals(design)] ==
                  [t.name => length(regions(t)) for t in terminals(reference)]

            input, expected = CableData(design), CableData(reference)
            @test all(isapprox(getfield(a, name), getfield(b, name);
                          rtol = 1.0e-12, atol = 1.0e-15)
            for (a, b) in zip(conductors(input), conductors(expected))
            for name in (:r_in, :r_ex))
            @test all(isapprox(f(axial(a)), f(axial(b)); rtol = 1.0e-12)
            for (a, b) in zip(conductors(input), conductors(expected))
            for f in (first, row -> row.flux, last))
            @test all(isapprox(f(a.material.electric), f(b.material.electric);
                          rtol = 1.0e-12, atol = 1.0e-15)
            for (a, b) in zip(conductors(input), conductors(expected))
            for f in (resistivity, permeability, temperature_coefficient))
            @test indexin(conductors(input), annuli(input)) ==
                  indexin(conductors(expected), annuli(expected))
            @test all(isapprox(a.r_in, b.r_in; rtol = 1.0e-12) &&
                      isapprox(a.r_ex, b.r_ex; rtol = 1.0e-12) && a.material == b.material
            for (a, b) in zip(dielectrics(input), dielectrics(expected)))
        end
    end

    @testset "a tape, a course of wires and the formations of cables" begin
        # A tape and a course of wires on a rod of 10 mm. The strips lie at the mean radius
        # of their layer, and the wires one radius from the rod. Each is on its helix.
        rod = Circular(10.0e-3)
        @test tape(rod, copper; w = 10.0e-3, t = 0.1e-3, lay = LayRatio(10)) ==
              Stranded(
            :tape_fill, Tubular(10.0e-3, 10.0e-3 + 0.1e-3),
            Material(:insulator; electric = (; rho = Inf)),
            helical.(
                repeat(Solid(:tape, Rectangular(10.0e-3, 0.1e-3), copper),
                    CircularPattern(1; r = 10.0e-3 + 0.1e-3 / 2)), LayRatio(10), 10.0e-3 +
                                                                                 0.1e-3 / 2))
        @test tape(rod, semicon; w = 23.0e-3, t = 0.5e-3, n = 2, lay = LayRatio(10)) ==
              Stranded(
            :tape_fill, Tubular(10.0e-3, 10.0e-3 + 0.5e-3),
            Material(:insulator; electric = (; rho = Inf)),
            helical.(
                repeat(Solid(:tape, Rectangular(23.0e-3, 0.5e-3), semicon),
                    CircularPattern(2; r = 10.0e-3 + 0.5e-3 / 2)), LayRatio(10), 10.0e-3 +
                                                                                 0.5e-3 / 2))
        @test wires(rod, copper; shape = Circular(1.0e-3), n = 12, lay = LayRatio(8)) ==
              Stranded(
            :wires_fill, Tubular(10.0e-3, 10.0e-3 + 2.0e-3),
            Material(:insulator; electric = (; rho = Inf)),
            helical.(
                repeat(Solid(:wires, Circular(1.0e-3), copper),
                    CircularPattern(12; r = 10.0e-3 + 1.0e-3)), LayRatio(8), 10.0e-3 +
                                                                             1.0e-3))
        # Six equal wires touch on an equal wire. With a clearance for their width on a helix
        # they do not fit, and the twelve wires of the next course do.
        r, lay = 1.0e-3, LayRatio(12)
        course(n, inner; keywords...) = wires(
            inner, copper; shape = Circular(r), n, lay, keywords...)
        gap_frac = overlength(lay, 2r) - 1
        @test length(course(6, Circular(r)).parts) == 6
        @test_throws LineCableModels.DataModel.OverlapError course(6, Circular(r); gap_frac)
        @test course(12, Circular(3r); gap_frac) == course(12, Circular(3r))
        # Four strips that close the circle at their mean radius fit, and with the clearance only
        # three of them do.
        t = 0.1e-3
        strips(n; keywords...) = tape(
            Circular(r), copper; w = (r + t / 2) * π / 2, t, n, lay, keywords...)
        @test length(strips(4).parts) == 4
        @test_throws LineCableModels.DataModel.OverlapError strips(4; gap_frac)
        @test strips(3; gap_frac) == strips(3)
        # A builder of a layer takes a part as it takes its outline.
        @test insulation(Solid(:rod, rod, copper), polymer; t = 1.0e-3) ==
              insulation(rod, polymer; t = 1.0e-3) ==
              Solid(:insulation, Tubular(10.0e-3, 10.0e-3 + 1.0e-3), polymer)
        wire = @design "insulated_wire" begin
            @terminal :core begin
                core(copper; r = 0.0425)
            end
            insulation(below, polymer; t = 1.0e-3)
        end
        R = r_ex(boundary(wire))
        formation = trefoil(wire; spacing = 2R, at = Placement(0.0, -1.0))
        touching = [Placement(0.0, -1.0 + 2R / sqrt(3)), Placement(-R, -1.0 - R / sqrt(3)),
            Placement(R, -1.0 - R / sqrt(3))]
        @test isapprox([c for p in formation for c in (p.x, p.y, p.φ)],
            [c for p in touching for c in (p.x, p.y, p.φ)]; rtol = 1.0e-15)
        @test_throws DomainError trefoil(wire; spacing = 2R - 1.0e-6)
        @test isapprox(
            [c
             for p in flat(wire; n = 3, spacing = 0.1, at = Placement(0.0, -1.0))
             for c in (p.x, p.y, p.φ)],
            [-0.1, -1.0, 0.0, 0.0, -1.0, 0.0, 0.1, -1.0, 0.0]; rtol = 1.0e-15)
        @test isapprox(
            [c
             for p in
                 flat(wire; n = 3, spacing = 0.1, angle = π / 2, at = Placement(0.0, -1.0))
             for c in (p.x, p.y, p.φ)],
            [0.0, -1.1, 0.0, 0.0, -1.0, 0.0, 0.0, -0.9, 0.0]; rtol = 1.0e-15)
        @test_throws DomainError flat(wire; n = 3, spacing = 2R - 1.0e-6)
    end

    @testset "the courses of a stranded conductor lie on the part inside it" begin
        oil = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 2.2))
        wire = Circular(1.5e-3)
        # A course of one wire with no part inside it is the wire on the center.
        centered = @design "centered" begin
            @terminal :core begin
                stranded(copper; shape = wire, n = (1, 6, 12, 18), lay = LayRatio(12),
                    boundary = Circular(10.5e-3), fill = air)
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        @test centroid(first(regions(centered)).shape) == 0.0
        # The wires of a first course of three touch each other about the center.
        r = 1.5e-3 / sinpi(1 / 3)
        three = build(CableDesign, "three",
            Terminal(:core,
                stranded(copper; shape = wire, n = (3, 9), lay = LayRatio(12),
                    boundary = Circular(r + 4.5e-3), fill = air)))
        @test all(placed -> abs(centroid(placed.shape)) ≈ r, regions(three)[1:3])
        # A rectangular strand bends around the part inside its course.
        @test_throws DomainError build(CableDesign, "rods",
            Terminal(:core,
                stranded(copper; shape = Rectangular(3.0e-3, 3.0e-3), n = (6,),
                    lay = LayRatio(12), boundary = Circular(4.5e-3))))
        # The same conductor with its central wire declared before its courses has the same
        # coaxial input.
        composed = @design "composed" begin
            @terminal :core begin
                core(copper; r = 1.5e-3)
                stranded(below, copper; shape = wire, n = (6, 12, 18), lay = LayRatio(12),
                    boundary = Tubular(1.5e-3, 10.5e-3), fill = air)
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        input, expected = CableData(centered), CableData(composed)
        @test first(dielectrics(input)).r_ex ≈ first(dielectrics(expected)).r_ex rtol = 1.0e-12
        a, b = only(conductors(input)), only(conductors(expected))
        @test all(isapprox(f(a), f(b); rtol = 1.0e-12)
        for f in (row -> row.r_ex, row -> row.material.electric.ρ,
            row -> row.material.electric.μᵣ,
            row -> axial(row).turns, row -> axial(row).flux, row -> axial(row).linkage))
        # Courses around a filler have no wire on the center.
        hollow = @design "hollow" begin
            Solid(:duct, Circular(6.0e-3), oil)
            @terminal :core begin
                stranded(below, copper; shape = wire, n = (12, 18), lay = LayRatio(12),
                    boundary = Tubular(6.0e-3, 12.0e-3), fill = oil)
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        input = CableData(hollow)
        @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈
              [6.0e-3, 12.0e-3]
    end

    @testset "a course declared by its lay ratio, its lay length or its lay angle" begin
        # The wires of the screen lie at the radius 2.5 mm, where a lay ratio of 10 is a lay
        # length of 50 mm.
        r, p = 2.5e-3, 50.0e-3
        inputs = map((LayRatio(10), Pitch(p), LayAngle(atan(2π * r, p)))) do lay
            design = @design "screened_wire" begin
                @terminal :core begin
                    core(copper; r = 1.0e-3)
                end
                insulation(below, polymer; t = 1.0e-3)
                @terminal :screen begin
                    wires(
                        below, copper; shape = Circular(0.5e-3), n = 12, lay, tag = :screen)
                end
            end
            return CableData(design)
        end
        @test all(isapprox(f(a), f(b); rtol = 1.0e-12)
        for input in inputs[2:3]
        for (a, b) in zip(conductors(input), conductors(first(inputs)))
        for f in (row -> row.material.electric.ρ, row -> row.material.electric.μᵣ,
            row -> axial(row).turns, row -> axial(row).flux, row -> axial(row).linkage))
    end

    # A form takes a material of any class, and a role the classes of its physics.
    @testset "the builders of a form and of a role" begin
        shape = Circular(4.0e-3)
        wire = core(copper; r = 4.0e-3)
        @test wire == core(copper, shape) == Solid(:core, shape, copper)
        for material in (copper, polymer, semicon)
            @test solid(material, shape) == Solid(:solid, shape, material)
            @test shell(wire, material; t = 1.0e-3) ==
                  Solid(:shell, offset(wire, 1.0e-3), material)
        end
        layer(build, material) = build(wire, material; t = 1.0e-3)
        course(material) = wires(wire, material; shape = Circular(0.5e-3), n = 6,
            lay = LayRatio(10))
        strand(material) = stranded(material; shape = Circular(1.0e-3), n = (1, 6),
            lay = LayRatio(12), boundary = Circular(3.0e-3))
        for (declare, accepted) in (
            (material -> core(material, shape), (copper,)),
            (material -> core(material; r = 4.0e-3), (copper,)),
            (strand, (copper,)), (course, (copper,)),
            (material -> layer(sheath, material), (copper,)),
            (material -> layer(screen, material), (copper, semicon)),
            (material -> filler(material, shape), (polymer,)),
            (material -> layer(insulation, material), (polymer,)),
            (material -> layer(bedding, material), (polymer,)),
            (material -> layer(jacket, material), (polymer,)))
            for material in (copper, polymer, semicon)
                if material in accepted
                    @test first(regions(declare(material))).material == material
                else
                    @test_throws MethodError declare(material)
                end
            end
        end
    end

    @testset "a tube around a filler, a sector and a pipe" begin
        oil = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 2.2))
        bore = filler(oil, Circular(5.0e-3))
        @test bore == Solid(:filler, Circular(5.0e-3), oil)
        @test core(copper, offset(bore, 5.0e-3)) ==
              Solid(:core, Tubular(5.0e-3, 10.0e-3), copper)
        # In a block, a conductive layer around the part before it is a sheath under the tag
        # of its conductor.
        hollow = @design "hollow" begin
            filler(oil, Circular(5.0e-3))
            @terminal :core begin
                sheath(below, copper; t = 5.0e-3, tag = :core)
            end
            insulation(below, polymer; t = 8.0e-3)
        end
        @test regions(hollow)[2] == core(copper, offset(bore, 5.0e-3))
        # A filler between two parts has its own shape, and the layer after it lies around it.
        gap = @design "gap" begin
            @terminal :core begin
                core(copper, Circular(4.0e-3))
            end
            filler(oil, Tubular(4.0e-3, 5.0e-3))
            insulation(below, polymer; t = 1.0e-3)
        end
        @test [(placed.tag, placed.shape) for placed in regions(gap)] == [
            (:core, Circular(4.0e-3)), (:filler, Tubular(4.0e-3, 5.0e-3)),
            (:insulation, Tubular(5.0e-3, 6.0e-3))]
        input = CableData(hollow)
        @test [only(conductors(input)).r_in, only(conductors(input)).r_ex] ≈
              [5.0e-3, 10.0e-3]
        @test [getproperty.(dielectrics(input), :r_in) getproperty.(dielectrics(input), :r_ex)] ≈
              [0.0 5.0e-3; 10.0e-3 18.0e-3]

        # The sector cable and the pipe of the references, declared with the builders.
        designs = Dict(first(case) => first(last(case).system.designs)
        for case in REFERENCES)
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        t = 1.1e-3
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), t / sind(60), 1.02e-3, Placement(0, 0))
        single = @design "insulated_sector" begin
            @terminal :core begin
                core(aluminum, sector)
            end
            insulation(below, pvc; t, tag = :core_insulation)
            jacket(below, pvc; t = 3.0e-3)
        end
        reference = designs["one_insulated_sector"]
        @test regions(single) == regions(reference)
        @test terminals(single) == terminals(reference)

        pe = Material(:insulator; electric = (; rho = 1.0e15, eps_r = 2.3))
        xlpe = Material(:insulator;
            electric = (; rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3))
        pipe_aluminum = Material(:conductor; electric = (; rho = 3.365e-8, alpha = 0.00429))
        pipe_steel = Material(:conductor;
            electric = (; rho = 7.0e-8, mu_r = 10, alpha = 0.0045))
        at = Placement(2 * 28.0e-3 / sqrt(3), 0.0)
        function round_core(name)
            conductor = Terminal(name,
                core(pipe_aluminum, Circular(19.5e-3, at); tag = name))
            return Group(conductor,
                insulation(conductor, xlpe; t = 8.5e-3, tag = Symbol(name, :_insulation)))
        end
        pipe = @design "pipe_type_3x1000" begin
            duct(xlpe; shape = Circular(62.0e-3), tag = :filler,
                components = [@at(round_core(:a), (0.0, 0.0, 0.0)),
                    @at(round_core(:b), (0.0, 0.0, 2π / 3)),
                    @at(round_core(:c), (0.0, 0.0, 4π / 3))])
            @terminal :pipe begin
                sheath(below, pipe_steel; t = 3.0e-3, tag = :pipe)
            end
            jacket(below, pe; t = 5.0e-3)
        end
        reference = designs["three_cores_steel_pipe"]
        @test regions(pipe) == regions(reference)
        @test terminals(pipe) == terminals(reference)
        # Outside a block, a builder of a layer takes the part inside it first. The terminal
        # of the pipe is then declared around its one region, as the reference declares it.
        bundle = duct(xlpe; shape = Circular(62.0e-3), tag = :filler,
            components = [@at(round_core(:a), (0.0, 0.0, 0.0)),
                @at(round_core(:b), (0.0, 0.0, 2π / 3)),
                @at(round_core(:c), (0.0, 0.0, 4π / 3))])
        shell = Terminal(:pipe, sheath(bundle, pipe_steel; t = 3.0e-3, tag = :pipe))
        plain = build(CableDesign, "pipe_type_3x1000", bundle, shell,
            jacket(shell, pe; t = 5.0e-3))
        @test plain.tree == reference.tree
        @test CableData(pipe) == CableData(plain)
    end

    @testset "equal cores under a name each, and a rope" begin
        # The cores on a circle are conductors of their own, each with its insulation.
        wire = core(copper; r = 5.0e-3)
        phase(name) = Group(Terminal(name, wire), insulation(wire, polymer; t = 3.0e-3))
        r = 9.3e-3
        trio = cores(phase.((:a, :b, :c)); r)
        @test trio[1] == LineCableModels.resolve(Placement(r, 0.0, 0.0), phase(:a))
        @test [centroid(boundary(member)) for member in trio] ≈
              r .* cis.([0, 2π / 3, 4π / 3])
        @test [first(member.parts).part.shape.at.φ for member in trio] ≈ [0, 2π / 3, 4π / 3]
        @test [first(member.parts).name for member in trio] == [:a, :b, :c]
        # One core and the names of its copies declare the same cores.
        @test cores(phase(:core), (:a, :b, :c); r) == trio
        sector = Terminal(:core,
            Solid(:core,
                LineCableModels.SectorShaped(
                    0, 10.0e-3, 2π / 3, 0, 1.0e-3, Placement(0, 0)), copper))
        turned = cores(sector, [:a, :b, :c]; r = 0, start_angle = π / 2)
        @test [only(member.parts).name for member in turned] == [:a, :b, :c]
        @test [boundary(member).at.φ for member in turned] ≈ π / 2 .+ [0, 2π / 3, 4π / 3]
        @test all(member -> area(boundary(member)) ≈ area(boundary(sector)), turned)
        screened = Group(phase(:core).parts..., Terminal(:screen, sheath(phase(:core), copper; t = 1.0e-3)))
        for several in (screened, insulation(wire, polymer; t = 3.0e-3))
            @test_throws ArgumentError cores(several, (:a, :b); r)
        end
        design = @design "three_cores" begin
            duct(polymer; shape = Circular(20.0e-3), components = trio)
            jacket(below, polymer; t = 2.0e-3)
        end
        @test [t.name => length(regions(t)) for t in terminals(design)] ==
              [:a => 1, :b => 1, :c => 1]
        # A rope of seven members of seven wires: one member on the center and six around it.
        strand = stranded(copper; shape = Circular(1.5e-3), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(4.5e-3))
        laid = rope(strand; n = (1, 6), lay = LayRatio(14), boundary = Circular(13.5e-3))
        @test laid ==
              Stranded(
            :rope_fill, Circular(13.5e-3), Material(:insulator; electric = (; rho = Inf)),
            [strand;
             helical.(repeat(strand, CircularPattern(6; r = 9.0e-3)), LayRatio(14), 9.0e-3)])
        conductor = Terminal(:core, laid)
        roped = build(CableDesign, "rope", conductor,
            Solid(:insulation, offset(conductor, 4.0e-3), polymer))
        @test only(terminals(roped)).name == :core
        @test length(LineCableModels.DataModel.strands(only(terminals(roped)))) == 49
        @test r_ex(boundary(roped)) ≈ 17.5e-3
    end

    @testset "a system from the cables of a block" begin
        wire = @design "insulated_wire" begin
            @terminal :core begin
                core(copper; r = 0.0425)
            end
            insulation(below, polymer; t = 1.0e-3)
        end
        system = @system "pair" begin
            @at wire (0.0, -1.0) core = 1
            @at wire (0.1, -1.0) core = 2
        end
        reference = build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(0.1, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "pair")
        @test (system.id, system.placements) ==
              (reference.id, reference.placements)
        @test regions(system) == regions(reference)
        @test system.terminals == reference.terminals
    end

    @testset "a tape alone and the courses of a stranded core" begin
        taped = @design "taped_wire" begin
            @terminal :core begin
                core(copper; r = 1.0e-3)
            end
            insulation(below, polymer; t = 1.0e-3)
            @terminal :screen begin
                tape(below, copper; w = 2.0e-3, t = 0.1e-3, lay = LayRatio(10))
            end
        end
        @test [placed.tag
               for placed in regions(taped)
               if placed.shape isa LineCableModels.PerforatedShape] == [:tape_fill]
        input = CableData(taped)
        @test [last(conductors(input)).r_in, last(conductors(input)).r_ex] ≈
              [2.0e-3, 2.1e-3]
        # A strip as wide as the turn of its course covers the course: its fill is empty.
        R, t = 2.0e-3, 0.5e-3
        center = Solid(:center, Circular(R), polymer)
        full = build(CableDesign, "full_turn", center,
            Terminal(:screen,
                tape(center, copper; w = 2π * (R + t / 2), t, lay = LayRatio(12),
                    fill = polymer)))
        gap = only(placed.shape
        for placed in regions(full)
        if placed.shape isa LineCableModels.PerforatedShape)
        @test area(gap) ≈ 0 atol = 1.0e-20
        # The strip is a ring, with an outer and an inner circle. Its span is the full turn within
        # rounding, on either side of it, and the ring was drawn as a sector with a slit.
        for R in (7.0e-3, 10.0e-3, 12.0e-3, 15.5e-3, 20.0e-3, 31.0e-3),
            t in (0.1e-3, 0.2e-3)

            strip = first(tape(Circular(R), copper; w = 2π * (R + t / 2), t,
                lay = LayRatio(12)).parts).shape
            @test length(Contour(strip).paths) == 2
        end
        # A strand is its wires in one fill: the wire on the center, and each course on the
        # course inside it, with its lay and the angle of its first wire.
        conductor = stranded(copper; shape = Circular(1.5e-3), n = (1, 6, 12),
            lay = (LayRatio(10), LayRatio(10), LayRatio(12)), boundary = Circular(7.5e-3),
            start_angle = (0, 0, π / 12))
        wire = Solid(:stranded, Circular(1.5e-3), copper)
        @test conductor ==
              Stranded(:stranded_fill, Circular(7.5e-3),
            Material(:insulator; electric = (; rho = Inf)),
            [wire;
             helical.(repeat(wire, CircularPattern(6; r = 3.0e-3)), LayRatio(10), 3.0e-3);
             helical.(repeat(wire, CircularPattern(12; r = 6.0e-3, start_angle = π / 12)),
                 LayRatio(12), 6.0e-3)])
    end

    @testset "the terminal of a conductor stands around its strands" begin
        # A terminal is the parts of one conductor, and it contains no terminal. The copies
        # of a part with a terminal are cables of their own, which an enclosure contains beside a
        # conductor under its terminal.
        around = repeat(Terminal(:b, Solid(:b, Circular(1.0e-3), copper)),
            CircularPattern(6, Circular(1.0e-3), Circular(1.0e-3)))
        pair = Enclosure(:fill, Circular(10.0e-3), air,
            [Solid(:a, Circular(1.0e-3), copper); around])
        @test_throws "ArgumentError: the terminal :a contains the terminal :b" Terminal(:a, pair)
        cables = build(CableDesign, "pair",
            Enclosure(:fill, Circular(10.0e-3), air,
                [Terminal(:a, Solid(:a, Circular(1.0e-3), copper)); around]))
        @test [t.name => regions(t) for t in terminals(cables)] ==
              [name => regions(cables)[[k]] for (k, name) in enumerate([:a; fill(:b, 6)])]
        # The strands of each builder inside one terminal. The wires and the tape lie on a core.
        strand = stranded(copper; shape = Circular(1.5e-3), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(4.5e-3))
        wire = core(copper; r = 2.0e-3)
        for (id, part) in (("stranded", strand),
            ("rope",
                rope(strand; n = (1, 6), lay = LayRatio(14), boundary = Circular(13.5e-3))),
            ("wires",
                Group(wire,
                    wires(
                        wire, copper; shape = Circular(0.5e-3), n = 12, lay = LayRatio(10)))),
            ("tape",
                Group(wire, tape(wire, copper; w = 2.0e-3, t = 0.1e-3, lay = LayRatio(10)))))
            design = build(CableDesign, id, Terminal(:core, part))
            @test design isa CableDesign
            @test unique(t.name for t in terminals(design)) == [:core]
        end
    end

    @testset "a duct and the formations of a system written as blocks" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))

        # @duct in a @design block, against the plain enclosure of the three sectors.
        span, t = deg2rad(119.0), 1.1e-3
        sector = SectorShaped(0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
        function insulated(name)
            conductor = Terminal(name, Solid(name, sector, aluminum))
            return Group(conductor,
                Solid(Symbol(name, :_insulation), offset(conductor, t), pvc))
        end
        bundle = Enclosure(:filler, Circular(13.57e-3), pvc,
            [LineCableModels.resolve(Placement(0.0, 0.0, 0.0), insulated(:a)),
                LineCableModels.resolve(Placement(0.0, 0.0, 2π / 3), insulated(:b)),
                LineCableModels.resolve(Placement(0.0, 0.0, 4π / 3), insulated(:c))])
        plain = build(CableDesign, "three_sectors", bundle,
            Solid(:jacket, offset(bundle, 2.1e-3), pvc))
        block = @design "three_sectors" begin
            @duct pvc shape=Circular(13.57e-3) tag=:filler begin
                @at insulated(:a) (0.0, 0.0, 0.0)
                @at insulated(:b) (0.0, 0.0, 2π / 3)
                @at insulated(:c) (0.0, 0.0, 4π / 3)
            end
            jacket(below, pvc; t = 2.1e-3)
        end
        @test block.tree == plain.tree
        @test sprint(show, MIME"text/plain"(), block) ==
              sprint(show, MIME"text/plain"(), plain)

        # A line of the block that gives several parts, as cores does.
        metal = core(copper; r = 2.0e-3)
        phase(name) = Group(Terminal(name, metal), insulation(metal, polymer; t = 1.0e-3))
        plain = build(CableDesign, "cores",
            duct(pvc; shape = Circular(8.0e-3),
                components = cores(phase.((:a, :b, :c)); r = 3.6e-3)))
        block = build(CableDesign, "cores",
            @duct pvc shape = Circular(8.0e-3) begin
                cores(phase.((:a, :b, :c)); r = 3.6e-3)...
            end)
        @test block.tree == plain.tree
        @test sprint(show, MIME"text/plain"(), block) ==
              sprint(show, MIME"text/plain"(), plain)

        # The docstring example of @duct.
        pair = @design "pair" begin
            @duct polymer shape=Circular(7.0e-3) tag=:filler begin
                @at phase(:a) (-3.5e-3, 0.0)
                @at phase(:b) (3.5e-3, 0.0)
            end
        end
        @test r_ex(boundary(pair)) ≈ 7.0e-3

        # Formation lines.
        cable = @design "xlpe_18_30kv_1x630al" begin
            @terminal :core begin
                core(aluminum; r = 14.16e-3)
            end
            screen(below, semicon; t = 0.8e-3, tag = :semicon_inner)
            insulation(below, polymer; t = 8.0e-3)
            screen(below, semicon; t = 0.8e-3, tag = :semicon_outer)
            @terminal :sheath begin
                sheath(below, copper; t = 0.3e-3, tag = :screen)
            end
            jacket(below, polymer; t = 2.5e-3)
        end
        s = 2r_ex(boundary(cable))
        plain = build(CableSystem, fill(cable, 3),
            trefoil(cable; spacing = s, at = Placement(0.0, -1.0));
            connections = [[:core => k, :sheath => 4] for k in 1:3], id = "trefoil")
        system = @system "trefoil" begin
            @trefoil cable (0.0, -1.0) spacing=s core=(1, 2, 3) sheath=4
        end
        @test sprint(show, MIME"text/plain"(), system) ==
              sprint(show, MIME"text/plain"(), plain)
        system = @system "trefoil" begin
            @trefoil cable (0.0, -1.0) spacing=s core=1:3 sheath=4
        end
        @test sprint(show, MIME"text/plain"(), system) ==
              sprint(show, MIME"text/plain"(), plain)

        plain = build(CableSystem, fill(cable, 3),
            flat(cable; n = 3, spacing = 0.5, at = Placement(0.0, -1.0));
            connections = [[:core => 2k - 1, :sheath => 2k] for k in 1:3], id = "row")
        system = @system "row" begin
            @flat cable (0.0, -1.0) n=3 spacing=0.5 core=(1, 3, 5) sheath=(2, 4, 6)
        end
        @test sprint(show, MIME"text/plain"(), system) ==
              sprint(show, MIME"text/plain"(), plain)

        plain = build(CableSystem, fill(cable, 6),
            vcat(trefoil(cable; spacing = s, at = Placement(-1.0, -1.0)),
                trefoil(cable; spacing = s, at = Placement(1.0, -1.0)));
            connections = [[:core => k, :sheath => k <= 3 ? 7 : 8] for k in 1:6], id = "two")
        system = @system "two" begin
            @trefoil cable (-1.0, -1.0) spacing=s core=(1, 2, 3) sheath=7
            @trefoil cable (1.0, -1.0) spacing=s core=(4, 5, 6) sheath=8
        end
        @test sprint(show, MIME"text/plain"(), system) ==
              sprint(show, MIME"text/plain"(), plain)

        # An @at line beside a formation line, and the @system of its own docstring.
        plain = build(CableSystem, fill(cable, 4),
            vcat(Placement(0.0, -2.0), trefoil(cable; spacing = s, at = Placement(0.0, -1.0)));
            connections = [[[:core => 4, :sheath => 5]];
                           [[:core => k, :sheath => 6] for k in 1:3]],
            id = "mixed")
        system = @system "mixed" begin
            @at cable (0.0, -2.0) core=4 sheath=5
            @trefoil cable (0.0, -1.0) spacing=s core=(1, 2, 3) sheath=6
        end
        @test sprint(show, MIME"text/plain"(), system) ==
              sprint(show, MIME"text/plain"(), plain)
        wire = @design "bare_wire" begin
            @terminal :core begin
                core(copper; r = 4.0e-3)
            end
        end
        pair = @system "pair" begin
            @at wire (0.0, -1.0) core = 1
            @at wire (0.1, -1.0) core = 2
        end
        @test [row.connection for row in pair.terminals] == [1, 2]
        circuit = @system "circuit" begin
            @trefoil wire (0.0, -1.0) spacing=0.1 core=(1, 2, 3)
        end
        @test [row.connection for row in circuit.terminals] == [1, 2, 3]
        pair = @system "pair" begin
            @flat wire (0.0, -1.0) n=2 spacing=0.1 core=(1, 2)
        end
        @test [row.connection for row in pair.terminals] == [1, 2]

        # An index that gives neither one value nor one per copy.
        @test_throws DimensionMismatch @trefoil cable (0.0, -1.0) spacing=s core=(1, 2)
        # A formation without its spacing throws the error of the function.
        @test_throws UndefKeywordError @trefoil cable (0.0, -1.0) core = (1, 2, 3)
    end
end
