using LineCableModels.DataModel: Elliptic, Polygonal, SectorShaped

# A shape of this file, to test what a shape owes: a rectangle `w` by `2r` closed by two half circles.
struct Stadium{T <: Real} <: LineCableModels.DataModel.AbstractPrimitive{T}
    w::T
    r::T
    at::Placement{T}
end
function LineCableModels.BaseGeometry.Contour(s::Stadium{T}) where {T}
    (; w, r, at) = s
    return LineCableModels.BaseGeometry.Contour([LineCableModels.BaseGeometry.Curve{T}[
        LineCableModels.BaseGeometry.Segment(at(complex(-w / 2, -r)), at(complex(w / 2, -r))),
        LineCableModels.BaseGeometry.Arc(
            Placement(at(complex(w / 2, zero(T))), at.φ -
                                                   T(π) / 2), r, T(π)),
        LineCableModels.BaseGeometry.Segment(at(complex(w / 2, r)), at(complex(-w / 2, r))),
        LineCableModels.BaseGeometry.Arc(
            Placement(at(complex(-w / 2, zero(T))), at.φ +
                                                    T(π) / 2), r, T(π))]])
end
LineCableModels.resolve(at::Placement, s::Stadium) = Stadium(s.w, s.r, at * s.at)
Base.map(f, s::Stadium) = Stadium(f(s.w), f(s.r), map(f, s.at))

@testset "DataModel designs" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    air = Material(:insulator; electric = (; rho = Inf))

    @testset "a bare wire is one terminal" begin
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Solid(:core_metal, Circular(0.0425), copper)))
        @test [t.name => regions(t) for t in terminals(wire)] ==
              [:core => regions(wire)[[1]]]
    end

    @testset "an insulation carries no terminal" begin
        metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        wire = build(CableDesign, "insulated_wire", metal,
            Solid(:core_insulation, offset(metal, 1.0e-3), polymer))
        @test [t.name => regions(t) for t in terminals(wire)] ==
              [:core => regions(wire)[[1]]]
        layer = regions(wire)[2].shape
        @test r_in(layer) == 0.0425 && r_ex(layer) ≈ 0.0435
        @test r_ex(boundary(wire)) ≈ 0.0435
    end

    @testset "the coaxial cables of the references" begin
        semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
        steel = Material(:conductor;
            electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
        for (strand, metal) in ((Circular(1.5e-3), 37π * 1.5e-3^2),
            (Rectangular(3.0e-3, 3.0e-3), π * 1.5e-3^2 + 36 * 9.0e-6))
            # The courses and the armour at their radii, and on the outline of the part
            # inside them.
            design,
            contextual = map((
                (n, r, inner, member) -> CircularPattern(n; r),
                (n, r, inner, member) -> CircularPattern(n, inner, member))) do pattern
                laid = [Solid(:core_centre, Circular(1.5e-3), copper)]
                for (k, n) in enumerate((6, 12, 18))
                    inner = Circular(maximum(part -> far(part.shape), laid))
                    course = repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                        pattern(n, 3.0e-3k, inner, strand))
                    laid = [laid; helical.(course, LayRatio(12), 3.0e-3k)]
                end
                core = Terminal(:core, Stranded(:core_fill, Circular(10.5e-3), air, laid))
                semicon_inner = Solid(:core_semicon_inner, offset(core, 1.0e-3), semicon)
                main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
                semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
                metallic = Terminal(:sheath,
                    Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
                under = Solid(:sheath_bedding, offset(metallic, 3.0e-3), polymer)
                wire = Circular(2.0e-3)
                armour = Terminal(:armour,
                    Stranded(:armour_fill, offset(under, 4.0e-3), air,
                        helical.(
                            repeat(Solid(:armour_wires, wire, steel),
                                pattern(40, 26.5e-3, boundary(under), wire)),
                            LayRatio(10), 26.5e-3)))
                return build(CableDesign, "coaxial", core, semicon_inner, main,
                    semicon_outer, metallic, under, armour,
                    Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
            end
            # The strands of the core and of the armour, each with the overlength and the
            # turns per unit length of its lay.
            core,
            armour = [LineCableModels.DataModel.strands(design.tree.parts[k])
                      for k in (1, 7)]
            others = [LineCableModels.DataModel.strands(contextual.tree.parts[k])
                      for k in (1, 7)]
            @test all(abs(centroid(a.S)) ≈ abs(centroid(b.S))
            for (strands, declared) in zip((core, armour), others)
            for (a, b) in zip(strands, declared))
            @test all(map((a, b) -> far(a.shape) ≈ far(b.shape), regions(design),
                regions(contextual)))
            @test length(regions(design)) == 85
            @test [t.name for t in terminals(design)] == [:core, :sheath, :armour]
            @test [count(region -> region.material.electric.ρ < 1.0, regions(t))
                   for t in terminals(design)] == [37, 1, 40]
            @test r_ex(boundary(design)) ≈ 32.5e-3
            @test [count(placed -> placed.tag === tag, regions(design))
                   for tag in
                       (:core_strands_1, :core_strands_2, :core_strands_3, :armour_wires)] ==
                  [6, 12, 18, 40]
            # The centre wire lies straight. The 36 strands of the courses and the 40 wires
            # of the armour follow helices.
            @test [length(strand.helices) for strand in core] == [0; fill(1, 36)]
            @test length(armour) == 40
            @test all(strand -> abs(centroid(strand.S)) ≈ 26.5e-3, armour)
            @test all(strand -> inv(last(only(strand.helices))) ≈ 2 * 10 * 26.5e-3, armour)
            @test all(strand -> strand.ℓ ≈ sqrt(1 + (π / 10)^2), armour)
            # The fill of each stranded part is the region after its contents.
            fills = ((38, 1:37), (84, 44:83))
            @test [regions(design)[index].tag for (index, contents) in fills] ==
                  [:core_fill, :armour_fill]
            @test area(regions(design)[38].shape) ≈ π * 10.5e-3^2 - metal
            @test [length(regions(design)[index].shape.holes)
                   for (index, contents) in fills] ==
                  [37, 40]
            for (index, contents) in fills
                @test regions(design)[index].shape.holes ==
                      [placed.shape for placed in regions(design)[contents]]
            end
        end
    end

    @testset "a terminal holds no terminal, and one name for two parts is two rows" begin
        wire = Solid(:core_metal, Circular(1.0e-3), copper)
        tube = Solid(:core_tube, offset(wire, 1.0e-3), copper)
        @test_throws "contains a colon" Terminal(Symbol("drain:core"), wire)
        @test_throws "the terminal :phase contains the terminal :inner" Terminal(:phase,
            Group(Terminal(:inner, wire), Terminal(:outer, tube)))
        # The layers of one conductor are the group of one terminal.
        nested = build(CableDesign, "nested", Terminal(:phase, Group(wire, tube)))
        @test [t.name => regions(t) for t in terminals(nested)] ==
              [:phase => regions(nested)[[1, 2]]]
        layer = Solid(:core_insulation, offset(wire, 1.0e-3), polymer)
        shared = build(CableDesign, "shared", Terminal(:core, wire), layer,
            Terminal(:core, Solid(:core_tube, offset(layer, 1.0e-3), copper)))
        @test [t.name => regions(t) for t in terminals(shared)] ==
              [:core => regions(shared)[[1]], :core => regions(shared)[[3]]]
    end

    @testset "the copies of a part lie at the placements of the pattern" begin
        linear = build(CableDesign, "linear_pair",
            Terminal(:pair,
                Stranded(:pair_fill, Circular(3.0e-3), air,
                    repeat(Solid(:pair_wires, Circular(1.0e-3), copper),
                        LinearPattern(2, 4.0e-3)))))
        @test [centroid(placed.shape) for placed in regions(linear)[1:2]] ==
              [-2.0e-3, 2.0e-3]
    end

    @testset "each copy of a part with terminals has terminals of its own" begin
        strands = helical.(
            repeat(Solid(:core_wires, Circular(0.5e-3), copper),
                CircularPattern(6; r = 1.0e-3)), LayRatio(12), 1.0e-3)
        conductor = Terminal(:core,
            Stranded(:core_fill, Circular(1.5e-3), air,
                [Solid(:core_centre, Circular(0.5e-3), copper); strands]))
        layer = Solid(:core_insulation, offset(conductor, 1.0e-3), polymer)
        core = Group(conductor, layer,
            Terminal(:screen, Solid(:core_screen, offset(layer, 0.5e-3), copper)))
        copies = repeat(core, CircularPattern(3; r = 3.5e-3))
        separate = build(CableDesign, "three_cores",
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer, copies))
        @test [t.name for t in terminals(separate)] == repeat([:core, :screen], 3)
        @test regions.(terminals(separate)) ==
              [regions(separate)[10k .+ own] for k in 0:2 for own in (1:8, 10:10)]
        # A copy is the core moved as a whole. The wires around its centre wire keep the
        # helix about the axis of their core.
        own = LineCableModels.DataModel.strands(conductor)
        @test [length(strand.helices) for strand in own] == [0; ones(Int, 6)]
        for (k, φ) in enumerate((0, 2π / 3, 4π / 3))
            member = only(separate.tree.parts).parts[k]
            moved = LineCableModels.DataModel.strands(first(member.parts))
            @test [(strand.ℓ, last.(strand.helices)) for strand in moved] ==
                  [(strand.ℓ, last.(strand.helices)) for strand in own]
            @test all(first(only(strand.helices)).at(0) == centroid(first(moved).S) &&
                      first(only(strand.helices)).r == 1.0e-3 for strand in moved[2:end])
            # The copy lies on the circle of the pattern, turned by its angle: its centre
            # wire at 3.5 mm, and its first wire 1 mm farther.
            centre, wire = regions(separate)[10k - 9], regions(separate)[10k - 8]
            @test centroid(centre.shape) ≈ 3.5e-3 * cis(φ) atol = 1.0e-15
            @test centroid(wire.shape) ≈ 4.5e-3 * cis(φ) atol = 1.0e-15
        end
        @test [regions(separate)[index].tag for index in (8, 18, 28, 31)] ==
              [:core_fill, :core_fill, :core_fill, :pipe_fill]
        fill = regions(separate)[31].shape
        @test length(fill.holes) == 3
        @test all(hole -> hole isa Circular, fill.holes)
        @test all(hole -> hole.r ≈ 3.0e-3, fill.holes)
        for (hole, angle) in zip(fill.holes, (0, 2π / 3, 4π / 3))
            @test hole.at.x ≈ 3.5e-3 * cos(angle)
            @test hole.at.y ≈ 3.5e-3 * sin(angle)
        end
        @test area(fill) ≈ π * 6.5e-3^2 - 3π * 3.0e-3^2
        @test [length(regions(separate)[index].shape.holes) for index in (8, 18, 28)] ==
              [7, 7, 7]
        # One terminal does not bond the cores: each core has its terminals.
        @test_throws "the terminal :phase contains the terminal :core" Terminal(:phase,
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer, copies))
    end

    @testset "a laid course of a composite part" begin
        wire = Terminal(:core, Solid(:wire, Circular(1.0e-3), copper))
        insulated = Group(wire, Solid(:wire_insulation, offset(wire, 0.5e-3), polymer))
        laid = helical.(repeat(insulated, CircularPattern(3; r = 6.0e-3)), LayRatio(12), 6.0e-3)
        design = build(CableDesign, "laid_cores",
            Enclosure(:cores_fill, Circular(7.5e-3), air, laid))
        @test [placed.tag for placed in regions(design)] ==
              [repeat([:wire, :wire_insulation], 3); :cores_fill]
        @test [t.name => regions(t) for t in terminals(design)] ==
              [:core => regions(design)[[1]], :core => regions(design)[[3]],
            :core => regions(design)[[5]]]
        # Each copy lies on the circle of the pattern, and follows the helix at its radius.
        @test all(isapprox(centroid(regions(design)[2k - 1].shape), 6.0e-3 * cis(φ);
                      atol = 1.0e-15)
        for (k, φ) in enumerate((0, 2π / 3, 4π / 3)))
        @test all(placed -> overlength(placed) ≈ sqrt(1 + (π / 12)^2), regions(design)[1:6])
        # The wire of a terminal and the layer around it follow one helix, about the axis of
        # the cable. The three conductors have it in common, and its field links them.
        @test all(placed -> placed.helices == [Circular(6.0e-3) => LayRatio(12.0)],
            regions(design)[1:6])
        data = CableData(design)
        @test all(tube.helices == [Circular(6.0e-3) => inv(pitch(LayRatio(12), 6.0e-3))]
        for tube in conductors(data))
        @test LineCableModels.DataModel.solenoid_correction(data) ≈ fill(1 / 24^2, 3, 3)
        @test isempty(last(regions(design)).helices) &&
              overlength(last(regions(design))) == 1
        @test length(last(regions(design)).shape.holes) == 3
    end

    @testset "a region stores each helix by its circle and its lay" begin
        r = 6.0e-3
        wire = Solid(:wire, Circular(1.0e-3, Placement(r, 0.0)), copper)
        for (lay, p, ℓ) in ((LayRatio(12), 2 * 12 * r, sqrt(1 + (π / 12)^2)),
            (Pitch(0.2), 0.2, sqrt(1 + (2π * r / 0.2)^2)),
            (LayAngle(0.1), 2π * r / tan(0.1), sec(0.1)))
            laid = helical(wire, lay, r)
            @test overlength(laid) ≈ ℓ rtol = 1.0e-14
            circle, own = only(laid.helices)
            @test circle == Circular(r) && own == map(float, lay)
            @test pitch(own, circle.r) ≈ p rtol = 1.0e-14
            @test (laid.tag, laid.shape, laid.material) ==
                  (wire.tag, wire.shape, wire.material)
            # A left-hand helix has the length of the right-hand one, and its turns are negative.
            left = helical(wire, lay, r; dir = -1)
            @test left.helices == [circle => -own] && overlength(left) == overlength(laid)
            @test pitch(-own, circle.r) == -pitch(own, circle.r)
            @test helical(wire, lay, r; axis = 2r).helices ==
                  [Circular(r, Placement(2r, 0.0)) => own]
            # A second helix multiplies the overlength and follows the first.
            twice = helical(laid, Pitch(0.5), r; dir = -1)
            @test overlength(twice) ≈ ℓ * sqrt(1 + (2π * r / 0.5)^2) rtol = 1.0e-14
            @test twice.helices == [circle => own, circle => -Pitch(0.5)]
            # A placement moves the region with the circle of its helix, and keeps the lay.
            moved = LineCableModels.resolve(Placement(1.0e-3, 0.0), laid)
            @test moved.helices == [Circular(r, Placement(1.0e-3, 0.0)) => own]
            # The compiler knows the type of each region, straight or laid, from its arguments.
            @test (@inferred Solid(:wire, wire.shape, copper)) == wire
            @test (@inferred helical(wire, lay, r)) == laid
            @test (@inferred LineCableModels.resolve(Placement(1.0e-3, 0.0), laid)) == moved
        end
        @test_throws DomainError helical(wire, LayRatio(12), r; dir = 2)
        @testset "the radius $bad m" for bad in (-r, Inf, NaN)
            @test_throws DomainError helical(wire, LayRatio(12), bad)
        end
        # A tube about the axis stands for a laid layer: it has the overlength and the
        # pitch of the helix at the radius given, here its mean radius.
        tape = helical(Solid(:tape, Tubular(5.0e-3, 5.2e-3), copper), LayRatio(10),
            5.1e-3)
        @test overlength(tape) ≈ sqrt(1 + (π / 10)^2) rtol = 1.0e-14
        @test tape.helices == [Circular(5.1e-3) => LayRatio(10.0)]
        # At the radius zero the path is straight.
        centre = Solid(:wire, Circular(1.0e-3), copper)
        @test helical(centre, LayRatio(12), 0.0) == centre
        # The wires of a bare strand follow one helix, at the radius given.
        pair = helical(
            [Solid(:wire, Circular(1.0e-3, Placement(r + x, 0.0)), copper)
             for x in (-1.0e-3, 1.0e-3)], Pitch(0.2), r)
        @test all(part -> overlength(part) ≈ sqrt(1 + (2π * r / 0.2)^2), pair)
        @test all(part -> part.helices == [Circular(r) => Pitch(0.2)], pair)
        # The regions of a member follow one helix, at the radius given: a duct at 6 mm,
        # with its wire nearer to the axis.
        duct = helical(
            Enclosure(:duct, Circular(1.5e-3, Placement(r, 0.0)), air,
                [Terminal(:core,
                    Solid(:wire, Circular(0.5e-3, Placement(5.3e-3, 0.0)), copper))]),
            Pitch(0.2), r)
        @test overlength(duct.fill) ≈ sqrt(1 + (2π * r / 0.2)^2) rtol = 1.0e-14
        @test duct.fill.helices == only(duct.parts).part.helices ==
              [Circular(r) => Pitch(0.2)]
    end

    @testset "a copy follows the helices of its part about its own axis" begin
        circle = Circular(0.5e-3)
        twisted = Solid(:wire, Circular(1.0e-3), copper, [circle => Pitch(0.25)])
        @test repeat(twisted, CircularPattern(1; r = 0.0)) == [twisted]
        for part in repeat(twisted, CircularPattern(3; r = 5.0e-3))
            @test part.helices == [Circular(circle.r, part.shape.at) => Pitch(0.25)]
        end
        # A bare strand is copied as one member, each of its wires moved with it.
        strand = [twisted; repeat(twisted, CircularPattern(6; r = 2.0e-3))]
        ring = repeat(strand, CircularPattern(3; r = 3.0e-3 / sin(π / 3)))
        @test length.(ring) == [7, 7, 7]
        @test [centroid(first(member).shape) for member in ring] ≈
              3.0e-3 / sin(π / 3) .* cis.((0:2) .* (2π / 3))
        for member in ring, (part, own) in zip(member, strand)

            @test last.(part.helices) == last.(own.helices)
            @test first(only(part.helices)).r == circle.r
        end
        @test_throws LineCableModels.DataModel.OverlapError repeat(
            strand, CircularPattern(3; r = 3.4e-3))
    end

    @testset "a fill takes the outlines of its outermost contents" begin
        metal = Terminal(:core, Solid(:core_metal, Circular(1.0e-3), copper))
        inner = Solid(:core_inner, offset(metal, 1.0e-3), polymer)
        outer = Solid(:core_outer, offset(inner, 0.5e-3), polymer)
        design = build(CableDesign, "layers",
            Enclosure(:core_fill, Circular(5.0e-3), polymer, [Group(metal, inner, outer)]))
        fill = last(regions(design)).shape
        @test length(fill.holes) == 1
        hole = only(fill.holes)
        @test hole isa Circular
        @test hole.r ≈ 2.5e-3
        @test centroid(hole) == 0.0
        @test area(fill) ≈ π * (5.0e-3^2 - 2.5e-3^2)

        hollow = Stranded(:core_fill, Circular(5.0e-3), polymer,
            [Solid(:core_tube, Tubular(1.0e-3, 2.0e-3), polymer)])
        @test_throws DomainError build(CableDesign, "hollow", hollow)
        @test_throws "a gap or an overlap" build(CableDesign, "hollow", hollow)
    end

    @testset "the checks of a design" begin
        wire = Solid(:core_metal, Circular(1.5e-3), copper)
        course = repeat(wire, CircularPattern(6; r = 3.0e-3))
        # The test reads the message, since before febdd46c8 the line that writes it failed.
        # Someone who forgot a `Terminal` saw an error of `===`. That is an `ArgumentError` too,
        # so a test of the type alone passed.
        @test_throws "the conductive regions [:core_metal] of the cable loose" build(
            CableDesign, "loose", wire)
        @test_throws DomainError build(CableDesign, "gap", Terminal(:core, wire),
            Solid(:core_insulation, Tubular(2.0e-3, 3.0e-3), polymer))
        @test_throws DomainError build(CableDesign, "overlap",
            Terminal(:core,
                Group(Solid(:core_centre, Circular(2.0e-3), copper), course...)))
        # Seven such wires do not fit on the circle of six.
        @test_throws LineCableModels.DataModel.OverlapError repeat(
            wire, CircularPattern(7; r = 3.0e-3))
        # A region of a stranded part lies within its container.
        @test_throws "a region inside :core_fill must lie within its container" Stranded(
            :core_fill, Circular(4.0e-3), air,
            [Solid(:core_bar, Rectangular(9.0e-3, 1.0e-3), copper)])
        # An enclosure contains the terminals of the parts inside it. A conductive region beside
        # them lies outside every terminal.
        inside = build(CableDesign, "inside",
            Enclosure(:core_fill, Circular(4.0e-3), air, [Terminal(:core, wire)]))
        @test [t.name => regions(t) for t in terminals(inside)] ==
              [:core => regions(inside)[[1]]]
        @test_throws "the conductive regions [:earth] of the cable beside" build(
            CableDesign, "beside",
            Enclosure(:core_fill, Circular(8.0e-3), air,
                [Terminal(:core, wire),
                    Solid(:earth, Circular(1.0e-3, Placement(5.0e-3, 0.0)), copper)]))
        # An annulus of a group lies around the part inside it.
        @test_throws "an annulus of a group lies around the part inside it" build(
            CableDesign, "off_center", Terminal(:core, wire),
            Solid(:core_insulation, Tubular(1.5e-3, 3.0e-3, Placement(0.5e-3, 0.0)),
                polymer))
        # A terminal contains metal, and no dielectric layer of a group.
        layer = Solid(:core_insulation, offset(wire, 1.0e-3), polymer)
        @test_throws "the terminal :screen does not contain a conductive region" Terminal(
            :screen, Solid(:screen, offset(layer, 1.0e-3), polymer))
        @test_throws "the terminal :core contains a dielectric part of its group" Terminal(
            :core, Group(wire, layer))
    end

    @testset "a group and a design refuse no parts" begin
        none = LineCableModels.DataModel.AbstractCablePart{Float64}[]
        @test_throws "Group.parts must hold at least one part" Group()
        @test_throws "Group.parts must hold at least one part" build(CableDesign, "none")
        @test_throws MethodError Group(none)
    end

    @testset "mixed inputs" begin
        metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        design = build(CableDesign, "mixed", metal,
            Solid(:core_insulation, offset(metal, 1.0e-3), polymer))
        @test eltype(design) === Float64
        @test all(placed -> eltype(placed.shape) === Float64, regions(design))
        measured = Terminal(:core,
            Solid(:core_metal, Circular(measurement(0.0425, 1.0e-4)), copper))
        uncertain = build(CableDesign, "mixed_uncertain", measured,
            Solid(:core_insulation, offset(measured, 1.0e-3), polymer))
        @test eltype(uncertain) === Measurement{Float64}
        filled = build(CableDesign, "filled",
            Terminal(:core,
                Stranded(:core_fill, Circular(5.0e-3), polymer,
                    [Solid(:core_metal, Circular(1.5e-3),
                        Material(:conductor; electric = (; rho = 1.7241e-8)))])))
        fill = last(regions(filled)).shape
        mapped = map(identity, fill)
        @test eltype(only(fill.holes)) === Float64
        @test mapped.outer.r == fill.outer.r
        @test [(hole.r, hole.at.x, hole.at.y, hole.at.φ) for hole in mapped.holes] ==
              [(hole.r, hole.at.x, hole.at.y, hole.at.φ) for hole in fill.holes]
        problem = LineParametersProblem(
            build(CableSystem, [design, design],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = "mixed"),
            homogeneous(electric = (; rho = 100)); frequencies = [50.0])
        result = compute(problem, CoaxialFormulation())
        @test result isa LineParameters
    end

    @testset "a cable declared in BigFloat takes π in BigFloat" begin
        xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
        for (r, t) in ((big"10.0e-3", 8.0e-3), (10.0e-3, big"8.0e-3"),
            (big"10.0e-3", big"8.0e-3"))
            metal = Terminal(:core, Solid(:core_metal, Circular(r), copper))
            design = build(CableDesign, "insulated_wire", metal,
                Solid(:core_insulation, offset(metal, t), xlpe))
            @test eltype(design) === BigFloat
            @test r_ex(boundary(design)) == big(r) + big(t)
        end
        # The wires of 1.5 mm on a circle of 3 mm touch. Their centers divide the full turn
        # of BigFloat.
        course = build(CableDesign, "course",
            Terminal(:core,
                Stranded(:core_fill, Circular(big"4.5e-3"), air,
                    [Solid(:core_centre, Circular(big"1.5e-3"), copper);
                     repeat(Solid(:core_strands, Circular(big"1.5e-3"), copper),
                         CircularPattern(6; r = big"3.0e-3"))])))
        @test all(zip(regions(course)[2:7], 0:5)) do (placed, k)
            abs(centroid(placed.shape) - big"3.0e-3" * cis(k * 2big(π) / 6)) <= 1.0e-75
        end
        # The sector of `one_insulated_sector`. The parallel of a convex outline of perimeter
        # P at the distance s encloses the area P s + π s² more, by Steiner's formula.
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        designs = map((identity, big)) do f
            t = f(1.1e-3)
            sector = SectorShaped(
                0, f(10.24e-3), deg2rad(f(119.0)), t / sind(f(60)), f(1.02e-3),
                Placement(0, 0))
            metal = Terminal(:core, Solid(:core, sector, aluminum))
            layer = Solid(:core_insulation, offset(metal, t), pvc)
            return build(CableDesign, "insulated_sector", metal, layer,
                Solid(:jacket, offset(layer, f(3.0e-3)), pvc))
        end
        single = last(designs)
        P = perimeter(regions(single)[1].shape)
        steiner = d -> P * d + π * d^2
        t = big(1.1e-3)
        s = t + big(3.0e-3)
        @test area(regions(single)[2].shape) ≈ steiner(t) rtol = 1.0e-70
        @test area(regions(single)[3].shape) ≈ steiner(s) - steiner(t) rtol = 1.0e-70
        # The data in Float64 round the same numbers.
        rounded, exact = CableData.(designs)
        @test all(isapprox(Float64(getfield(b, name)), getfield(a, name); rtol = 1.0e-14)
        for (a, b) in zip([conductors(rounded); dielectrics(rounded)],
            [conductors(exact); dielectrics(exact)])
        for name in (:r_in, :r_ex))
    end

    @testset "each stage returns a type that the compiler knows" begin
        core = Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))
        layer = Solid(:core_insulation, offset(core, 1.0e-3), polymer)
        design = @inferred build(CableDesign, "known", core, layer)
        @test design isa CableDesign{Float64}
        measured = Terminal(:core,
            Solid(:core_metal, Circular(measurement(0.0425, 1.0e-4)), copper))
        @test (@inferred build(CableDesign, "known_uncertain", measured,
            Solid(:core_insulation, offset(measured, 1.0e-3), polymer))) isa
              CableDesign{Measurement{Float64}}
        cores = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
            member = Terminal(name,
                Solid(name, Circular(19.5e-3, Placement(2 * 28.0e-3 / sqrt(3), 0.0)),
                    copper))
            return LineCableModels.resolve(Placement(0.0, 0.0, θ),
                Group(member, Solid(:insulation, offset(member, 8.5e-3), polymer)))
        end
        filler = Enclosure(:filler, Circular(62.0e-3), polymer, collect(cores))
        @test (@inferred build(CableDesign, "known_cores", filler,
            Solid(:jacket, offset(filler, 5.0e-3), polymer))) isa CableDesign{Float64}
        @test (@inferred CableData(design)) isa CableData{Float64}
        system = @inferred build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1]], id = "known")
        @test system isa CableSystem{Float64}
        problem = @inferred LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0)); frequencies = [50.0])
        @test (@inferred compute(problem, CoaxialFormulation())) isa LineParameters
    end
    # A shape owes its contour, its placement by `resolve` and its `map`. Its measures, its
    # outline, the layer on it and its inclusion in a container and as a container follow.
    @testset "a shape that gives its contour is a part of a design" begin
        s = Stadium(4.0e-3, 1.0e-3, Placement(0.0, 0.0, 0.0))
        @test area(s) ≈ 8.0e-6 + π * 1.0e-6 rtol = 1e-14
        @test perimeter(s) ≈ 8.0e-3 + 2π * 1.0e-3 rtol = 1e-14
        @test abs(centroid(s)) <= 1e-15 * far(s)
        @test far(s) ≈ 3.0e-3 rtol = 1e-14
        @test LineCableModels.DataModel.boundary(s) === s
        within(shape) = build(CableDesign, "within",
            Enclosure(:container, Circular(5.0e-3), air,
                [LineCableModels.resolve(Placement(0.0, 0.0),
                    Terminal(:core, Solid(:core, shape, copper)))]))
        drawn = LineCableModels.DataModel.ArcPolygon(
            only(LineCableModels.BaseGeometry.Contour(s).paths))
        @test tubes(CableData(within(s))) == tubes(CableData(within(drawn)))
        holds(wire) = build(CableDesign, "holds",
            Enclosure(:container, s, air,
                [LineCableModels.resolve(Placement(0.0, 0.0),
                    Terminal(:core, Solid(:core, wire, copper)))]))
        @test CableData(holds(Circular(0.5e-3))) isa CableData{Float64}
        @test_throws DomainError holds(Circular(0.5e-3, Placement(0.0, 0.8e-3)))
        core = Terminal(:core, Solid(:core, s, copper))
        layered = build(CableDesign, "layered", core,
            Solid(:insulation, offset(core, 1.0e-3), polymer))
        @test CableData(layered) isa CableData{Float64}
    end
    @testset "rectangular polygonal and elliptical containers" begin
        pentagon = Polygonal([
            (0.0, 0.0), (0.04, 0.0), (0.05, 0.03), (0.02, 0.05), (-0.01, 0.03)])
        for (container, inside, crossing) in (
            (Rectangular(20e-3, 10e-3), Circular(1.0e-3),
                Circular(1.0e-3, Placement(0, 4.5e-3))),
            (pentagon, Circular(1.0e-3, Placement(0.02, 0.02)),
                Circular(1.0e-3, Placement(0.02, 0.5e-3))),
            (Elliptic(30e-3, 20e-3), Circular(9.9e-3, Placement(0, 10e-3)),
                Circular(10.1e-3, Placement(0, 10e-3))))
            design = build(CableDesign, "container",
                Enclosure(:container, container, air,
                    [Terminal(:core, Solid(:core, inside, copper))]))
            @test regions(only(terminals(design))) == regions(design)[[1]]
            @test_throws DomainError Enclosure(:container, container, air,
                [Terminal(:core, Solid(:core, crossing, copper))])
        end
        sector = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3),
            1.5e-3, Placement(0, 0))
        for wire in (Circular(1.0e-3, Placement(5.0e-3, 0)),
            Circular(1.0e-3,
                Placement(5.0e-3,
                    (5.0e-3 - 1.0e-3 / sin(π / 3)) * tan(π / 3) -
                    (1.0e-3 + 0.5e-9) / cos(π / 3))))
            design = build(CableDesign, "sector_container",
                Enclosure(:container, sector, air,
                    [Terminal(:core, Solid(:core, wire, copper))]))
            @test regions(only(terminals(design))) == regions(design)[[1]]
        end
        @test_throws DomainError Enclosure(:container, sector, air,
            [Terminal(:core,
                Solid(:core, Circular(1.0e-3, Placement(5.0e-3, 5.5e-3)), copper))])
    end

    @testset "a stranded part in a fill is one hole, and a tape beside wires another" begin
        sector = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3),
            1.5e-3, Placement(0, 0))
        design = build(CableDesign, "nested_sector",
            Terminal(:core,
                Stranded(:outer, Circular(12.0e-3), air,
                    [Stranded(:wedge, sector, air,
                        [Solid(:wire, Circular(1.0e-3, Placement(5.0e-3, 0)), copper)])])))
        fill = last(regions(design)).shape
        @test length(fill.holes) == 1
        @test only(fill.holes) == sector
        # Eight wires lie on the part inside them, and one strip on the circle around the
        # wires.
        inner = Solid(:inner, Circular(5.0e-3), air)
        wire, bar = Circular(1.0e-3), Rectangular(3.0e-3, 0.1e-3)
        course = repeat(Solid(:wire, wire, copper),
            CircularPattern(8, boundary(inner), wire))
        bent = repeat(Solid(:tape, bar, copper),
            CircularPattern(1, Circular(far(first(course).shape)), bar))
        design = build(CableDesign, "wires_and_tape", inner,
            Terminal(:core, Stranded(:fill, offset(inner, 2.2e-3), air, [course; bent])))
        fill = last(regions(design)).shape
        @test length(fill.holes) == 9
    end

    @testset "a one-row duct bank" begin
        concrete = Material(:insulator; electric = (; rho = Inf, eps_r = 9))
        hole = Enclosure(:hole, Circular(0.05), air,
            [Terminal(:core, Solid(:core, Circular(0.01), copper))])
        design = build(CableDesign, "bank",
            Enclosure(:bank, Rectangular(0.3, 0.2), concrete,
                repeat(hole, LinearPattern(2, 0.12))))
        @test [region.tag for region in regions(design)] ==
              [:core, :hole, :core, :hole, :bank]
        @test [centroid(region.shape) for region in regions(design)] ≈
              [-0.06, -0.06, 0.06, 0.06, 0.0] rtol = 1e-12
        @test [area(region.shape) for region in regions(design)] ≈
              [π * 0.01^2, π * (0.05^2 - 0.01^2), π * 0.01^2,
            π * (0.05^2 - 0.01^2), 0.06 - 2π * 0.05^2] rtol = 1e-12
        @test [length(regions(design)[index].shape.holes) for index in (2, 4, 5)] ==
              [1, 1, 2]
        @test [t.name => regions(t) for t in terminals(design)] ==
              [:core => regions(design)[[1]], :core => regions(design)[[3]]]
    end

    @testset "stranded wires inside an ellipse" begin
        design = build(CableDesign, "elliptical_stranded",
            Terminal(:core,
                stranded(copper; shape = Circular(1.0e-3),
                    n = (1, 6), lay = LayRatio(12), boundary = Elliptic(4.0e-3, 3.0e-3))))
        @test regions(only(terminals(design))) == regions(design)
        # The round wires cross a narrower ellipse. With a compaction, they are pressed
        # into it, and each keeps its area.
        narrow = Elliptic(4.0e-3, 2.5e-3)
        pressed = build(CableDesign, "pressed_stranded",
            Terminal(:core,
                stranded(copper; shape = Circular(1.0e-3),
                    n = (1, 6), lay = LayRatio(12), boundary = narrow,
                    packing = PowerDiagram())))
        @test regions(only(terminals(pressed))) == regions(pressed)
        @test all(placed -> placed.shape ⊆ narrow, regions(pressed)[1:7])
        @test all(placed -> isapprox(area(placed.shape), π * 1.0e-6; rtol = 1e-7),
            regions(pressed)[1:7])
    end
    @testset "an elliptical duct with its wall builds" begin
        air = Material(:insulator; electric = (; rho = Inf))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 3))
        pipe = Enclosure(:duct, Elliptic(30e-3, 20e-3), air,
            [Terminal(:core, Solid(:core, Circular(0.01), copper))])
        design = build(CableDesign, "duct_wall", pipe,
            Solid(:wall, offset(pipe, 3e-3), pvc))
        wall = last(regions(design)).shape
        @test wall isa LineCableModels.PerforatedShape
        @test area(wall) ≈ 0.12 * 1.3221199657742158 * 3e-3 + π * 3e-3^2 rtol = 1e-12
        @test area(boundary(design)) ≈ area(boundary(wall)) rtol = 1e-12
        @test area(boundary(design)) ≈
              π * 30e-3 * 20e-3 +
              0.12 * 1.3221199657742158 * 3e-3 + π * 3e-3^2 rtol = 1e-12
    end

    @testset "a duct bank of unequal ducts in two rows" begin
        concrete = Material(:insulator; electric = (; rho = Inf, eps_r = 9))
        wire = Terminal(:core, Solid(:core, Circular(0.01), copper))
        design = build(CableDesign, "bank",
            Enclosure(:bank, Rectangular(0.3, 0.3), concrete,
                [
                    LineCableModels.resolve(Placement(-0.07, -0.07),
                        Enclosure(:hole, Circular(0.05), air, [wire])),
                    LineCableModels.resolve(Placement(0.07, 0.07),
                        Enclosure(:hole, Circular(0.04), air, [wire]))]))
        @test [region.tag for region in regions(design)] ==
              [:core, :hole, :core, :hole, :bank]
        @test [centroid(region.shape) for region in regions(design)[1:4]] ≈
              [-0.07 - 0.07im, -0.07 - 0.07im, 0.07 + 0.07im, 0.07 + 0.07im] rtol = 1e-12
        @test [area(region.shape) for region in regions(design)] ≈
              [π * 0.01^2, π * (0.05^2 - 0.01^2), π * 0.01^2, π * (0.04^2 - 0.01^2),
            0.09 - π * 0.05^2 - π * 0.04^2] rtol = 1e-12
        # Each duct of the tree lies at its place, with the wire inside it.
        @test [(part.fill.shape.outer.at.x, part.fill.shape.outer.at.y)
               for part in only(design.tree.parts).parts] ==
              [(-0.07, -0.07), (0.07, 0.07)]
        @test [length(regions(design)[index].shape.holes) for index in (2, 4, 5)] ==
              [1, 1, 2]
        @test [t.name => regions(t) for t in terminals(design)] ==
              [:core => regions(design)[[1]], :core => regions(design)[[3]]]
    end

    @testset "the parts of a design are one group" begin
        wire = Terminal(:core, Solid(:core, Circular(2.0e-3), copper))
        layer = Solid(:insulation, offset(wire, 1.0e-3), polymer)
        # The parts of a design are its one group, named in the declaration or not.
        design = build(CableDesign, "cable", wire, layer)
        @test design.tree isa Group
        @test [nameof(typeof(part)) for part in design.tree.parts] ==
              [:Terminal, :Solid]
        @test build(CableDesign, "cable", Group(wire, layer)).tree == design.tree
        # A cable that lies apart inside an enclosure is a group among its parts, and the
        # parts around the enclosure continue the group of the design.
        filler = Enclosure(:fill, Circular(10.0e-3), air,
            [LineCableModels.resolve(Placement(-4.0e-3, 0.0), Group(wire, layer)),
                LineCableModels.resolve(Placement(4.0e-3, 0.0), Group(wire, layer))])
        apart = build(CableDesign, "pipe", filler,
            Terminal(:pipe, Solid(:pipe, offset(filler, 1.0e-3), copper)))
        @test [nameof(typeof(part)) for part in first(apart.tree.parts).parts] ==
              [:Group, :Group]
        @test [t.name => regions(t) for t in terminals(apart)] ==
              [:core => regions(apart)[[1]], :core => regions(apart)[[3]],
            :pipe => regions(apart)[[6]]]
        @test CableData(apart) isa CableData{Float64}
    end

    # The sector cores touch along their sides, each in its frame at its centroid. A core
    # rotated by 0.02 rad about the center enters its neighbour.
    @testset "the parts in one fill lie apart" begin
        sector = SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = real(centroid(sector))
        core = SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        for (angles, apart) in
            (((0, 2π / 3, 4π / 3), true), ((0, 2π / 3 - 0.02, 4π / 3), false))
            cores = map(angles, (:phase_a, :phase_b, :phase_c)) do φ, name
                metal = Terminal(name, Solid(:core, core, copper))
                return LineCableModels.resolve(Placement(c * cos(φ), c * sin(φ), φ),
                    Group(metal, Solid(:insulation, offset(metal, 1.0e-3), polymer)))
            end
            if apart
                filler = Enclosure(:fill, Circular(11.0e-3), air, collect(cores))
                design = build(CableDesign, "three_sector_cores", filler,
                    Solid(:jacket, offset(filler, 3.0e-3), polymer))
                @test length(terminals(design)) == 3
            else
                @test_throws DomainError Enclosure(:fill, Circular(11.0e-3), air, collect(cores))
                @test_throws "a part inside :fill must not overlap another part" Enclosure(
                    :fill, Circular(11.0e-3), air, collect(cores))
            end
        end
        # Two wires that share an area are refused as they are declared. The packing of
        # the wires in the container moves them apart.
        wires = [Solid(:wire, Circular(2.0e-3, Placement(x, 0.0)), copper)
                 for x in (-1.0e-3, 1.0e-3)]
        @test_throws "a part inside :fill must not overlap another part" Stranded(
            :fill, Circular(5.0e-3), air, wires)
        packed = Stranded(:fill, Circular(5.0e-3), air, Circular, wires)
        @test abs(-(centroid.(getproperty.(packed.parts, :shape))...)) >= 4.0e-3
        # So are strips, which are not round. Strips that touch, on one circle or on two,
        # do not overlap.
        strip = Solid(:strip, Rectangular(4.0e-3, 1.0e-3), copper)
        course(n, r, φ) = repeat(strip, CircularPattern(n; r, start_angle = φ))
        screen(strips) = Stranded(:screen, Tubular(10.0e-3, 12.0e-3), air, strips)
        for φ in (0.0, 0.1)
            @test_throws "a part inside :screen must not overlap another part" screen(
                [course(6, 10.5e-3, 0.0); course(6, 10.5e-3, φ)])
        end
        for strips in ([course(6, 10.5e-3, 0.0); course(6, 10.5e-3, π / 6)],
            [course(6, 10.5e-3, 0.0); course(6, 11.5e-3, 0.1)],
            repeat(Solid(:strip, Rectangular(2π * 10.5e-3 / 12, 1.0e-3), copper),
                CircularPattern(12; r = 10.5e-3)))
            @test length(screen(strips).parts) == 12
        end
    end

    @testset "equal parts built apart are equal and have one hash" begin
        strands() = helical.(
            repeat(Solid(:strand, Circular(1.0e-3), copper),
                CircularPattern(6; r = 3.0e-3)), LayRatio(12), 3.0e-3)
        conductor() = Terminal(:core,
            Stranded(:core_fill, Circular(4.0e-3), polymer,
                [Solid(:center, Circular(1.0e-3), copper); strands()]))
        cable() = Group(conductor(),
            Solid(:insulation, offset(conductor(), 2.0e-3), polymer))
        pipe() = Enclosure(:filler, Circular(20.0e-3), polymer,
            [LineCableModels.resolve(Placement(8.0e-3, 0.0), cable()),
                LineCableModels.resolve(Placement(-8.0e-3, 0.0), cable())])
        # The wires of a laid course, their strand, a terminal, a group, placed parts, an
        # enclosure of cables and the copies of a composite part.
        nodes() = (strands(), conductor().part, conductor(), cable(), pipe().parts, pipe(),
            repeat(cable(), CircularPattern(1; r = 8.0e-3)))
        for (a, b) in zip(nodes(), nodes())
            @test a == b
            @test hash(a) == hash(b)
        end
        straight_wire = Solid(:a, Circular(1.0e-3), copper)
        @test Stranded(:fill, Circular(4.0e-3), polymer, [straight_wire]) !=
              Stranded(:fill, Circular(4.0e-3), polymer, [Solid(:b, Circular(1.0e-3), copper)])
        # A stranded part and an enclosure of the same parts differ.
        @test Stranded(:fill, Circular(4.0e-3), polymer, [straight_wire]) !=
              Enclosure(:fill, Circular(4.0e-3), polymer, [straight_wire])
        # A region on a helix differs from the straight region of its cross-section.
        straight = Solid(:strand, Circular(1.0e-3, Placement(3.0e-3, 0.0)), copper)
        @test first(strands()) != straight
        @test helical(straight, LayRatio(12), 3.0e-3) == first(strands())
        # In the trees of designs, a fill has the outlines of its contents as holes, and the
        # insulation of a bar has the arcs of its outline.
        bar() = Terminal(:core, Solid(:bar, Rectangular(10.0e-3, 5.0e-3), copper))
        trees() = (
            build(CableDesign, "pair", pipe(),
                Solid(:jacket, offset(pipe(), 1.0e-3), polymer)).tree,
            build(CableDesign, "bar", bar(),
                Solid(:insulation, offset(bar(), 1.0e-3), polymer)).tree,
            Solid(:wedge, Polygonal([(0.0, 0.0), (1.0e-3, 0.0), (0.0, 1.0e-3)]), copper))
        for (a, b) in zip(trees(), trees())
            @test a == b
            @test hash(a) == hash(b)
        end
        # Every thing that holds numbers, in a number type whose equal numbers are not one
        # object.
        design = build(CableDesign, "wire",
            Terminal(:wire, Solid(:wire, Circular(2.0e-3), copper)))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:wire => 1], [:wire => 2]], id = "pair")
        outline = SectorShaped(
            0, 10.0e-3, 2π / 3, 2.0e-3 / sqrt(3), 1.5e-3, Placement(0, 0))
        things = (Placement(1.0, 2.0, 0.5), copper, LayRatio(12), Pitch(0.4),
            LayAngle(0.3), CircularPattern(6; r = 3.0e-3), Circular(1.0e-3),
            Tubular(1.0e-3, 2.0e-3), Rectangular(3.0e-3, 2.0e-3), Elliptic(3.0e-3, 2.0e-3),
            outline, offset(outline, 1.0e-3),
            conductor(), cable(), pipe(), trees()..., design, system, CableData(design),
            EarthModel((EarthLayer(electric = (; rho = Inf)),
                EarthLayer(electric = (; rho = 100.0, eps_r = 10.0)))))
        for thing in things
            a, b = map(BigFloat, thing), map(BigFloat, thing)
            @test a == b
            @test hash(a) == hash(b)
            @test map(x -> 2x, a) != b
        end
        # `0.0` and `-0.0` are equal, and their hashes differ. So it is with the placements
        # that hold them, which `isequal` tells apart as `hash` does.
        @test Placement(0.0, 1.0) == Placement(-0.0, 1.0)
        @test !isequal(Placement(0.0, 1.0), Placement(-0.0, 1.0))
        contour() = LineCableModels.BaseGeometry.Contour(map(BigFloat, outline))
        @test contour() == contour()
        @test hash(contour()) == hash(contour())
    end
    @testset "map of a design maps its regions and the parts of its collections" begin
        wire = Terminal(:core, Solid(:core, Circular(1.0e-3), copper))
        core = Group(wire, Solid(:insulation, offset(wire, 0.5e-3), polymer))
        filler = Enclosure(:filler, Circular(6.5e-3), polymer,
            [LineCableModels.resolve(Placement(3.5e-3 * cos(θ), 3.5e-3 * sin(θ)), core)
             for θ in (0.0, 2π / 3, 4π / 3)])
        pipe = build(CableDesign, "pipe", filler,
            Terminal(:pipe, Solid(:pipe, offset(filler, 0.5e-3), copper)))
        mapped = map(float, pipe)
        @test mapped.tree == pipe.tree
        @test [placed.shape for placed in regions(mapped)] ==
              [placed.shape for placed in regions(pipe)]
        @test terminals(mapped) == terminals(pipe)
        # A measured radius maps to its nominal value in each part of the enclosure.
        rod = Terminal(:core, Solid(:core, Circular(measurement(1.0e-3, 1.0e-5)), copper))
        measured = Group(rod, Solid(:insulation, offset(rod, 0.5e-3), polymer))
        around = Enclosure(:filler, Circular(6.5e-3), polymer,
            [LineCableModels.resolve(Placement(3.5e-3 * cos(θ), 3.5e-3 * sin(θ)), measured)
             for θ in (0.0, 2π / 3, 4π / 3)])
        uncertain = build(CableDesign, "pipe", around,
            Terminal(:pipe, Solid(:pipe, offset(around, 0.5e-3), copper)))
        plain = map(x -> Float64(LineCableModels.nominal(x)), uncertain)
        @test eltype(plain) === Float64
        @test [placed.shape for placed in regions(plain)] ==
              [placed.shape for placed in regions(pipe)]
        # The five wires of a ring touch. Their fit is checked when the ring is made, and
        # the wires mapped to BigFloat are read as they are.
        strand = Circular(1.0e-3)
        ring = build(CableDesign, "ring",
            Terminal(:core,
                Stranded(:core_fill, Circular(6.0e-3), air,
                    repeat(Solid(:core_wires, strand, copper),
                        CircularPattern(5, strand)))))
        @test CableData(map(BigFloat, ring)) isa CableData{BigFloat}
    end

    @testset "a design and a part print as a tree" begin
        semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
        steel = Material(:conductor;
            electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        # The coaxial cable of the references has a core of 37 wires, a sheath and an armour
        # of 40 wires. The wires of a course print as one line, their count before the line
        # of the first: its overlength and its turns per unit length follow its material.
        courses = [helical.(
                       repeat(
                           Solid(Symbol(:core_strands_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        core = Terminal(:core,
            Stranded(:core_fill, Circular(10.5e-3), air,
                [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
        semicon_inner = Solid(:core_semicon_inner, offset(core, 1.0e-3), semicon)
        main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
        semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
        metallic = Terminal(:sheath,
            Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
        under = Solid(:sheath_bedding, offset(metallic, 3.0e-3), polymer)
        armour_wires = helical.(
            repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                CircularPattern(40; r = 26.5e-3)), LayRatio(10), 26.5e-3)
        armour = Terminal(:armour,
            Stranded(:armour_fill, offset(under, 4.0e-3), air, armour_wires))
        coaxial = build(CableDesign, "coaxial", core, semicon_inner, main, semicon_outer,
            metallic, under, armour,
            Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
        @test sprint(show, MIME"text/plain"(), coaxial) ==
              """
              CableDesign "coaxial"
              ├─ Terminal :core
              │  └─ Stranded  :core_fill  Circular(0.0105) with 37 holes  insulator, εr = 1.0
              │     ├─ Solid  :core_centre  Circular(0.0015)  conductor, ρ = 1.7241e-8, μr = 1.0
              │     ├─ 6 × Solid  :core_strands_1  Circular(0.0015) at (0.003, 0.0)  conductor, ρ = 1.7241e-8, μr = 1.0, ℓ = 1.0337, N = 13.8889
              │     ├─ 12 × Solid  :core_strands_2  Circular(0.0015) at (0.006, 0.0)  conductor, ρ = 1.7241e-8, μr = 1.0, ℓ = 1.0337, N = 6.94444
              │     └─ 18 × Solid  :core_strands_3  Circular(0.0015) at (0.009, 0.0)  conductor, ρ = 1.7241e-8, μr = 1.0, ℓ = 1.0337, N = 4.62963
              ├─ Solid  :core_semicon_inner  Tubular(0.0105, 0.0115)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Solid  :core_insulation  Tubular(0.0115, 0.0195)  insulator, εr = 2.3
              ├─ Solid  :core_semicon_outer  Tubular(0.0195, 0.0205)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Terminal :sheath
              │  └─ Solid  :sheath_copper  Tubular(0.0205, 0.0215)  conductor, ρ = 1.7241e-8, μr = 1.0
              ├─ Solid  :sheath_bedding  Tubular(0.0215, 0.0245)  insulator, εr = 2.3
              ├─ Terminal :armour
              │  └─ Stranded  :armour_fill  Tubular(0.0245, 0.0285) with 40 holes  insulator, εr = 1.0
              │     └─ 40 × Solid  :armour_wires  Circular(0.002) at (0.0265, 0.0)  conductor, ρ = 1.7475e-7, μr = 36.6326, ℓ = 1.04819, N = 1.88679
              └─ Solid  :armour_jacket  Tubular(0.0285, 0.0325)  insulator, εr = 2.3"""
        @test sprint(show, MIME"text/plain"(), CableData(coaxial)) ==
              """
              CableData "coaxial"
              ├─ Solid  :core  Circular(0.0105)  conductor, ρ = 2.35807e-8, μr = 1.05888
              ├─ Solid  :core_semicon_inner  Tubular(0.0105, 0.0115)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Solid  :core_insulation  Tubular(0.0115, 0.0195)  insulator, εr = 2.3
              ├─ Solid  :core_semicon_outer  Tubular(0.0195, 0.0205)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Solid  :sheath  Tubular(0.0205, 0.0215)  conductor, ρ = 1.7241e-8, μr = 1.0
              ├─ Solid  :sheath_bedding  Tubular(0.0215, 0.0245)  insulator, εr = 2.3
              ├─ Solid  :armour  Tubular(0.0245, 0.0285)  conductor, ρ = 2.42701e-7, μr = 5.87158
              └─ Solid  :armour_jacket  Tubular(0.0285, 0.0325)  insulator, εr = 2.3"""
        # A part prints as the tree below it: a wire of the armour, and a wire on a
        # left-hand helix.
        @test sprint(show, MIME"text/plain"(), first(armour_wires)) ==
              "Solid  :armour_wires  Circular(0.002) at (0.0265, 0.0)  " *
              "conductor, ρ = 1.7475e-7, μr = 36.6326, ℓ = 1.04819, N = 1.88679"
        @test sprint(show, MIME"text/plain"(),
            helical(Solid(:wire, Circular(1.0e-3, Placement(6.0e-3, 0.0)), copper),
                Pitch(0.2), 6.0e-3; dir = -1)) ==
              "Solid  :wire  Circular(0.001) at (0.006, 0.0)  " *
              "conductor, ρ = 1.7241e-8, μr = 1.0, ℓ = 1.01761, N = -5.0"
        # The 1 kV cable of the references has three insulated sectors in a filler, inside
        # a neutral of 30 wires. A part that lies off the origin prints its placement after
        # its cross-section. Each member of the data prints as a branch.
        span, t = deg2rad(119.0), 1.1e-3
        sector = SectorShaped(0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
        r_wire, r_center, r_outer = 0.79e-3, 14.36e-3, 17.25e-3
        cores = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
            conductor = Terminal(name, Solid(name, sector, aluminum))
            return LineCableModels.resolve(Placement(0.0, 0.0, θ),
                Group(conductor,
                    Solid(Symbol(name, :_insulation), offset(conductor, t), pvc)))
        end
        bundle = Enclosure(:filler, Circular(r_center - r_wire), pvc, collect(cores))
        strand = Circular(r_wire)
        neutral = Terminal(:neutral,
            Stranded(:neutral_fill, offset(bundle, 2r_wire), pvc,
                repeat(Solid(:neutral_wires, strand, copper),
                    CircularPattern(30, boundary(bundle), strand))))
        three = build(CableDesign, "NAYCWY_3x95_30x2_5", bundle, neutral,
            Solid(:jacket, offset(neutral, r_outer - r_center - r_wire), pvc))
        @test sprint(show, MIME"text/plain"(), three) ==
              """
              CableDesign "NAYCWY_3x95_30x2_5"
              ├─ Enclosure  :filler  Circular(0.01357) with 3 holes  insulator, εr = 8.0
              │  ├─ Group
              │  │  ├─ Terminal :a
              │  │  │  └─ Solid  :a  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │  │  └─ Solid  :a_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) with 1 hole  insulator, εr = 8.0
              │  ├─ Group
              │  │  ├─ Terminal :b
              │  │  │  └─ Solid  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 2.0944  conductor, ρ = 2.8264e-8, μr = 1.0
              │  │  └─ Solid  :b_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) at (0.0, 0.0), φ = 2.0944 with 1 hole  insulator, εr = 8.0
              │  └─ Group
              │     ├─ Terminal :c
              │     │  └─ Solid  :c  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 4.18879  conductor, ρ = 2.8264e-8, μr = 1.0
              │     └─ Solid  :c_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) at (0.0, 0.0), φ = 4.18879 with 1 hole  insulator, εr = 8.0
              ├─ Terminal :neutral
              │  └─ Stranded  :neutral_fill  Tubular(0.01357, 0.01515) with 30 holes  insulator, εr = 8.0
              │     └─ 30 × Solid  :neutral_wires  Circular(0.00079) at (0.01436, 0.0)  conductor, ρ = 1.7241e-8, μr = 1.0
              └─ Solid  :jacket  Tubular(0.01515, 0.01725)  insulator, εr = 8.0"""
        @test sprint(show, MIME"text/plain"(), first(three.tree.parts).parts[2]) ==
              """
              Group
              ├─ Terminal :b
              │  └─ Solid  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 2.0944  conductor, ρ = 2.8264e-8, μr = 1.0
              └─ Solid  :b_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) at (0.0, 0.0), φ = 2.0944 with 1 hole  insulator, εr = 8.0"""
        @test sprint(show, MIME"text/plain"(), CableData(three)) ==
              """
              CableData "NAYCWY_3x95_30x2_5"
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Solid  :a  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Solid  :a_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) with 1 hole  insulator, εr = 8.0
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Solid  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 2.0944  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Solid  :b_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) at (0.0, 0.0), φ = 2.0944 with 1 hole  insulator, εr = 8.0
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Solid  :c  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 4.18879  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Solid  :c_insulation  SectorShaped(0.0, 0.01134, 2.07694, -6.48072e-6, 0.00212) at (0.0, 0.0), φ = 4.18879 with 1 hole  insulator, εr = 8.0
              ├─ Solid  :filler  Circular(0.01357) with 3 holes  insulator, εr = 8.0
              ├─ Solid  :neutral  Tubular(0.01357, 0.01515)  conductor, ρ = 4.17858e-8, μr = 1.30136
              └─ Solid  :jacket  Tubular(0.01515, 0.01725)  insulator, εr = 8.0"""
        # A polygon off the origin prints its placement after the count of its vertices.
        square = [(0.0, 0.0), (1.0e-3, 0.0), (1.0e-3, 1.0e-3), (0.0, 1.0e-3)]
        @test sprint(show, MIME"text/plain"(),
            Solid(:bar, Polygonal(square, Placement(2.0e-3, 0.0, 0.5)), copper)) ==
              "Solid  :bar  Polygonal of 4 vertices at (0.002, 0.0), φ = 0.5  " *
              "conductor, ρ = 1.7241e-8, μr = 1.0"
        @test sprint(show, MIME"text/plain"(), Solid(:bar, Polygonal(square), copper)) ==
              "Solid  :bar  Polygonal of 4 vertices  conductor, ρ = 1.7241e-8, μr = 1.0"
    end
end
