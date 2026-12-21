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
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    air = material(kind = :insulator, rho = Inf)

    @testset "a bare wire is one terminal" begin
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Region(:core_metal, Circular(0.0425), copper)))
        @test [(row.name, row.scope, row.regions) for row in wire.terminals] ==
              [(:core, [], [1])]
    end

    @testset "an insulation carries no terminal" begin
        wire = build(CableDesign, "insulated_wire",
            Terminal(:core, Region(:core_metal, Circular(0.0425), copper)),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        @test [(row.name, row.regions) for row in wire.terminals] == [(:core, [1])]
        insulation = wire.regions[2].shape
        @test r_in(insulation) == 0.0425 && r_ex(insulation) ≈ 0.0435
        @test r_ex(wire.outer) ≈ 0.0435
    end

    @testset "the coaxial cables of the references" begin
        semicon = Material(:semicon, 1000.0, 1000.0)
        steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
        for (strand, metal) in ((Circular(1.5e-3), 37π * 1.5e-3^2),
            (Rectangular(3.0e-3, 3.0e-3), π * 1.5e-3^2 + 36 * 9.0e-6))
            # The courses and the armour at their radii, and at no offset from the part inside.
            design,
            contextual = map(((3.0e-3, 6.0e-3, 9.0e-3, 26.5e-3),
                ntuple(_ -> Offset(0), 4))) do radii
                courses = [Repeat(
                               CircularPattern(n; r = radii[k], lay = Helix(LayRatio(12))),
                               Region(Symbol(:core_strands_, k), strand, copper))
                           for (k, n) in enumerate((6, 12, 18))]
                armour = Repeat(
                    CircularPattern(40; r = radii[4], lay = Helix(LayRatio(10))),
                    Region(:armour_wires, Circular(2.0e-3), steel))
                return build(CableDesign, "coaxial",
                    Terminal(:core,
                        Group(Region(:core_fill, Circular(10.5e-3), air),
                            Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
                    Region(:core_semicon_inner, Offset(1.0e-3), semicon),
                    Region(:core_insulation, Offset(8.0e-3), polymer),
                    Region(:core_semicon_outer, Offset(1.0e-3), semicon),
                    Terminal(:sheath,
                        Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
                    Region(:sheath_bedding, Offset(3.0e-3), polymer),
                    Terminal(:armour,
                        Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
                    Region(:armour_jacket, Offset(4.0e-3), polymer))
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
            @test all(map((a, b) -> far(a.shape) ≈ far(b.shape), design.regions,
                contextual.regions))
            @test length(design.regions) == 85
            @test [row.name for row in design.terminals] == [:core, :sheath, :armour]
            @test [length(row.regions) for row in design.terminals] == [37, 1, 40]
            @test r_ex(design.outer) ≈ 32.5e-3
            @test [length(row.copies) for row in design.repeats] == [6, 12, 18, 40]
            # The centre wire lies straight. The 36 strands of the courses and the 40 wires
            # of the armour follow helices.
            @test [!iszero(strand.N) for strand in core] == [false; fill(true, 36)]
            @test length(armour) == 40
            @test all(strand -> abs(centroid(strand.S)) ≈ 26.5e-3, armour)
            @test all(strand -> inv(strand.N) ≈ 2 * 10 * 26.5e-3, armour)
            @test all(strand -> strand.ℓ ≈ sqrt(1 + (π / 10)^2), armour)
            # The fill of each group is the region after its contents.
            fills = ((38, 1:37), (84, 44:83))
            @test [design.regions[index].source.tag for (index, contents) in fills] ==
                  [:core_fill, :armour_fill]
            @test area(design.regions[38].shape) ≈ π * 10.5e-3^2 - metal
            @test [length(design.regions[index].shape.holes) for (index, contents) in fills] ==
                  [37, 40]
            for (index, contents) in fills
                @test design.regions[index].shape.holes ==
                      [placed.shape for placed in design.regions[contents]]
            end
        end
    end

    @testset "a terminal around terminals, and one name for two parts" begin
        wire = Region(:core_metal, Circular(1.0e-3), copper)
        tube = Region(:core_tube, Offset(1.0e-3), copper)
        nested = build(CableDesign, "nested",
            Terminal(:phase, Stack(Terminal(:inner, wire), Terminal(:outer, tube))))
        @test [(row.name, row.regions) for row in nested.terminals] == [(:phase, [1, 2])]
        shared = build(CableDesign, "shared", Terminal(:core, wire),
            Region(:core_insulation, Offset(1.0e-3), polymer), Terminal(:core, tube))
        @test [(row.name, row.regions) for row in shared.terminals] == [(:core, [1, 3])]
    end

    @testset "a repeat places its copies at the placements of its pattern" begin
        linear = build(CableDesign, "linear_pair",
            Terminal(:pair,
                Group(Region(:pair_fill, Circular(3.0e-3), air),
                    Repeat(LinearPattern(2, 4.0e-3),
                        Region(:pair_wires, Circular(1.0e-3), copper)))))
        @test [centroid(placed.shape) for placed in linear.regions[1:2]] ==
              [-2.0e-3, 2.0e-3]
    end

    @testset "each copy of a repeat is a scope of its own terminals" begin
        strands = Repeat(CircularPattern(6; r = 1.0e-3, lay = Helix(LayRatio(12))),
            Region(:core_wires, Circular(0.5e-3), copper))
        core = Stack(
            Terminal(:core,
                Group(Region(:core_fill, Circular(1.5e-3), air),
                    Stack(Region(:core_centre, Circular(0.5e-3), copper), strands))),
            Region(:core_insulation, Offset(1.0e-3), polymer),
            Terminal(:screen, Region(:core_screen, Offset(0.5e-3), copper)))
        cores = Repeat(CircularPattern(3; r = 3.5e-3), core)
        pipe = Region(:pipe_fill, Circular(6.5e-3), polymer)
        separate = build(CableDesign, "three_cores", Enclosure(pipe, cores))
        @test [(row.name, row.scope) for row in separate.terminals] ==
              [(name, [k + 1]) for k in 1:3 for name in (:core, :screen)]
        @test [length(row.regions) for row in separate.terminals] == [7, 1, 7, 1, 7, 1]
        @test [length(row.copies) for row in separate.repeats] == [3, 6, 6, 6]
        # The resolved repeat keeps one core in its own frame, and its pattern places the
        # copies. The wires around the centre wire of the core follow a helix.
        copies = only(separate.tree.parts).components
        @test [!iszero(strand.N)
               for strand in LineCableModels.DataModel.strands(first(copies.part.items))] ==
              [false; trues(6)]
        @test first(separate.repeats).copies == [1:10, 11:20, 21:30]
        @test all(isapprox(collect((at.x, at.y, at.φ)),
                      [3.5e-3 * cos(φ), 3.5e-3 * sin(φ), φ]; atol = 1.0e-15)
        for (at, φ) in zip(placements(copies).placements, (k * (2π / 3) for k in 0:2)))
        @test [separate.regions[index].source.tag for index in (8, 18, 28, 31)] ==
              [:core_fill, :core_fill, :core_fill, :pipe_fill]
        fill = separate.regions[31].shape
        @test length(fill.holes) == 3
        @test all(hole -> hole isa Circular, fill.holes)
        @test all(hole -> hole.r ≈ 3.0e-3, fill.holes)
        for (hole, angle) in zip(fill.holes, (0, 2π / 3, 4π / 3))
            @test hole.at.x ≈ 3.5e-3 * cos(angle)
            @test hole.at.y ≈ 3.5e-3 * sin(angle)
        end
        @test area(fill) ≈ π * 6.5e-3^2 - 3π * 3.0e-3^2
        @test [length(separate.regions[index].shape.holes) for index in (8, 18, 28)] ==
              [7, 7, 7]
        bonded = build(CableDesign, "bonded", Terminal(:phase, Enclosure(pipe, cores)))
        @test [(row.name, length(row.regions)) for row in bonded.terminals] ==
              [(:phase, 24)]
    end

    @testset "a laid repeat of a composite part" begin
        insulated = Stack(Terminal(:core, Region(:wire, Circular(1.0e-3), copper)),
            Region(:wire_insulation, Offset(0.5e-3), polymer))
        laid = Repeat(CircularPattern(3; r = 6.0e-3, lay = Helix(LayRatio(12))), insulated)
        cores = Enclosure(Region(:cores_fill, Circular(7.5e-3), air), laid)
        design = build(CableDesign, "laid_cores", cores)
        @test [placed.source.tag for placed in design.regions] ==
              [repeat([:wire, :wire_insulation], 3); :cores_fill]
        @test [(row.name, row.scope, row.regions) for row in design.terminals] ==
              [(:core, [2], [1]), (:core, [3], [3]), (:core, [4], [5])]
        # The resolved repeat keeps the helix in its pattern, which places the copies. Each
        # copy follows the helix at the radius of its placement.
        copies = only(design.tree.parts).components
        @test all(isapprox(collect((at.x, at.y, at.φ)),
                      [6.0e-3 * cos(φ), 6.0e-3 * sin(φ), φ]; atol = 1.0e-15)
        for (at, φ) in zip(placements(copies).placements, (k * (2π / 3) for k in 0:2)))
        @test [row.copies for row in design.repeats] == [[1:2, 3:4, 5:6]]
        radii = [hypot(at.x, at.y) for at in placements(copies).placements]
        @test all(radius -> radius ≈ 6.0e-3, radii)
        @test all(radius -> pitch(copies.pattern.lay, radius) ≈ 2 * 12 * 6.0e-3, radii)
        @test all(radius -> overlength(copies.pattern.lay, radius) ≈ sqrt(1 + (π / 12)^2), radii)
        @test length(last(design.regions).shape.holes) == 3
    end

    @testset "a fill takes the outlines of its outermost contents" begin
        design = build(CableDesign, "layers",
            Terminal(:core,
                Group(Region(:core_fill, Circular(5.0e-3), polymer),
                    Stack(Region(:core_metal, Circular(1.0e-3), copper),
                        Region(:core_inner, Offset(1.0e-3), polymer),
                        Region(:core_outer, Offset(0.5e-3), polymer)))))
        fill = last(design.regions).shape
        @test length(fill.holes) == 1
        hole = only(fill.holes)
        @test hole isa Circular
        @test hole.r ≈ 2.5e-3
        @test centroid(hole) == 0.0
        @test area(fill) ≈ π * (5.0e-3^2 - 2.5e-3^2)

        hollow = Group(Region(:core_fill, Circular(5.0e-3), polymer),
            Region(:core_tube, Tubular(1.0e-3, 2.0e-3), polymer))
        @test_throws DomainError build(CableDesign, "hollow", hollow)
        @test_throws "a gap or an overlap" build(CableDesign, "hollow", hollow)
    end

    @testset "the checks of a design" begin
        wire = Region(:core_metal, Circular(1.5e-3), copper)
        course = Repeat(CircularPattern(6; r = 3.0e-3), wire)
        @test_throws ArgumentError build(CableDesign, "loose", wire)
        @test_throws DomainError build(CableDesign, "gap", Terminal(:core, wire),
            Region(:core_insulation, Tubular(2.0e-3, 3.0e-3), polymer))
        @test_throws DomainError build(CableDesign, "overlap",
            Terminal(:core, Stack(Region(:core_centre, Circular(2.0e-3), copper), course)))
        # A content other than the round wires of a strand lies within its group.
        @test_throws "a region inside :core_fill must lie within its container" build(
            CableDesign, "protrusion",
            Terminal(:core,
                Group(Region(:core_fill, Circular(4.0e-3), air),
                    Region(:core_bar, Rectangular(9.0e-3, 1.0e-3), copper))))
        tube = Region(:core_tube, Offset(1.0e-3), copper)
        # The terminal of a conductor stands around its group, and a terminal contains metal.
        @test_throws "the group :core_fill contains the terminal :core" build(
            CableDesign, "inside",
            Group(Region(:core_fill, Circular(4.0e-3), air), Terminal(:core, wire)))
        @test_throws "the terminal :screen does not contain a conductive region" build(
            CableDesign, "bare", Terminal(:core, wire),
            Region(:core_insulation, Offset(1.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), polymer)))
        # An offset has no outline to start from in a first part. The fill of a first
        # enclosure and the first part of a member are such parts.
        member = Stack(Terminal(:core, wire), Region(:core_insulation, Offset(1.0e-3), polymer))
        ring = Repeat(CircularPattern(3; r = 3.0e-3), member)
        for parts in ((Terminal(:core, tube),),
            (Enclosure(Region(:fill, Offset(2.0e-3), air), ring),),
            (Enclosure(Region(:fill, Circular(8.0e-3), air),
                (Placement(0.0, 0.0) => Terminal(:core, tube),)),))
            @test_throws ArgumentError build(CableDesign, "offset_first", parts...)
            @test_throws "a first part declares its cross-section as a primitive" build(
                CableDesign, "offset_first", parts...)
        end
    end

    @testset "a stack and an assembly refuse no items" begin
        none = LineCableModels.DataModel.AbstractCablePart{Float64}[]
        @test_throws "Stack.items must hold at least one part" Stack()
        @test_throws "Assembly.parts must hold at least one part" Assembly()
        @test_throws MethodError Stack(none)
        @test_throws MethodError Assembly(none)
    end

    @testset "mixed inputs" begin
        design = build(CableDesign, "mixed",
            Terminal(:core, Region(:core_metal, Circular(0.0425), copper)),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        @test eltype(design) === Float64
        @test all(placed -> eltype(placed.shape) === Float64, design.regions)
        uncertain = build(CableDesign, "mixed_uncertain",
            Terminal(:core,
                Region(:core_metal, Circular(measurement(0.0425, 1.0e-4)), copper)),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        @test eltype(uncertain) === Measurement{Float64}
        filled = build(CableDesign, "filled",
            Terminal(:core,
                Group(Region(:core_fill, Circular(5.0e-3), polymer),
                    Region(:core_metal, Circular(1.5e-3),
                        material(kind = :conductor, rho = 1.7241e-8)))))
        fill = last(filled.regions).shape
        mapped = map(identity, fill)
        @test eltype(only(fill.holes)) === Float64
        @test mapped.outer.r == fill.outer.r
        @test [(hole.r, hole.at.x, hole.at.y, hole.at.φ) for hole in mapped.holes] ==
              [(hole.r, hole.at.x, hole.at.y, hole.at.φ) for hole in fill.holes]
        problem = LineParametersProblem(
            build(CableSystem, [design, design],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = "mixed", line_length = 1.0),
            homogeneous(rho = 100); frequencies = [50.0])
        result = compute(problem, CoaxialFormulation())
        @test result isa LineParameters
    end

    @testset "a cable declared in BigFloat takes π in BigFloat" begin
        xlpe = Material(:insulator, 1.97e14, 2.5)
        for (r, t) in ((big"10.0e-3", 8.0e-3), (10.0e-3, big"8.0e-3"),
            (big"10.0e-3", big"8.0e-3"))
            design = build(CableDesign, "insulated_wire",
                Terminal(:core, Region(:core_metal, Circular(r), copper)),
                Region(:core_insulation, Offset(t), xlpe))
            @test eltype(design) === BigFloat
            @test r_ex(design.outer) == big(r) + big(t)
        end
        # The wires of 1.5 mm on a circle of 3 mm touch. Their centers divide the full turn
        # of BigFloat.
        course = build(CableDesign, "course",
            Terminal(:core,
                Group(Region(:core_fill, Circular(big"4.5e-3"), air),
                    Stack(Region(:core_centre, Circular(big"1.5e-3"), copper),
                        Repeat(CircularPattern(6; r = big"3.0e-3"),
                            Region(:core_strands, Circular(big"1.5e-3"), copper))))))
        @test all(zip(course.regions[2:7], 0:5)) do (placed, k)
            abs(centroid(placed.shape) - big"3.0e-3" * cis(k * 2big(π) / 6)) <= 1.0e-75
        end
        # The sector of `one_insulated_sector`. The parallel of a convex outline of perimeter
        # P at the distance s encloses the area P s + π s² more, by Steiner's formula.
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        designs = map((identity, big)) do f
            t = f(1.1e-3)
            sector = SectorShaped(
                0, f(10.24e-3), deg2rad(f(119.0)), t / sind(f(60)), f(1.02e-3),
                Placement(0, 0))
            return build(CableDesign, "insulated_sector",
                Terminal(:core, Region(:core, sector, aluminum)),
                Region(:core_insulation, Offset(t), pvc),
                Region(:jacket, Offset(f(3.0e-3)), pvc))
        end
        single = last(designs)
        P = perimeter(single.regions[1].shape)
        steiner = d -> P * d + π * d^2
        t = big(1.1e-3)
        s = t + big(3.0e-3)
        @test area(single.regions[2].shape) ≈ steiner(t) rtol = 1.0e-70
        @test area(single.regions[3].shape) ≈ steiner(s) - steiner(t) rtol = 1.0e-70
        # The data in Float64 round the same numbers.
        rounded, exact = CableData.(designs)
        @test all(isapprox(Float64(getfield(b, name)), getfield(a, name); rtol = 1.0e-14)
        for (a, b) in zip([conductors(rounded); dielectrics(rounded)],
            [conductors(exact); dielectrics(exact)])
        for name in (:r_in, :r_ex))
    end

    @testset "each stage returns a type that the compiler knows" begin
        core = Terminal(:core, Region(:core_metal, Circular(0.0425), copper))
        insulation = Region(:core_insulation, Offset(1.0e-3), polymer)
        design = @inferred build(CableDesign, "known", core, insulation)
        @test design isa CableDesign{Float64}
        @test (@inferred build(CableDesign, "known_uncertain",
            Terminal(:core,
                Region(:core_metal, Circular(measurement(0.0425, 1.0e-4)), copper)),
            insulation)) isa CableDesign{Measurement{Float64}}
        cores = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
            return Placement(0.0,
                0.0,
                θ) => Assembly(
                Terminal(name,
                    Region(name, Circular(19.5e-3, Placement(2 * 28.0e-3 / sqrt(3), 0.0)), copper)),
                Region(:insulation, Offset(8.5e-3), polymer))
        end
        @test (@inferred build(CableDesign, "known_cores",
            Enclosure(Region(:filler, Circular(62.0e-3), polymer), cores),
            Region(:jacket, Offset(5.0e-3), polymer))) isa CableDesign{Float64}
        @test (@inferred CableData(design)) isa CableData{Float64}
        system = @inferred build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1]], id = "known", line_length = 1.0)
        @test system isa CableSystem{Float64}
        problem = @inferred LineParametersProblem(
            system, homogeneous(rho = 100.0); frequencies = [50.0])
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
            Enclosure(Region(:container, Circular(5.0e-3), air),
                Placement(0.0, 0.0) => Terminal(:core, Region(:core, shape, copper))))
        drawn = LineCableModels.DataModel.ArcPolygon(
            only(LineCableModels.BaseGeometry.Contour(s).paths))
        @test CableData(within(s)).tubes == CableData(within(drawn)).tubes
        holds(wire) = build(CableDesign, "holds",
            Enclosure(Region(:container, s, air),
                Placement(0.0, 0.0) => Terminal(:core, Region(:core, wire, copper))))
        @test CableData(holds(Circular(0.5e-3))) isa CableData{Float64}
        @test_throws DomainError holds(Circular(0.5e-3, Placement(0.0, 0.8e-3)))
        layered = build(CableDesign, "layered",
            Stack(Terminal(:core, Region(:core, s, copper)),
                Region(:insulation, Offset(1.0e-3), polymer)))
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
                Enclosure(Region(:container, container, air),
                    Placement(0.0, 0.0) => Terminal(:core, Region(:core, inside, copper))))
            @test only(design.terminals).regions == [1]
            @test_throws DomainError build(CableDesign, "crossing",
                Enclosure(Region(:container, container, air),
                    Placement(0.0, 0.0) => Terminal(:core, Region(:core, crossing, copper))))
        end
        sector = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3),
            1.5e-3, Placement(0, 0))
        for wire in (Circular(1.0e-3, Placement(5.0e-3, 0)),
            Circular(1.0e-3,
                Placement(5.0e-3,
                    (5.0e-3 - 1.0e-3 / sin(π / 3)) * tan(π / 3) -
                    (1.0e-3 + 0.5e-9) / cos(π / 3))))
            design = build(CableDesign, "sector_container",
                Enclosure(Region(:container, sector, air),
                    Placement(0.0, 0.0) => Terminal(:core, Region(:core, wire, copper))))
            @test only(design.terminals).regions == [1]
        end
        @test_throws DomainError build(CableDesign, "crossing_sector",
            Enclosure(Region(:container, sector, air),
                Placement(0.0,
                    0.0) => Terminal(:core,
                    Region(:core, Circular(1.0e-3, Placement(5.0e-3, 5.5e-3)), copper))))
    end

    @testset "a group in a fill is one hole, and a tape beside wires another" begin
        sector = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3),
            1.5e-3, Placement(0, 0))
        design = build(CableDesign, "nested_sector",
            Terminal(:core,
                Group(Region(:outer, Circular(12.0e-3), air),
                    Group(Region(:wedge, sector, air),
                        Region(:wire, Circular(1.0e-3, Placement(5.0e-3, 0)), copper)))))
        fill = last(design.regions).shape
        @test length(fill.holes) == 1
        @test only(fill.holes) == sector
        design = build(CableDesign, "wires_and_tape",
            Region(:inner, Circular(5.0e-3), air),
            Terminal(:core,
                Group(Region(:fill, Offset(2.2e-3), air),
                    Stack(
                        Repeat(CircularPattern(8; r = Offset(0)),
                            Region(:wire, Circular(1.0e-3), copper)),
                        Repeat(CircularPattern(1; r = Offset(0)),
                            Region(:tape, Rectangular(3.0e-3, 0.1e-3), copper))))))
        fill = last(design.regions).shape
        @test length(fill.holes) == 9
    end

    @testset "a one-row duct bank" begin
        concrete = Material(:insulator, Inf, 9)
        design = build(CableDesign, "bank",
            Enclosure(Region(:bank, Rectangular(0.3, 0.2), concrete),
                Repeat(LinearPattern(2, 0.12),
                    Enclosure(Region(:hole, Circular(0.05), air),
                        Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))))))
        @test [region.source.tag for region in design.regions] ==
              [:core, :hole, :core, :hole, :bank]
        @test [centroid(region.shape) for region in design.regions] ≈
              [-0.06, -0.06, 0.06, 0.06, 0.0] rtol = 1e-12
        @test [area(region.shape) for region in design.regions] ≈
              [π * 0.01^2, π * (0.05^2 - 0.01^2), π * 0.01^2,
            π * (0.05^2 - 0.01^2), 0.06 - 2π * 0.05^2] rtol = 1e-12
        @test [(row.copies,) for row in design.repeats] == [([[1, 2], [3, 4]],)]
        @test [length(design.regions[index].shape.holes) for index in (2, 4, 5)] ==
              [1, 1, 2]
        @test [(row.name, row.scope, row.regions) for row in design.terminals] ==
              [(:core, [2, 3], [1]), (:core, [4, 5], [3])]
    end

    @testset "stranded wires inside an ellipse" begin
        design = build(CableDesign, "elliptical_stranded",
            Terminal(:core,
                stranded(copper; shape = Circular(1.0e-3),
                    n = (1, 6), lay = LayRatio(12), boundary = Elliptic(4.0e-3, 3.0e-3))))
        @test only(design.terminals).regions == collect(1:7)
        # The round wires cross a narrower ellipse. With a compaction, the group presses
        # them into it, and each keeps its area.
        narrow = Elliptic(4.0e-3, 2.5e-3)
        pressed = build(CableDesign, "pressed_stranded",
            Terminal(:core,
                stranded(copper; shape = Circular(1.0e-3),
                    n = (1, 6), lay = LayRatio(12), boundary = narrow,
                    packing = PowerDiagram())))
        @test only(pressed.terminals).regions == collect(1:7)
        @test all(placed -> placed.shape ⊆ narrow, pressed.regions[1:7])
        @test all(placed -> isapprox(area(placed.shape), π * 1.0e-6; rtol = 1e-7),
            pressed.regions[1:7])
    end
    @testset "an elliptical duct with its wall builds" begin
        air = Material(:insulator, Inf)
        pvc = Material(:insulator, Inf, 3)
        design = build(CableDesign, "duct_wall",
            Stack(
                Enclosure(Region(:duct, Elliptic(30e-3, 20e-3), air),
                    Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))),
                Region(:wall, Offset(3e-3), pvc)))
        wall = last(design.regions).shape
        @test wall isa LineCableModels.PerforatedShape
        @test area(wall) ≈ 0.12 * 1.3221199657742158 * 3e-3 + π * 3e-3^2 rtol = 1e-12
        @test area(design.outer) ≈ area(boundary(wall)) rtol = 1e-12
        @test area(design.outer) ≈
              π * 30e-3 * 20e-3 +
              0.12 * 1.3221199657742158 * 3e-3 + π * 3e-3^2 rtol = 1e-12
    end

    @testset "a duct bank of unequal ducts in two rows" begin
        concrete = Material(:insulator, Inf, 9)
        design = build(CableDesign, "bank",
            Enclosure(Region(:bank, Rectangular(0.3, 0.3), concrete),
                (
                    Placement(-0.07,
                        -0.07) => Enclosure(Region(:hole, Circular(0.05), air),
                        Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))),
                    Placement(0.07,
                        0.07) => Enclosure(Region(:hole, Circular(0.04), air),
                        Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))))))
        @test [region.source.tag for region in design.regions] ==
              [:core, :hole, :core, :hole, :bank]
        @test [centroid(region.shape) for region in design.regions[1:4]] ≈
              [-0.07 - 0.07im, -0.07 - 0.07im, 0.07 + 0.07im, 0.07 + 0.07im] rtol = 1e-12
        @test [area(region.shape) for region in design.regions] ≈
              [π * 0.01^2, π * (0.05^2 - 0.01^2), π * 0.01^2, π * (0.04^2 - 0.01^2),
            0.09 - π * 0.05^2 - π * 0.04^2] rtol = 1e-12
        @test [(at.x, at.y) for (at, part) in only(design.tree.parts).components] ==
              [(-0.07, -0.07), (0.07, 0.07)]
        @test isempty(design.repeats)
        @test [length(design.regions[index].shape.holes) for index in (2, 4, 5)] ==
              [1, 1, 2]
        @test [(row.name, row.scope, row.regions) for row in design.terminals] ==
              [(:core, [2, 3], [1]), (:core, [4, 5], [3])]
    end

    @testset "an assembly is one unit of cable" begin
        wire = Region(:core, Circular(2.0e-3), copper)
        layer = Region(:insulation, Offset(1.0e-3), polymer)
        # The parts of a design are its one assembly, named in the declaration or not.
        design = build(CableDesign, "cable", Terminal(:core, wire), layer)
        @test design.tree isa Assembly
        @test [nameof(typeof(part)) for part in design.tree.parts] ==
              [:Terminal, :CablePart]
        @test build(CableDesign, "cable", Assembly(Terminal(:core, wire), layer)).tree ==
              design.tree
        # A cable that lies apart inside an enclosure is an assembly among its components.
        # A core of the cable around the enclosure is a stack. Both are sub-cables, and the
        # design computes the same.
        pipe(part) = build(CableDesign, "pipe",
            Enclosure(Region(:fill, Circular(10.0e-3), air),
                Placement(-4.0e-3, 0.0) => part, Placement(4.0e-3, 0.0) => part),
            Terminal(:pipe, Region(:pipe, Offset(1.0e-3), copper)))
        apart = pipe(Assembly(Terminal(:core, wire), layer))
        cores = pipe(Stack(Terminal(:core, wire), layer))
        @test [nameof(typeof(part)) for (at, part) in first(apart.tree.parts).components] ==
              [:Assembly, :Assembly]
        @test apart.regions == cores.regions
        @test apart.terminals == cores.terminals
        @test [(row.name, row.scope) for row in apart.terminals] ==
              [(:core, [2]), (:core, [3]), (:pipe, Int[])]
        @test CableData(apart) == CableData(cores)
    end

    # The sector cores touch along their sides, each in its frame at its centroid. A core
    # rotated by 0.02 rad about the center enters its neighbour.
    @testset "the components of an enclosure lie apart" begin
        sector = SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = real(centroid(sector))
        core = SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        for (angles, apart) in
            (((0, 2π / 3, 4π / 3), true), ((0, 2π / 3 - 0.02, 4π / 3), false))
            part = Stack(
                Enclosure(Region(:fill, Circular(11.0e-3), air),
                    Tuple(Placement(c * cos(φ),
                              c * sin(φ),
                              φ) => Stack(
                              Terminal(name, Region(:core, core, copper)),
                              Region(:insulation, Offset(1.0e-3), polymer))
                    for (φ, name) in zip(angles, (:phase_a, :phase_b, :phase_c)))),
                Region(:jacket, Offset(3.0e-3), polymer))
            if apart
                @test length(build(CableDesign, "three_sector_cores", part).terminals) == 3
            else
                @test_throws DomainError build(CableDesign, "three_sector_cores", part)
            end
        end
    end

    @testset "equal parts built apart are equal and have one hash" begin
        strands() = Repeat(CircularPattern(6; r = 3.0e-3, lay = Helix(LayRatio(12))),
            Region(:strand, Circular(1.0e-3), copper))
        cable() = Stack(
            Terminal(:core,
                Group(Region(:core_fill, Circular(4.0e-3), polymer),
                    Stack(Region(:center, Circular(1.0e-3), copper), strands()))),
            Region(:insulation, Offset(2.0e-3), polymer))
        pipe() = Enclosure(Region(:filler, Circular(20.0e-3), polymer),
            (
                Placement(8.0e-3, 0.0) => cable(), Placement(-8.0e-3, 0.0) => cable()))
        # A laid repeat, a group, a terminal, a stack, placed components, an enclosure and a
        # repeat of a composite part.
        nodes() = (strands(), first(cable().items).part, first(cable().items), cable(),
            pipe().components, pipe(), Repeat(CircularPattern(1; r = 8.0e-3), cable()))
        for (a, b) in zip(nodes(), nodes())
            @test a == b
            @test hash(a) == hash(b)
        end
        @test Group(Region(:fill, Circular(4.0e-3), polymer), Region(:a, Circular(1.0e-3), copper)) !=
              Group(Region(:fill, Circular(4.0e-3), polymer), Region(:b, Circular(1.0e-3), copper))
        # Resolved parts: a fill has the outlines of its contents as holes, and the
        # insulation of a bar has the arcs of its outline.
        trees() = (
            build(CableDesign, "pair", pipe(), Region(:jacket, Offset(1.0e-3), polymer)).tree,
            build(CableDesign, "bar",
                Terminal(:core, Region(:bar, Rectangular(10.0e-3, 5.0e-3), copper)),
                Region(:insulation, Offset(1.0e-3), polymer)).tree,
            Region(:wedge, Polygonal([(0.0, 0.0), (1.0e-3, 0.0), (0.0, 1.0e-3)]), copper))
        for (a, b) in zip(trees(), trees())
            @test a == b
            @test hash(a) == hash(b)
        end
    end
    @testset "map of a design maps the placements and the parts of its enclosures" begin
        core = Stack(Terminal(:core, Region(:core, Circular(1.0e-3), copper)),
            Region(:insulation, Offset(0.5e-3), polymer))
        pipe = build(CableDesign, "pipe",
            Enclosure(Region(:filler, Circular(6.5e-3), polymer),
                Tuple(Placement(3.5e-3 * cos(θ), 3.5e-3 * sin(θ)) => core
                for θ in (0.0, 2π / 3, 4π / 3))),
            Terminal(:pipe, Region(:pipe, Offset(0.5e-3), copper)))
        mapped = map(float, pipe)
        @test mapped.tree == pipe.tree
        @test [placed.shape for placed in mapped.regions] ==
              [placed.shape for placed in pipe.regions]
        @test mapped.terminals == pipe.terminals
        # A measured radius maps to its nominal value in each part of the enclosure.
        measured = Stack(
            Terminal(:core, Region(:core, Circular(measurement(1.0e-3, 1.0e-5)), copper)),
            Region(:insulation, Offset(0.5e-3), polymer))
        uncertain = build(CableDesign, "pipe",
            Enclosure(Region(:filler, Circular(6.5e-3), polymer),
                Tuple(Placement(3.5e-3 * cos(θ), 3.5e-3 * sin(θ)) => measured
                for θ in (0.0, 2π / 3, 4π / 3))),
            Terminal(:pipe, Region(:pipe, Offset(0.5e-3), copper)))
        plain = map(x -> Float64(LineCableModels.nominal(x)), uncertain)
        @test eltype(plain) === Float64
        @test [placed.shape for placed in plain.regions] ==
              [placed.shape for placed in pipe.regions]
        # The five wires of a ring touch. Their fit is checked when the ring is built, and
        # the wires mapped to BigFloat are read as they are.
        ring = build(CableDesign, "ring",
            Terminal(:core,
                Group(Region(:core_fill, Circular(6.0e-3), air),
                    Repeat(CircularPattern(5; r = Offset(0)),
                        Region(:core_wires, Circular(1.0e-3), copper)))))
        @test CableData(map(BigFloat, ring)) isa CableData{BigFloat}
    end

    @testset "a design and a part print as a tree" begin
        semicon = Material(:semicon, 1000.0, 1000.0)
        steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        # The coaxial cable of the references has a core of 37 wires, a sheath and an armour
        # of 40 wires. Its tree is seven levels deep, and it prints whole.
        courses = [Repeat(CircularPattern(n; r = 3.0e-3k, lay = Helix(LayRatio(12))),
                       Region(Symbol(:core_strands_, k), Circular(1.5e-3), copper))
                   for (k, n) in enumerate((6, 12, 18))]
        armour = Repeat(CircularPattern(40; r = 26.5e-3, lay = Helix(LayRatio(10))),
            Region(:armour_wires, Circular(2.0e-3), steel))
        coaxial = build(CableDesign, "coaxial",
            Terminal(:core,
                Group(Region(:core_fill, Circular(10.5e-3), air),
                    Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
            Region(:core_semicon_inner, Offset(1.0e-3), semicon),
            Region(:core_insulation, Offset(8.0e-3), polymer),
            Region(:core_semicon_outer, Offset(1.0e-3), semicon),
            Terminal(:sheath, Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
            Region(:sheath_bedding, Offset(3.0e-3), polymer),
            Terminal(:armour, Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
            Region(:armour_jacket, Offset(4.0e-3), polymer))
        @test sprint(show, MIME"text/plain"(), coaxial) ==
              """
              CableDesign "coaxial"
              ├─ Terminal :core
              │  └─ Group  :core_fill  Circular(0.0105) with 37 holes  insulator, εr = 1.0
              │     └─ Stack
              │        ├─ Region  :core_centre  Circular(0.0015)  conductor, ρ = 1.7241e-8, μr = 1.0
              │        ├─ Repeat  CircularPattern(6; r = 0.003, lay = LayRatio(12.0))
              │        │  └─ Region  :core_strands_1  Circular(0.0015)  conductor, ρ = 1.7241e-8, μr = 1.0
              │        ├─ Repeat  CircularPattern(12; r = 0.006, lay = LayRatio(12.0))
              │        │  └─ Region  :core_strands_2  Circular(0.0015)  conductor, ρ = 1.7241e-8, μr = 1.0
              │        └─ Repeat  CircularPattern(18; r = 0.009, lay = LayRatio(12.0))
              │           └─ Region  :core_strands_3  Circular(0.0015)  conductor, ρ = 1.7241e-8, μr = 1.0
              ├─ Region  :core_semicon_inner  Tubular(0.0105, 0.0115)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Region  :core_insulation  Tubular(0.0115, 0.0195)  insulator, εr = 2.3
              ├─ Region  :core_semicon_outer  Tubular(0.0195, 0.0205)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Terminal :sheath
              │  └─ Region  :sheath_copper  Tubular(0.0205, 0.0215)  conductor, ρ = 1.7241e-8, μr = 1.0
              ├─ Region  :sheath_bedding  Tubular(0.0215, 0.0245)  insulator, εr = 2.3
              ├─ Terminal :armour
              │  └─ Group  :armour_fill  Tubular(0.0245, 0.0285) with 40 holes  insulator, εr = 1.0
              │     └─ Repeat  CircularPattern(40; r = 0.0265, lay = LayRatio(10.0))
              │        └─ Region  :armour_wires  Circular(0.002)  conductor, ρ = 1.7475e-7, μr = 36.6326
              └─ Region  :armour_jacket  Tubular(0.0285, 0.0325)  insulator, εr = 2.3"""
        @test sprint(show, MIME"text/plain"(), CableData(coaxial)) ==
              """
              CableData "coaxial"
              ├─ Region  :core  Circular(0.0105)  conductor, ρ = 2.35807e-8, μr = 1.05888
              ├─ Region  :core_semicon_inner  Tubular(0.0105, 0.0115)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Region  :core_insulation  Tubular(0.0115, 0.0195)  insulator, εr = 2.3
              ├─ Region  :core_semicon_outer  Tubular(0.0195, 0.0205)  semicon, ρ = 1000.0, εr = 1000.0
              ├─ Region  :sheath  Tubular(0.0205, 0.0215)  conductor, ρ = 1.7241e-8, μr = 1.0
              ├─ Region  :sheath_bedding  Tubular(0.0215, 0.0245)  insulator, εr = 2.3
              ├─ Region  :armour  Tubular(0.0245, 0.0285)  conductor, ρ = 2.42701e-7, μr = 5.87158
              └─ Region  :armour_jacket  Tubular(0.0285, 0.0325)  insulator, εr = 2.3"""
        # A declared part prints its pattern and its offset, which the design resolves.
        @test sprint(show, MIME"text/plain"(), armour) ==
              """
              Repeat  CircularPattern(40; r = 0.0265, lay = LayRatio(10.0))
              └─ Region  :armour_wires  Circular(0.002)  conductor, ρ = 1.7475e-7, μr = 36.6326"""
        @test sprint(show, MIME"text/plain"(), Region(:jacket, Offset(1.0e-3), polymer)) ==
              "Region  :jacket  Offset(0.001)  insulator, εr = 2.3"
        # The 1 kV cable of the references places three insulated sectors in an enclosure,
        # inside a neutral of 30 wires. A placed part prints below its placement, and a
        # region of the data prints with its placement off the origin. Each member of the data
        # prints as a branch.
        span, t = deg2rad(119.0), 1.1e-3
        sector = SectorShaped(0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
        r_wire, r_center, r_outer = 0.79e-3, 14.36e-3, 17.25e-3
        three = build(CableDesign, "NAYCWY_3x95_30x2_5",
            Enclosure(Region(:filler, Circular(r_center - r_wire), pvc),
                Tuple(Placement(0.0,
                          0.0,
                          θ) => Stack(
                          Terminal(name, Region(name, sector, aluminum)),
                          Region(Symbol(name, :_insulation), Offset(t), pvc))
                for (name, θ) in ((:a, 0.0), (:b, 2π / 3), (:c, 4π / 3)))),
            Terminal(:neutral,
                Group(Region(:neutral_fill, Offset(2r_wire), pvc),
                    Repeat(CircularPattern(30; r = Offset(0)),
                        Region(:neutral_wires, Circular(r_wire), copper)))),
            Region(:jacket, Offset(r_outer - r_center - r_wire), pvc))
        @test sprint(show, MIME"text/plain"(), three) ==
              """
              CableDesign "NAYCWY_3x95_30x2_5"
              ├─ Enclosure  :filler  Circular(0.01357) with 3 holes  insulator, εr = 8.0
              │  ├─ at (0.0, 0.0)
              │  │  └─ Stack
              │  │     ├─ Terminal :a
              │  │     │  └─ Region  :a  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │  │     └─ Region  :a_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              │  ├─ at (0.0, 0.0), φ = 2.0944
              │  │  └─ Stack
              │  │     ├─ Terminal :b
              │  │     │  └─ Region  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │  │     └─ Region  :b_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              │  └─ at (0.0, 0.0), φ = 4.18879
              │     └─ Stack
              │        ├─ Terminal :c
              │        │  └─ Region  :c  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │        └─ Region  :c_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              ├─ Terminal :neutral
              │  └─ Group  :neutral_fill  Tubular(0.01357, 0.01515) with 30 holes  insulator, εr = 8.0
              │     └─ Repeat  CircularPattern(30; r = 0.01436)
              │        └─ Region  :neutral_wires  Circular(0.00079)  conductor, ρ = 1.7241e-8, μr = 1.0
              └─ Region  :jacket  Tubular(0.01515, 0.01725)  insulator, εr = 8.0"""
        @test sprint(show, MIME"text/plain"(), last(first(three.tree.parts).components[2])) ==
              """
              Stack
              ├─ Terminal :b
              │  └─ Region  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              └─ Region  :b_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0"""
        @test sprint(show, MIME"text/plain"(), CableData(three)) ==
              """
              CableData "NAYCWY_3x95_30x2_5"
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Region  :a  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102)  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Region  :a_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Region  :b  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 2.0944  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Region  :b_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              ├─ CableData "NAYCWY_3x95_30x2_5"
              │  ├─ Region  :c  SectorShaped(0.0, 0.01024, 2.07694, 0.00127017, 0.00102) at (0.0, 0.0), φ = 4.18879  conductor, ρ = 2.8264e-8, μr = 1.0
              │  └─ Region  :c_insulation  ArcPolygon of 6 curves with 1 hole  insulator, εr = 8.0
              ├─ Region  :filler  Circular(0.01357) with 3 holes  insulator, εr = 8.0
              ├─ Region  :neutral  Tubular(0.01357, 0.01515)  conductor, ρ = 4.17858e-8, μr = 1.30136
              └─ Region  :jacket  Tubular(0.01515, 0.01725)  insulator, εr = 8.0"""
        # A polygon off the origin prints its placement after the count of its vertices.
        square = [(0.0, 0.0), (1.0e-3, 0.0), (1.0e-3, 1.0e-3), (0.0, 1.0e-3)]
        @test sprint(show, MIME"text/plain"(),
            Region(:bar, Polygonal(square, Placement(2.0e-3, 0.0, 0.5)), copper)) ==
              "Region  :bar  Polygonal of 4 vertices at (0.002, 0.0), φ = 0.5  " *
              "conductor, ρ = 1.7241e-8, μr = 1.0"
        @test sprint(show, MIME"text/plain"(), Region(:bar, Polygonal(square), copper)) ==
              "Region  :bar  Polygonal of 4 vertices  conductor, ρ = 1.7241e-8, μr = 1.0"
        # A declared pattern and a helix print each argument that differs from its default.
        wire = Region(:wire, Circular(1.0e-3), copper)
        @test sprint(show, MIME"text/plain"(),
            Repeat(
                CircularPattern(3; r = Offset(0), start_angle = 0.3,
                    span = π, lay = Helix(Pitch(0.2); dir = -1)),
                wire)) ==
              """
              Repeat  CircularPattern(3; r = Offset(0.0), φ0 = 0.3, span = 3.14159, lay = Pitch(0.2), dir = -1)
              └─ Region  :wire  Circular(0.001)  conductor, ρ = 1.7241e-8, μr = 1.0"""
        @test sprint(show, MIME"text/plain"(), Repeat(LinearPattern(2, 4.0e-3, 0.5), wire)) ==
              """
              Repeat  LinearPattern(2, 0.004, 0.5)
              └─ Region  :wire  Circular(0.001)  conductor, ρ = 1.7241e-8, μr = 1.0"""
        @test sprint(show, MIME"text/plain"(), Repeat(CircularPattern(6; r = 3.0e-3), wire)) ==
              """
              Repeat  CircularPattern(6; r = 0.003)
              └─ Region  :wire  Circular(0.001)  conductor, ρ = 1.7241e-8, μr = 1.0"""
    end
end
