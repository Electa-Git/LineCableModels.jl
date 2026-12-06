using LineCableModels.BaseGeometry: Segment, Arc, EllipticArc, Curve, Contour, draw,
                                    clearance, apsides, lowest, vertex, istangent,
                                    stationary, power_diagram

struct RecordingTarget
    curves::Vector{Union{Segment, Arc}}
end

function LineCableModels.BaseGeometry.draw(target::RecordingTarget, segment::Segment)
    push!(target.curves, segment)
    return segment
end

function LineCableModels.BaseGeometry.draw(target::RecordingTarget, arc::Arc)
    push!(target.curves, arc)
    return arc
end

@testset "BaseGeometry" begin
    @testset "circle arcs follow the placement rotation" begin
        for φ in (0.0, 0.7, -π / 3)
            circle = Circular(2.0e-3, Placement(1.0e-3, -3.0e-3, φ))
            contour = Contour(circle)
            @test length(contour.outer) == 4
            @test isempty(contour.holes)
            for (k, arc) in enumerate(contour.outer)
                angle = circle.at.φ + (k - 1) * π / 2
                @test arc isa Arc
                @test arc.r == circle.r
                @test arc.span == π / 2
                @test (arc.at.x, arc.at.y, arc.at.φ) ==
                      (circle.at.x, circle.at.y, angle)
                @test all(isapprox.(arc(0),
                    (circle.at.x + circle.r * cos(angle),
                        circle.at.y + circle.r * sin(angle)); atol = 1e-15))
            end
        end
    end

    @testset "annulus arcs follow the placement rotation" begin
        annulus = Tubular(1.0e-3, 2.0e-3, Placement(3.0e-3, -1.0e-3, 0.7))
        contour = Contour(annulus)
        @test length(contour.outer) == 4
        @test length(contour.holes) == 1
        @test length(only(contour.holes)) == 4
        for (path, radius) in ((contour.outer, annulus.ro),
            (only(contour.holes), annulus.ri))
            for (k, arc) in enumerate(path)
                angle = annulus.at.φ + (k - 1) * π / 2
                @test arc isa Arc
                @test arc.r == radius
                @test arc.span == π / 2
                @test (arc.at.x, arc.at.y, arc.at.φ) ==
                      (annulus.at.x, annulus.at.y, angle)
            end
        end
    end

    @testset "sector paths and rotated corners" begin
        for φ in (0.0, 0.6)
            sector = LineCableModels.SectorShaped(
                1.0e-3, 3.0e-3, 1.2, 0, 0, Placement(2.0e-3, -4.0e-3, φ))
            contour = Contour(sector)
            @test length(contour.outer) == 4
            @test isempty(contour.holes)
            @test contour.outer[1] isa Arc
            @test contour.outer[2] isa Segment
            @test contour.outer[3] isa Arc
            @test contour.outer[4] isa Segment
            @test contour.outer[1].span == sector.span
            @test contour.outer[3].span == -sector.span
            corners = ((sector.ro, φ - sector.span / 2),
                (sector.ro, φ + sector.span / 2),
                (sector.ri, φ + sector.span / 2),
                (sector.ri, φ - sector.span / 2))
            for (k, (radius, angle)) in enumerate(corners)
                @test all(isapprox.(contour.outer[k](0),
                    (sector.at.x + radius * cos(angle),
                        sector.at.y + radius * sin(angle)); atol = 1e-15))
                @test all(isapprox.(contour.outer[k](1),
                    contour.outer[mod1(k + 1, 4)](0); atol = 1e-15))
            end
        end
        sector = LineCableModels.SectorShaped(0.0, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0))
        contour = Contour(sector)
        @test length(contour.outer) == 3
        @test isempty(contour.holes)
        @test contour.outer[1] isa Arc
        @test contour.outer[2] isa Segment
        @test contour.outer[3] isa Segment
        @test contour.outer[2](1) == (0.0, 0.0)
        for k in eachindex(contour.outer)
            @test all(isapprox.(contour.outer[k](1),
                contour.outer[mod1(k + 1, 3)](0); atol = 1e-15))
        end
        for ri in (0.0, 1.0e-3)
            at = Placement(2.0e-3, -4.0e-3, 0.6)
            full = Contour(LineCableModels.SectorShaped(ri, 3.0e-3, 2π, 0, 0, at))
            expected = iszero(ri) ? Contour(Circular(3.0e-3, at)) :
                       Contour(Tubular(ri, 3.0e-3, at))
            @test full.outer == expected.outer
            @test full.holes == expected.holes
        end
    end

    @testset "perforated contours and the three-core fill follow each placement" begin
        at = Placement(0.0, 0.0)
        shape = LineCableModels.PerforatedShape(Tubular(1.0e-3, 6.0e-3, at),
            [Circular(0.5e-3, Placement(3.0e-3, 0.0))])
        contour = Contour(shape)
        @test contour.outer == Contour(shape.outer).outer
        @test length(contour.holes) == 2
        @test contour.holes[1] == only(Contour(shape.outer).holes)
        @test contour.holes[2] == Contour(only(shape.holes)).outer

        copper = Material(:conductor, 1.7241e-8)
        polymer = Material(:insulator, 1.0e14, 2.3)
        air = material(kind = :insulator, rho = Inf)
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
        design = build(CableDesign, "three_cores", Enclosure(pipe, cores))
        fill = last(design.regions).shape
        contour = Contour(fill)
        @test contour.outer == Contour(fill.outer).outer
        @test length(contour.holes) == 3
        for (hole, angle) in zip(contour.holes, (0, 2π / 3, 4π / 3))
            @test length(hole) == 4
            for (k, arc) in enumerate(hole)
                start = angle + (k - 1) * π / 2
                @test arc isa Arc
                @test arc.at.x ≈ 3.5e-3 * cos(angle)
                @test arc.at.y ≈ 3.5e-3 * sin(angle)
                @test arc.r ≈ 3.0e-3
                @test arc.at.φ == start
                @test arc.span == π / 2
            end
        end
    end

    @testset "curve evaluation and floating types" begin
        at = Placement(2.0e-3, -1.0e-3, 0.7)
        for span in (1.2, -1.2)
            arc = Arc(at, 3.0e-3, span)
            for t in (0, 0.5, 1)
                angle = at.φ + t * span
                @test all(isapprox.(arc(t),
                    (at.x + arc.r * cos(angle), at.y + arc.r * sin(angle)); atol = 1e-15))
            end
        end
        segment = Segment((1.0e-3, 2.0e-3), (5.0e-3, -2.0e-3))
        for (t, point) in ((0, (1.0e-3, 2.0e-3)),
            (0.25, (2.0e-3, 1.0e-3)), (1, (5.0e-3, -2.0e-3)))
            @test all(isapprox.(segment(t), point; atol = 1e-15))
        end
        @test Curve{Float64} === Union{Segment{Float64}, Arc{Float64}, EllipticArc{Float64}}
        sector = LineCableModels.SectorShaped(1.0e-3, 3.0e-3, 1.2, 0, 0, at)
        @test eltype(Contour(sector).outer) === Curve{Float64}
        @test Segment((0, 1.0), (2.0, 3)).q == (2.0, 3.0)
        @test Arc(Placement(0.0, 0.0), 1, 0.5).span == 0.5
    end

    @testset "signed contour areas" begin
        for shape in (Circular(3.0e-3, Placement(1.0e-3, -2.0e-3, 0.4)),
            Tubular(1.0e-3, 3.0e-3, Placement(1.0e-3, -2.0e-3)),
            LineCableModels.SectorShaped(1.0e-3, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0)),
            LineCableModels.SectorShaped(0.0, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0)),
            LineCableModels.SectorShaped(1.0e-3, 3.0e-3, 1.2, 0, 0,
                Placement(2.0e-3, -4.0e-3, 0.6)))
            contour = Contour(shape)
            signed = Float64[]
            for path in (contour.outer, contour.holes...)
                points = [curve(t) for curve in path
                          for t in range(0, 1; length = 10_000)]
                push!(signed,
                    sum(points[k][1] * points[mod1(k + 1, length(points))][2] -
                        points[mod1(k + 1, length(points))][1] * points[k][2]
                    for k in eachindex(points)) / 2)
            end
            @test all(>(0), signed)
            @test isapprox(first(signed) - sum(signed[2:end]), area(shape); rtol = 1e-6)
        end
    end

    @testset "invalid curves and paths" begin
        open = Curve{Float64}[
        Segment(
            (0.0, 0.0), (1.0, 0.0))]
        empty = Curve{Float64}[]
        holes = Vector{Curve{Float64}}[]
        @test_throws DomainError Contour(open, holes)
        @test_throws DomainError Contour(empty, holes)
        @test_throws DomainError Segment((0.0, 0.0), (0.0, 0.0))
        @test_throws DomainError Arc(Placement(0.0, 0.0), 0.0, 1.0)
        @test_throws DomainError Arc(Placement(0.0, 0.0), 1.0, 0.0)
        @test_throws DomainError Arc(Placement(0.0, 0.0), 1.0, 2π + 0.1)
    end

    @testset "a circular layer of a reference adds its thickness to the radius inside" begin
        layers = [(name, placed.source.tag, placed.shape, placed.source.primitive.t)
                  for (name, problem) in REFERENCES
                  for placed in problem.system.regions
                  if placed.source.primitive isa Offset && placed.shape isa Tubular]
        coaxial = (:core_semicon_inner, :core_insulation, :core_semicon_outer,
            :sheath_bedding, :armour_jacket)
        milliken = (:binder, :semicon_inner, :xlpe, :semicon_outer, :bedding_inner,
            :bedding_outer, :foil, :jacket)
        pipe = (:a_insulation, :b_insulation, :c_insulation, :pipe, :jacket)
        @test [(name, tag) for (name, tag, _, _) in layers] ==
              [("two_insulated_wires", :core_insulation),
            ("two_insulated_wires", :core_insulation),
            (("coaxial_circular_strands", tag) for tag in coaxial)...,
            (("coaxial_rectangular_strands", tag) for tag in coaxial)...,
            (("milliken_solid_segments", tag) for tag in milliken)...,
            ("three_insulated_sectors", :jacket),
            (("three_cores_steel_pipe", tag) for tag in pipe)...]
        @test all(r_ex(shape) === r_in(shape) + t for (_, _, shape, t) in layers)
    end

    @testset "draw a design and a system" begin
        problem = only(problem
        for (name, problem) in REFERENCES
        if name == "coaxial_circular_strands")
        for subject in (only(problem.system.designs), problem.system)
            target = RecordingTarget(Union{Segment, Arc}[])
            result = draw(target, subject)
            contours = [Contour(placed.shape) for placed in subject.regions]
            expected = [curve for contour in contours
                        for path in (contour.outer, contour.holes...) for curve in path]
            @test length(result) == length(subject.regions)
            @test target.curves == expected
            @test length(target.curves) == sum(length(contour.outer) +
                      sum(length, contour.holes; init = 0) for contour in contours)
            for (entry, contour) in zip(result, contours)
                @test entry isa NamedTuple{(:outer, :holes)}
                @test entry.outer == contour.outer
                @test entry.holes == contour.holes
            end
        end
    end

    @testset "the apsides, support and lowest point of a curve along a direction" begin
        ellipse = EllipticArc(Placement(0, 0), 2.0e-3, 1.0e-3, 0, 2π)
        @test @inferred(apsides(ellipse, 0)) == (near = 0.0, far = 0.5)
        @test @inferred(apsides(ellipse, π / 2)) == (near = 0.25, far = 0.75)
        @test @inferred(apsides(Arc(Placement(0, 0), 1.0e-3, π / 2), π / 4)).near ≈ 0.5
        @test @inferred(apsides(Segment((0.0, 0.0), (1.0e-3, 1.0e-3)), π)) ==
              (near = 0.0, far = 1.0)
        segment = Segment((1.0e-3, -2.0e-3), (-3.0e-3, 4.0e-3))
        arc = Arc(Placement(1.0e-3, 2.0e-3, 0.0), 3.0e-3, π)
        elliptic = EllipticArc(
            Placement(1.0e-3, -2.0e-3, 0.3), 4.0e-3, 2.0e-3, 0, 2π, 0.5e-3)
        for φ in (0.4, 1.0, 2.5)
            c, s = cos(φ), sin(φ)
            h = hypot(4.0e-3 * cos(φ - 0.3), 2.0e-3 * sin(φ - 0.3))
            @test @inferred(support(segment, φ)) ≈
                  max(1.0e-3 * c - 2.0e-3 * s, -3.0e-3 * c + 4.0e-3 * s) rtol = 1e-12
            @test @inferred(support(arc, φ)) ≈ 1.0e-3 * c + 2.0e-3 * s + 3.0e-3 rtol = 1e-12
            @test @inferred(support(elliptic, φ)) ≈
                  1.0e-3 * c - 2.0e-3 * s + h + 0.5e-3 rtol = 1e-12
        end
        @test @inferred(lowest(segment)) == (1.0e-3, -2.0e-3)
        @test collect(@inferred(lowest(Arc(Placement(1.0e-3, 2.0e-3, π), 3.0e-3, π)))) ≈
              [1.0e-3, -1.0e-3] atol = 1e-15
        h = hypot(4.0e-3 * cos(3π / 2 - 0.3), 2.0e-3 * sin(3π / 2 - 0.3))
        @test @inferred(lowest(elliptic))[2] ≈ -2.0e-3 - h - 0.5e-3 atol = 1e-15
    end

    @testset "the clearance of a segment or an arc and an elliptic arc" begin
        upper = EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π)
        p, q, d, s, t = @inferred clearance(Segment((-30e-3, 0.0), (30e-3, 0.0)), upper)
        @test d == 0
        @test t ∈ (0.0, 1.0)
        p, q, d = clearance(Segment((0.0, 0.0), (0.0, 10e-3)), upper)
        @test d == 0
        @test all(abs.(p .- (0.0, 5e-3)) .<= 1e-15)
        @test all(abs.(q .- (0.0, 5e-3)) .<= 1e-15)
        above = Segment((-10e-3, 6e-3), (10e-3, 6e-3))
        p, q, d, s, t = clearance(above, upper)
        @test d ≈ 1e-3 rtol = 1e-12
        @test t ≈ 0.5
        @test @inferred(clearance(upper, above)) == (q, p, d, t, s)
        half = Arc(Placement(0, 12e-3, -π), 4e-3, π)
        p, q, d, s, t = @inferred clearance(half, upper)
        @test d ≈ 3e-3 rtol = 1e-12
        @test all(abs.(q .- (0.0, 5e-3)) .<= 1e-15)
        @test @inferred(clearance(upper, half)) == (q, p, d, t, s)
        @test clearance(Arc(Placement(0, 12e-3, -π), 8e-3, π), upper)[3] == 0
    end

    @testset "a circle that crosses an elliptic arc twice gives both crossings" begin
        quarter = EllipticArc(Placement(0, 0), 12e-3, 7e-3, 0, π / 2)
        circle = Arc(Placement(10e-3, 2.2e-3), 1.3e-3, 2π)
        crossings = [(s, t) for (s, t, d) in stationary(circle, quarter) if d == 0]
        @test length(crossings) == 2
        for (s, t) in crossings
            @test all(abs.(circle(s) .- quarter(t)) .<= 1e-15)
        end
        @test [(t, s) for (s, t, d) in stationary(quarter, circle) if d == 0] == crossings
    end

    @testset "the clearance of two elliptic arcs of one ellipse" begin
        at = Placement(-0.00059794295776892294, -0.00069360917295612293, -1.8835078656211701)
        a, b = 0.025493804607145745, 0.0034161657108289691
        e = EllipticArc(at, a, b, -1.3060388229981847, 0.29299243356178317,
            0.00035255212983780062)
        f = EllipticArc(at, a, b, -3.1025237020383027, -2.933366926794454,
            0.0004067968507438287)
        p, q, d, s, t = @inferred clearance(e, f)
        @test d ≈ 0.006529847843022441 rtol = 1e-12
        @test (p, q) == (e(s), f(t))
        @test hypot((p .- q)...) ≈ d rtol = 1e-12
        deep = EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0.2, π - 0.4, -2e-3)
        other = EllipticArc(Placement(0, 0), 20e-3, 5e-3, π + 0.2, π - 0.4, 0.0)
        @test_throws DomainError clearance(deep, other)
        @test_throws "least radius of curvature" clearance(deep, other)
        @test_throws "needs one ellipse" clearance(other,
            EllipticArc(Placement(1e-3, 0), 20e-3, 5e-3, 0.2, π - 0.4))
    end

    @testset "the clearance of every pair of curves" begin
        curves = (
            Segment((-30e-3, 9e-3), (30e-3, 9e-3)), Arc(Placement(0, 12e-3, -π), 4e-3, π),
            EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π))
        widths = [0 0 4e-3; 0 0 3e-3; 4e-3 3e-3 0]
        for (i, a) in enumerate(curves), (j, b) in enumerate(curves)

            @test clearance(a, b)[3] ≈ widths[i, j] atol = 1e-15
        end
    end

    @testset "the overlap of two angular intervals, and of two curves of two kinds" begin
        overlap = LineCableModels.BaseGeometry.overlap
        interval = LineCableModels.BaseGeometry.ClosedInterval
        gap = overlap(interval(0.0, 1.0), interval(2.0, 3.0))
        @test isempty(gap)
        @test (LineCableModels.BaseGeometry.leftendpoint(gap),
            LineCableModels.BaseGeometry.rightendpoint(gap)) == (2.0, 1.0)
        @test extrema(overlap(interval(0.0, 2.0), interval(0.5, 1.0))) == (0.5, 1.0)
        @test extrema(overlap(interval(5.5, 7.0), interval(0.2, 0.6))) ==
              (0.2 + 2π, 0.6 + 2π)
        # The starts of the intervals lie two turns apart.
        @test extrema(overlap(interval(13.0, 14.0), interval(0.5, 1.5))) == (0.5 + 4π, 14.0)
        # The middle of the common range of two concentric arcs moves at half the rate of the
        # start of the first. A start of zero gives the derivative 0.5 too.
        middle = φ -> begin
            common = overlap(Arc(Placement(0, 0, φ), 2.0e-3, π / 2),
                Arc(Placement(0, 0, π / 4), 3.0e-3, π / 2))
            (LineCableModels.BaseGeometry.leftendpoint(common) +
             LineCableModels.BaseGeometry.rightendpoint(common)) / 2
        end
        @test ForwardDiff.derivative(middle, 0.0) == 0.5
        arc = Arc(Placement(0, 0), 2.0e-3, π / 2)
        elliptic = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2)
        @test_throws DomainError overlap(arc, elliptic)
        @test_throws "of one center or of one ellipse" overlap(
            Segment((0.0, 0.0), (1.0e-3, 0.0)), arc)
    end

    @testset "a bracket halved to adjacent parameters" begin
        lo, hi = @inferred LineCableModels.BaseGeometry.bisect(x -> x < 0.3, 0.0, 1.0)
        @test lo < 0.3 <= hi
        @test nextfloat(lo) == hi
    end

    # A fresh process reads the inference before any other call has compiled the curves.
    @testset "the crossings of the carriers of two curves" begin
        # The lines of two segments meet at one point, where the discriminant is zero.
        @test vertex(Segment((0.0, 0.0), (2.0, 0.0)), Segment((1.0, -1.0), (1.0, 1.0))) ==
              (p = (1.0, 0.0), q = (1.0, 0.0), s = (0.5, 0.5), Δ = 0.0)
        # A line that crosses a circle gives two points, and a tangent line gives one. Where the
        # line misses the circle, both points are the foot of the normal from the center.
        circle = Arc(Placement(0.0, 0.0, 0.0), 1.0, Float64(π))
        @test vertex(Segment((-2.0, 0.0), (2.0, 0.0)), circle) ==
              (p = (-1.0, 0.0), q = (1.0, 0.0), s = (0.25, 0.75), Δ = 0.0625)
        @test vertex(Segment((-1.0, 1.0), (1.0, 1.0)), circle) ==
              (p = (0.0, 1.0), q = (0.0, 1.0), s = (0.5, 0.5), Δ = 0.0)
        @test vertex(Segment((-1.0, 2.0), (1.0, 2.0)), circle) ==
              (p = (0.0, 2.0), q = (0.0, 2.0), s = (0.5, 0.5), Δ = -0.75)
        # The parameters of an arc's record are those of the points on the arc.
        @test vertex(circle, Segment((-2.0, 0.0), (2.0, 0.0))).s == (1.0, 0.0)
        # Circles that cross give two points. Circles that touch, outside or inside, give one
        # point, and circles apart give the point of the line of centers on the radical axis.
        crossing = vertex(circle, Arc(Placement(1.0, 0.0, 0.0), 1.0, Float64(π)))
        @test (crossing.p, crossing.q, crossing.Δ) ==
              ((0.5, sqrt(0.75)), (0.5, -sqrt(0.75)), 0.75)
        @test all(crossing.s .≈ (1 / 3, 5 / 3))
        @test vertex(circle, Arc(Placement(3.0, 0.0, 0.0), 2.0, Float64(π))) ==
              (p = (1.0, 0.0), q = (1.0, 0.0), s = (0.0, 0.0), Δ = 0.0)
        @test vertex(Arc(Placement(0.0, 0.0, 0.0), 2.0, Float64(π)),
            Arc(Placement(1.0, 0.0, 0.0), 1.0, Float64(π))) ==
              (p = (2.0, 0.0), q = (2.0, 0.0), s = (0.0, 0.0), Δ = 0.0)
        @test vertex(circle, Arc(Placement(4.0, 0.0, 0.0), 1.0, Float64(π))) ==
              (p = (2.0, 0.0), q = (2.0, 0.0), s = (0.0, 0.0), Δ = -3.0)
        # The carriers of an elliptic arc are no conic, in both orders.
        ellipse = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π)
        chord = Segment((-3.0e-3, 0.0), (3.0e-3, 0.0))
        message = "the carriers of an elliptic arc and its neighbour cross at no point of a conic"
        @test_throws message vertex(ellipse, chord)
        @test_throws message vertex(chord, ellipse)
    end

    @testset "consecutive curves are tangent where their directions agree" begin
        # The fillets of a sector meet its arc and its sides tangentially, and the quarters
        # of a circle meet each other so.
        filleted = Contour(LineCableModels.SectorShaped(
            0.0, 3.0e-3, 2π / 3, 0.0, 0.3e-3, Placement(0.0, 0.0))).outer
        @test all(istangent(filleted[k], filleted[mod1(k + 1, length(filleted))])
        for k in eachindex(filleted))
        quarters = Contour(Circular(2.0e-3)).outer
        @test all(istangent(quarters[k], quarters[mod1(k + 1, 4)]) for k in 1:4)
        @test @inferred(istangent(quarters[1], quarters[2]))
        # The corners of a rectangle, and the arc and side of a sharp sector, are not.
        edges = Contour(Rectangular(4.0e-3, 2.0e-3)).outer
        @test !any(istangent(edges[k], edges[mod1(k + 1, 4)]) for k in 1:4)
        sharp = Contour(LineCableModels.SectorShaped(
            1.0e-3, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0))).outer
        @test !istangent(sharp[1], sharp[2])
    end

    @testset "a curve within the region of a contour" begin
        # A square of 8 mm with a round hole of 2 mm in radius at its center.
        square = Contour(Rectangular(8.0e-3, 8.0e-3)).outer
        contour = Contour(square, [Contour(Circular(2.0e-3)).outer])
        @test @inferred(Segment((-3.0e-3, 3.0e-3), (3.0e-3, 3.0e-3)) ⊆ contour)
        @test Arc(Placement(0.0, 0.0), 3.0e-3, 2π) ⊆ contour
        # A curve that touches the curves of the contour or runs along them lies within.
        @test Segment((-3.0e-3, 2.0e-3), (3.0e-3, 2.0e-3)) ⊆ contour
        @test Arc(Placement(0.0, 0.0), 2.0e-3, π) ⊆ contour
        @test square[1] ⊆ contour
        # It lies outside across the hole, inside the hole and past the square.
        @test !(Segment((-3.0e-3, 0.0), (3.0e-3, 0.0)) ⊆ contour)
        @test !(Segment((-3.0e-3, 1.0e-3), (3.0e-3, 1.0e-3)) ⊆ contour)
        @test !(Arc(Placement(0.0, 0.0), 1.0e-3, 2π) ⊆ contour)
        @test !(Segment((0.0, 3.0e-3), (0.0, 5.0e-3)) ⊆ contour)
        @test !(Arc(Placement(0.0, 0.0), 4.5e-3, 2π) ⊆ contour)
    end

    @testset "the piece of a curve between two parameters" begin
        for curve in (Segment((1.0e-3, 2.0e-3), (4.0e-3, -1.0e-3)),
            Arc(Placement(1.0e-3, -2.0e-3, 0.3), 3.0e-3, -1.2),
            EllipticArc(Placement(0, 0, 0.2), 4.0e-3, 2.0e-3, 0.1, 1.5, 0.3e-3))
            piece = @inferred curve(0.25, 0.75)
            for τ in (0, 0.5, 1)
                @test all(abs.(piece(τ) .- curve(0.25 + 0.5τ)) .<= 1e-15)
            end
        end
    end

    @testset "the region common to two contours" begin
        square = Contour(Rectangular(4.0e-3, 4.0e-3))
        moved = Contour(Rectangular(4.0e-3, 4.0e-3, Placement(2.0e-3, 2.0e-3)))
        @test area(@inferred(square ∩ moved)) ≈ 4.0e-6 rtol = 1e-12
        @test area(moved ∩ square) ≈ 4.0e-6 rtol = 1e-12
        # A circle about the middle of a side leaves half of its disk.
        @test area(square ∩ Contour(Circular(1.0e-3, Placement(2.0e-3, 0)))) ≈
              π * 1.0e-6 / 2 rtol = 1e-12
        # A region inside the other is the common region, and so is a region with itself.
        disk = Contour(Circular(1.0e-3))
        @test area(square ∩ disk) ≈ π * 1.0e-6 rtol = 1e-12
        @test area(disk ∩ square) ≈ π * 1.0e-6 rtol = 1e-12
        @test area(square ∩ square) ≈ 16.0e-6 rtol = 1e-12
        # The circle that touches the four sides is the common region.
        @test area(square ∩ Contour(Circular(2.0e-3))) ≈ 4π * 1.0e-6 rtol = 1e-12
        @test isempty((square ∩ Contour(Circular(1.0e-3, Placement(10.0e-3, 0)))).outer)
        # A bar across the two arms of a U has two regions in common with it.
        U = Contour(LineCableModels.DataModel.Polygonal([(0.0, 0.0), (6.0e-3, 0.0),
            (6.0e-3, 4.0e-3), (4.0e-3, 4.0e-3), (4.0e-3, 1.0e-3), (2.0e-3, 1.0e-3),
            (2.0e-3, 4.0e-3), (0.0, 4.0e-3)]))
        bar = Contour(Rectangular(8.0e-3, 1.0e-3, Placement(3.0e-3, 3.0e-3)))
        @test_throws DomainError U ∩ bar
    end

    @testset "the cells of a power diagram" begin
        # A central wire of radius a and six wires around it lie in the circle of radius
        # 3a. The cell of the central wire is the hexagon of apothem a.
        a = 1.0e-3
        y = [(0.0, 0.0); [(2a * cos(k * π / 3), 2a * sin(k * π / 3)) for k in 0:5]]
        outline = Contour(Circular(3a))
        cells = @inferred power_diagram(outline, y, zeros(7))
        @test area(cells[1]) ≈ 2sqrt(3) * a^2 rtol = 1e-12
        @test all(area(cells[k]) ≈ area(cells[2]) for k in 3:7)
        @test sum(area, cells) ≈ area(outline) rtol = 1e-12
        # The weight w of the central site moves each of its faces outward by w / 4a.
        heavy = power_diagram(outline, y, [0.4e-6; zeros(6)])
        @test area(heavy[1]) ≈ 2sqrt(3) * (a + 0.4e-6 / 4a)^2 rtol = 1e-12
        @test sum(area, heavy) ≈ area(outline) rtol = 1e-12
        # A site of a weight low enough has no cell.
        gone = power_diagram(outline, y, [-10.0e-6; zeros(6)])
        @test isempty(gone[1].outer)
        @test sum(area, gone[2:end]) ≈ area(outline) rtol = 1e-12
    end

    @testset "a line that crosses a side beside the end of an arc cuts the region in two" begin
        # The line crosses a side of the sector 3.9 nm from the foot of the start of the
        # bore's arc on it. Each half of the plane leaves one part of the sector.
        sector = Contour(LineCableModels.DataModel.SectorShaped(
            5.9e-3, 20.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0)))
        p,
        q = (-0.04145645494803077, 0.03032244924832944),
        (0.046988238828033005, -0.020741118511675087)
        o, reach,
        φ = (0.002765891940001119, 0.004790665368327178), 0.05106356776000446,
        -0.5235987755982997
        halves = (
            Contour(Curve{Float64}[Segment(p, q), Arc(Placement(o[1], o[2], φ), reach, π)],
                Vector{Curve{Float64}}[]),
            Contour(
                Curve{Float64}[Segment(q, p), Arc(Placement(o[1], o[2], φ + π), reach, π)],
                Vector{Curve{Float64}}[]))
        @test sum(half -> area(sector ∩ half), halves) ≈ area(sector) rtol = 1e-12
    end

    @testset "a point on the chord of an arc lies in the region of its circle" begin
        # The circle has a radius of 5 mm, and the vertical line at -3 mm crosses it at
        # ±4 mm. On that line, the point at -2 mm lies on the chord of a quarter of the
        # circle. That quarter turns half a revolution about the point.
        disk = Contour(Circular(5.0e-3))
        @test all(x -> (x, -2.0e-3) in disk, (
            prevfloat(-3.0e-3), -3.0e-3, nextfloat(-3.0e-3)))
        # A central wire has courses of 6 and 12 wires around it. In the circle around
        # them, their cells have faces on that line. The central cell is the hexagon of
        # apothem a.
        a = 1.0e-3
        y = [(0.0, 0.0);
             [(2a * L * cos(k * π / 3L), 2a * L * sin(k * π / 3L)) for L in 1:2
              for k in 0:(6L - 1)]]
        cells = power_diagram(Contour(Circular(5a)), y, fill(a^2, 19))
        @test area(cells[1]) ≈ 2sqrt(3) * a^2 rtol = 1e-12
        @test sum(area, cells) ≈ π * (5a)^2 rtol = 1e-12
    end

    @testset "the directional support of a contour infers in a fresh process" begin
        script = "using LineCableModels; " *
                 "using LineCableModels.BaseGeometry: Contour, support; " *
                 "using LineCableModels.DataModel: SectorShaped; " *
                 "println(only(Base.return_types(support, (Contour{Float64}, Float64)))); " *
                 "println(only(Base.return_types(support, (SectorShaped{Float64}, Float64))))"
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
        @test readlines(command) == ["Float64", "Float64"]
    end
end
