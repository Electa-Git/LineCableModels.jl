using LineCableModels.BaseGeometry: Segment, Arc, EllipticArc, Curve, Contour, draw,
                                    apsides, istangent, stationary,
                                    power_diagram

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
            @test length(first(contour.paths)) == 4
            @test isempty(contour.paths[2:end])
            for (k, arc) in enumerate(first(contour.paths))
                angle = circle.at.φ + (k - 1) * π / 2
                @test arc isa Arc
                @test arc.r == circle.r
                @test arc.span == π / 2
                @test (arc.at.x, arc.at.y, arc.at.φ) ==
                      (circle.at.x, circle.at.y, angle)
                @test isapprox(arc(0), circle.at(0) + circle.r * cis(angle); atol = 1e-15)
            end
        end
    end

    @testset "annulus arcs follow the placement rotation" begin
        annulus = Tubular(1.0e-3, 2.0e-3, Placement(3.0e-3, -1.0e-3, 0.7))
        contour = Contour(annulus)
        @test length.(contour.paths) == [4, 4]
        # The outer path runs counterclockwise and the hole clockwise, both from the rotation.
        for (path, radius, σ) in zip(contour.paths, (annulus.ro, annulus.ri), (1, -1))
            for (k, arc) in enumerate(path)
                angle = annulus.at.φ + σ * (k - 1) * π / 2
                @test arc isa Arc
                @test arc.r == radius
                @test arc.span == σ * π / 2
                @test (arc.at.x, arc.at.y) == (annulus.at.x, annulus.at.y)
                @test σ == 1 ? arc.at.φ == angle :
                      isapprox(cis(arc.at.φ), cis(angle); atol = 1e-14)
            end
        end
    end

    @testset "sector paths and rotated corners" begin
        for φ in (0.0, 0.6)
            sector = LineCableModels.SectorShaped(
                1.0e-3, 3.0e-3, 1.2, 0, 0, Placement(2.0e-3, -4.0e-3, φ))
            contour = Contour(sector)
            @test length(first(contour.paths)) == 4
            @test isempty(contour.paths[2:end])
            @test first(contour.paths)[1] isa Arc
            @test first(contour.paths)[2] isa Segment
            @test first(contour.paths)[3] isa Arc
            @test first(contour.paths)[4] isa Segment
            @test first(contour.paths)[1].span == sector.span
            @test first(contour.paths)[3].span == -sector.span
            corners = ((sector.ro, φ - sector.span / 2),
                (sector.ro, φ + sector.span / 2),
                (sector.ri, φ + sector.span / 2),
                (sector.ri, φ - sector.span / 2))
            for (k, (radius, angle)) in enumerate(corners)
                @test isapprox(first(contour.paths)[k](0),
                    sector.at(0) + radius * cis(angle); atol = 1e-15)
                @test isapprox(first(contour.paths)[k](1),
                    first(contour.paths)[mod1(k + 1, 4)](0); atol = 1e-15)
            end
        end
        sector = LineCableModels.SectorShaped(0.0, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0))
        contour = Contour(sector)
        @test length(first(contour.paths)) == 3
        @test isempty(contour.paths[2:end])
        @test first(contour.paths)[1] isa Arc
        @test first(contour.paths)[2] isa Segment
        @test first(contour.paths)[3] isa Segment
        @test first(contour.paths)[2](1) == 0
        for k in eachindex(first(contour.paths))
            @test isapprox(first(contour.paths)[k](1),
                first(contour.paths)[mod1(k + 1, 3)](0); atol = 1e-15)
        end
        for ri in (0.0, 1.0e-3)
            at = Placement(2.0e-3, -4.0e-3, 0.6)
            full = Contour(LineCableModels.SectorShaped(ri, 3.0e-3, 2π, 0, 0, at))
            expected = iszero(ri) ? Contour(Circular(3.0e-3, at)) :
                       Contour(Tubular(ri, 3.0e-3, at))
            @test first(full.paths) == first(expected.paths)
            @test full.paths[2:end] == expected.paths[2:end]
        end
    end

    @testset "perforated contours and the three-core fill follow each placement" begin
        at = Placement(0.0, 0.0)
        shape = LineCableModels.PerforatedShape(Tubular(1.0e-3, 6.0e-3, at),
            [Circular(0.5e-3, Placement(3.0e-3, 0.0))])
        contour = Contour(shape)
        @test first(contour.paths) == first(Contour(shape.outer).paths)
        @test length(contour.paths[2:end]) == 2
        @test contour.paths[2] == Contour(shape.outer).paths[2]
        @test contour.paths[3] == first(reverse(Contour(only(shape.holes))).paths)

        copper = Material(:conductor; electric = (; rho = 1.7241e-8))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        air = Material(:insulator; electric = (; rho = Inf))
        strands = helical.(
            repeat(Solid(:core_wires, Circular(0.5e-3), copper),
                CircularPattern(6; r = 1.0e-3)),
            LayRatio(12), 1.0e-3)
        conductor = Terminal(:core,
            Stranded(:core_fill, Circular(1.5e-3), air,
                [Solid(:core_centre, Circular(0.5e-3), copper); strands]))
        main = Solid(:core_insulation, offset(conductor, 1.0e-3), polymer)
        member = Group(conductor, main,
            Terminal(:screen, Solid(:core_screen, offset(main, 0.5e-3), copper)))
        design = build(CableDesign, "three_cores",
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer,
                repeat(member, CircularPattern(3; r = 3.5e-3))))
        fill = last(regions(design)).shape
        contour = Contour(fill)
        @test first(contour.paths) == first(Contour(fill.outer).paths)
        @test length(contour.paths[2:end]) == 3
        for (hole, angle) in zip(contour.paths[2:end], (0, 2π / 3, 4π / 3))
            @test length(hole) == 4
            for (k, arc) in enumerate(hole)
                start = angle - (k - 1) * π / 2
                @test arc isa Arc
                @test arc.at.x ≈ 3.5e-3 * cos(angle)
                @test arc.at.y ≈ 3.5e-3 * sin(angle)
                @test arc.r ≈ 3.0e-3
                @test cis(arc.at.φ) ≈ cis(start) atol = 1e-14
                @test arc.span == -π / 2
            end
        end
    end

    @testset "curve evaluation and floating types" begin
        at = Placement(2.0e-3, -1.0e-3, 0.7)
        for span in (1.2, -1.2)
            arc = Arc(at, 3.0e-3, span)
            for t in (0, 0.5, 1)
                angle = at.φ + t * span
                @test isapprox(arc(t), at(0) + arc.r * cis(angle); atol = 1e-15)
            end
        end
        segment = Segment(complex(1.0e-3, 2.0e-3), complex(5.0e-3, -2.0e-3))
        for (t, point) in ((0, 1.0e-3 + 2.0e-3im),
            (0.25, 2.0e-3 + 1.0e-3im), (1, 5.0e-3 - 2.0e-3im))
            @test isapprox(segment(t), point; atol = 1e-15)
        end
        @test Curve{Float64} === Union{Segment{Float64}, Arc{Float64}, EllipticArc{Float64}}
        sector = LineCableModels.SectorShaped(1.0e-3, 3.0e-3, 1.2, 0, 0, at)
        @test eltype(first(Contour(sector).paths)) === Curve{Float64}
        @test Segment(complex(0, 1.0), complex(2.0, 3)).q == 2.0 + 3.0im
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
            for path in contour.paths
                points = [curve(t) for curve in path
                          for t in range(0, 1; length = 10_000)]
                push!(signed,
                    sum(imag(conj(points[k]) * points[mod1(k + 1, length(points))])
                    for k in eachindex(points)) / 2)
            end
            @test first(signed) > 0 && all(<(0), signed[2:end])
            @test isapprox(sum(signed), area(shape); rtol = 1e-6)
        end
    end

    @testset "invalid curves and paths" begin
        open = Curve{Float64}[
        Segment(
            complex(0.0, 0.0), complex(1.0, 0.0))]
        empty = Curve{Float64}[]
        @test_throws DomainError Contour([open])
        @test_throws DomainError Contour([empty])
        @test_throws DomainError Segment(complex(0.0, 0.0), complex(0.0, 0.0))
        @test_throws DomainError Arc(Placement(0.0, 0.0), 0.0, 1.0)
        @test_throws DomainError Arc(Placement(0.0, 0.0), 1.0, 0.0)
        @test_throws DomainError Arc(Placement(0.0, 0.0), 1.0, 2π + 0.1)
    end

    @testset "a circular layer of a reference adds its thickness to the radius inside" begin
        layers = [(name, placed.tag, placed.shape)
                  for (name, problem) in REFERENCES
                  for placed in regions(problem.system)
                  if placed.shape isa Tubular]
        coaxial = (:core_semicon_inner, :core_insulation, :core_semicon_outer,
            :sheath_copper, :sheath_bedding, :armour_jacket)
        milliken = (:binder, :semicon_inner, :xlpe, :semicon_outer, :bedding_inner,
            :bedding_outer, :foil, :jacket)
        pipe = (:a_insulation, :b_insulation, :c_insulation, :pipe, :jacket)
        @test [(name, tag) for (name, tag, _) in layers] ==
              [("two_insulated_wires", :core_insulation),
            ("two_insulated_wires", :core_insulation),
            (("coaxial_circular_strands", tag) for tag in coaxial)...,
            (("coaxial_rectangular_strands", tag) for tag in coaxial)...,
            (("milliken_solid_segments", tag) for tag in milliken)...,
            ("three_insulated_sectors", :jacket),
            (("three_cores_steel_pipe", tag) for tag in pipe)...]
        # A layer around each of them starts at its outer radius, at two thicknesses.
        @test all(offset(shape, t) == Tubular(r_ex(shape), r_ex(shape) + t, shape.at)
        for (_, _, shape) in layers, t in (0.2e-3, 20.3e-3))
    end

    @testset "draw a design and a system" begin
        problem = only(problem
        for (name, problem) in REFERENCES
        if name == "coaxial_circular_strands")
        for subject in (only(problem.system.designs), problem.system)
            target = RecordingTarget(Union{Segment, Arc}[])
            result = draw(target, subject)
            contours = [Contour(placed.shape) for placed in regions(subject)]
            expected = [curve for contour in contours
                        for path in contour.paths for curve in path]
            @test length(result) == length(regions(subject))
            @test target.curves == expected
            @test length(target.curves) ==
                  sum(sum(length, contour.paths) for contour in contours)
            for (entry, contour) in zip(result, contours)
                @test entry == contour.paths
            end
        end
    end

    @testset "the support of a curve along a direction" begin
        segment = Segment(complex(1.0e-3, -2.0e-3), complex(-3.0e-3, 4.0e-3))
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
        ellipse = EllipticArc(Placement(0, 0), 2.0e-3, 1.0e-3, 0, 2π)
        @test @inferred(support(ellipse, 0)) == 2.0e-3
        @test @inferred(support(Arc(Placement(0, 0), 1.0e-3, π / 2), π / 4)) ≈ 1.0e-3
        @test @inferred(support(Segment(complex(0.0, 0.0), complex(1.0e-3, 1.0e-3)), π)) ==
              0
    end

    @testset "the least distance of a segment or an arc and an elliptic arc" begin
        least(a, b) = argmin(last, stationary(a, b))
        upper = EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π)
        s, t, d = least(Segment(-30e-3 + 0im, 30e-3 + 0im), upper)
        @test d <= 1e-15
        @test min(t, 1 - t) <= 1e-12
        axis = Segment(0.0im, 10e-3im)
        s, t, d = least(axis, upper)
        @test d <= 1e-15
        @test abs(axis(s) - 5e-3im) <= 1e-15
        @test abs(upper(t) - 5e-3im) <= 1e-15
        above = Segment(-10e-3 + 6e-3im, 10e-3 + 6e-3im)
        s, t, d = least(above, upper)
        @test d ≈ 1e-3 rtol = 1e-12
        @test t ≈ 0.5
        @test least(upper, above)[3] ≈ d rtol = 1e-12
        half = Arc(Placement(0, 12e-3, -π), 4e-3, π)
        s, t, d = least(half, upper)
        @test d ≈ 3e-3 rtol = 1e-12
        @test abs(upper(t) - 5e-3im) <= 1e-15
        @test least(Arc(Placement(0, 12e-3, -π), 8e-3, π), upper)[3] <= 1e-15
    end

    @testset "a circle that crosses an elliptic arc twice gives both crossings" begin
        quarter = EllipticArc(Placement(0, 0), 12e-3, 7e-3, 0, π / 2)
        circle = Arc(Placement(10e-3, 2.2e-3), 1.3e-3, 2π)
        crossings = [(s, t) for (s, t, d) in stationary(circle, quarter) if d == 0]
        @test length(crossings) == 2
        for (s, t) in crossings
            @test abs(circle(s) - quarter(t)) <= 1e-15
        end
        @test [(t, s) for (s, t, d) in stationary(quarter, circle) if d == 0] == crossings
    end

    @testset "the least distance of two elliptic arcs of one ellipse" begin
        at = Placement(-0.00059794295776892294, -0.00069360917295612293, -1.8835078656211701)
        a, b = 0.025493804607145745, 0.0034161657108289691
        e = EllipticArc(at, a, b, -1.3060388229981847, 0.29299243356178317,
            0.00035255212983780062)
        f = EllipticArc(at, a, b, -3.1025237020383027, -2.933366926794454,
            0.0004067968507438287)
        s, t, d = argmin(last, @inferred(stationary(e, f)))
        @test d ≈ 0.006529847843022441 rtol = 1e-12
        @test abs(e(s) - f(t)) ≈ d rtol = 1e-12
    end

    @testset "the least distance of every pair of curves" begin
        curves = (
            Segment(complex(-30e-3, 9e-3), complex(30e-3, 9e-3)), Arc(Placement(0, 12e-3, -π), 4e-3, π),
            EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π))
        widths = [0 0 4e-3; 0 0 3e-3; 4e-3 3e-3 0]
        for (i, a) in enumerate(curves), (j, b) in enumerate(curves)

            @test minimum(last, stationary(a, b)) ≈ widths[i, j] atol = 1e-15
        end
    end

    @testset "the crossings of two curves" begin
        # Every crossing is one of `points`, and each of them is found.
        meet(a,
            b,
            points;
            atol = 1e-15) = begin
            found = [a(s) for (s, _, d) in stationary(a, b) if d <= 1e-15]
            return all(z -> any(p -> abs(p - z) <= atol, points), found) &&
                   all(p -> any(z -> abs(p - z) <= atol, found), points)
        end
        circle = Arc(Placement(0.0, 0.0), 1.0, 2π)
        @test meet(Segment(0.0im, 2.0 + 0im), Segment(1.0 - 1im, 1.0 + 1im), [1])
        @test meet(Segment(-2.0 + 0im, 2.0 + 0im), circle, [-1, 1])
        @test meet(Segment(-1.0 + 1im, 1.0 + 1im), circle, [im])
        @test meet(Segment(-1.0 + 2im, 1.0 + 2im), circle, [])
        @test meet(circle, Arc(Placement(1.0, 0.0), 1.0, 2π),
            [0.5 - sqrt(0.75)im, 0.5 + sqrt(0.75)im])
        # Two circles that touch meet at a double root, found to the square root of the
        # rounding.
        @test meet(circle, Arc(Placement(3.0, 0.0), 2.0, 2π), [1]; atol = 1e-8)
        @test meet(circle, Arc(Placement(4.0, 0.0), 1.0, 2π), [])
        # A small circle touches a large one from outside. Every pair has the distance it
        # states: measured 2.2e-13 of the small radius. The last step of the zero once left
        # the bracket there, and a crossing was stated 0.08 of the radius from the large circle.
        small = Arc(Placement(0.3, -0.2, 4.722704259457301), 0.0015630226664144881, 2π)
        large = Arc(
            Placement(
                complex(0.3, -0.2) +
                (small.r + 0.6048363729436441) * cis(5.575869214337025),
                5.587764125380169), 0.6048363729436441, 2π)
        @test all(abs(abs(large(t) - small(s)) - d) <= 1e-11 * small.r
        for (s, t, d) in stationary(small, large))
    end

    @testset "consecutive curves are tangent where their directions agree" begin
        # The fillets of a sector meet its arc and its sides tangentially, and the quarters
        # of a circle meet each other so.
        filleted = first(Contour(LineCableModels.SectorShaped(
            0.0, 3.0e-3, 2π / 3, 0.0, 0.3e-3, Placement(0.0, 0.0))).paths)
        @test all(istangent(filleted[k], filleted[mod1(k + 1, length(filleted))])
        for k in eachindex(filleted))
        quarters = first(Contour(Circular(2.0e-3)).paths)
        @test all(istangent(quarters[k], quarters[mod1(k + 1, 4)]) for k in 1:4)
        @test @inferred(istangent(quarters[1], quarters[2]))
        # The corners of a rectangle, and the arc and side of a sharp sector, are not.
        edges = first(Contour(Rectangular(4.0e-3, 2.0e-3)).paths)
        @test !any(istangent(edges[k], edges[mod1(k + 1, 4)]) for k in 1:4)
        sharp = first(Contour(LineCableModels.SectorShaped(
            1.0e-3, 3.0e-3, 1.2, 0, 0, Placement(0.0, 0.0))).paths)
        @test !istangent(sharp[1], sharp[2])
    end

    @testset "a curve within the region of a contour" begin
        # A square of 8 mm with a round hole of 2 mm in radius at its center.
        square = first(Contour(Rectangular(8.0e-3, 8.0e-3)).paths)
        contour = Contour([square, first(reverse(Contour(Circular(2.0e-3))).paths)])
        @test @inferred(Segment(complex(-3.0e-3, 3.0e-3), complex(3.0e-3, 3.0e-3)) ⊆
                        contour)
        @test Arc(Placement(0.0, 0.0), 3.0e-3, 2π) ⊆ contour
        # A curve that touches the curves of the contour or runs along them lies within.
        @test Segment(complex(-3.0e-3, 2.0e-3), complex(3.0e-3, 2.0e-3)) ⊆ contour
        @test Arc(Placement(0.0, 0.0), 2.0e-3, π) ⊆ contour
        @test square[1] ⊆ contour
        # It lies outside across the hole, inside the hole and past the square.
        @test !(Segment(complex(-3.0e-3, 0.0), complex(3.0e-3, 0.0)) ⊆ contour)
        @test !(Segment(complex(-3.0e-3, 1.0e-3), complex(3.0e-3, 1.0e-3)) ⊆ contour)
        @test !(Arc(Placement(0.0, 0.0), 1.0e-3, 2π) ⊆ contour)
        @test !(Segment(complex(0.0, 3.0e-3), complex(0.0, 5.0e-3)) ⊆ contour)
        @test !(Arc(Placement(0.0, 0.0), 4.5e-3, 2π) ⊆ contour)
    end

    @testset "the piece of a curve between two parameters" begin
        for curve in (Segment(complex(1.0e-3, 2.0e-3), complex(4.0e-3, -1.0e-3)),
            Arc(Placement(1.0e-3, -2.0e-3, 0.3), 3.0e-3, -1.2),
            EllipticArc(Placement(0, 0, 0.2), 4.0e-3, 2.0e-3, 0.1, 1.5, 0.3e-3))
            piece = @inferred curve(0.25, 0.75)
            for τ in (0, 0.5, 1)
                @test abs(piece(τ) - curve(0.25 + 0.5τ)) <= 1e-15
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
        @test isempty((square ∩ Contour(Circular(1.0e-3, Placement(10.0e-3, 0)))).paths)
        # A bar across the two arms of a U has two regions in common with it.
        U = Contour(LineCableModels.DataModel.Polygonal([(0.0, 0.0), (6.0e-3, 0.0),
            (6.0e-3, 4.0e-3), (4.0e-3, 4.0e-3), (4.0e-3, 1.0e-3), (2.0e-3, 1.0e-3),
            (2.0e-3, 4.0e-3), (0.0, 4.0e-3)]))
        bar = Contour(Rectangular(8.0e-3, 1.0e-3, Placement(3.0e-3, 3.0e-3)))
        @test_throws DomainError U ∩ bar
    end

    # The holes of both contours bound the common region. Areas are in closed form, or the
    # difference of two regions with no hole.
    @testset "the region common to two contours with holes" begin
        tube = Contour(Tubular(1.0e-3, 2.0e-3))
        ring = π * 3.0e-6
        for other in (Contour(Circular(3.0e-3)), Contour(Rectangular(6.0e-3, 6.0e-3)), tube)
            for common in (tube ∩ other, other ∩ tube)
                @test length(common.paths) == 2
                @test area(common) ≈ ring rtol = 1e-12
                @test area(first(common.paths)) > 0 > area(last(common.paths))
            end
        end
        # A half-plane through the center leaves half of the ring, one path.
        half = Contour(Rectangular(3.0e-3, 6.0e-3, Placement(1.5e-3, 0)))
        @test length(@inferred(tube ∩ half).paths) == 1
        @test area(tube ∩ half) ≈ ring / 2 rtol = 1e-12
        @test area(half ∩ tube) ≈ ring / 2 rtol = 1e-12
        # Two rings about one center, and a disk on a ring.
        wide = Contour(Tubular(1.5e-3, 3.0e-3))
        @test area(tube ∩ wide) ≈ π * (4 - 2.25) * 1.0e-6 rtol = 1e-12
        @test area(Contour(Circular(1.5e-3)) ∩ tube) ≈ π * 1.25e-6 rtol = 1e-12
        # A disk within the hole, and the disk of the hole itself, have no point in common
        # with the ring but the hole's own circle.
        @test isempty((tube ∩ Contour(Circular(0.5e-3))).paths)
        @test isempty((tube ∩ Contour(Circular(1.0e-3))).paths)
        @test isempty((Contour(Circular(1.0e-3)) ∩ tube).paths)
        # A strip that reaches the hole from one side, against the disks of the two radii.
        strip = Contour(Rectangular(3.0e-3, 1.0e-3, Placement(1.5e-3, 0)))
        @test area(tube ∩ strip) ≈
              area(Contour(Circular(2.0e-3)) ∩ strip) -
              area(Contour(Circular(1.0e-3)) ∩ strip) rtol = 1e-12
        # A strip clear of the hole meets the ring as it meets the disk.
        chord = Contour(Rectangular(6.0e-3, 0.4e-3, Placement(0, 1.4e-3)))
        @test area(tube ∩ chord) ≈ area(Contour(Circular(2.0e-3)) ∩ chord) rtol = 1e-12
        # A strip across the hole has two regions in common with the ring.
        @test_throws DomainError tube ∩ Contour(Rectangular(6.0e-3, 1.0e-3))
    end

    @testset "the cells of a power diagram" begin
        # A central wire of radius a and six wires around it lie in the circle of radius
        # 3a. The cell of the central wire is the hexagon of apothem a.
        a = 1.0e-3
        y = [0.0im; [2a * cis(k * π / 3) for k in 0:5]]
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
        @test isempty(gone[1].paths)
        @test sum(area, gone[2:end]) ≈ area(outline) rtol = 1e-12
    end

    @testset "a line that crosses a side beside the end of an arc cuts the region in two" begin
        # The line crosses a side of the sector 3.9 nm from the foot of the start of the
        # bore's arc on it. Each half of the plane leaves one part of the sector.
        sector = Contour(LineCableModels.DataModel.SectorShaped(
            5.9e-3, 20.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0)))
        p,
        q = complex(-0.04145645494803077, 0.03032244924832944),
        complex(0.046988238828033005, -0.020741118511675087)
        o, reach,
        φ = complex(0.002765891940001119, 0.004790665368327178), 0.05106356776000446,
        -0.5235987755982997
        halves = (
            Contour([Curve{Float64}[Segment(p, q), Arc(Placement(o, φ), reach, π)]]),
            Contour([
                Curve{Float64}[Segment(q, p), Arc(Placement(o, φ + π), reach, π)]]))
        @test sum(half -> area(sector ∩ half), halves) ≈ area(sector) rtol = 1e-12
    end

    @testset "a point on the chord of an arc lies in the region of its circle" begin
        # The circle has a radius of 5 mm, and the vertical line at -3 mm crosses it at
        # ±4 mm. On that line, the point at -2 mm lies on the chord of a quarter of the
        # circle. That quarter turns half a revolution about the point.
        disk = Contour(Circular(5.0e-3))
        @test all(x -> complex(x, -2.0e-3) in disk, (
            prevfloat(-3.0e-3), -3.0e-3, nextfloat(-3.0e-3)))
        # A central wire has courses of 6 and 12 wires around it. In the circle around
        # them, their cells have faces on that line. The central cell is the hexagon of
        # apothem a.
        a = 1.0e-3
        y = [0.0im; [2a * L * cis(k * π / 3L) for L in 1:2 for k in 0:(6L - 1)]]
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
