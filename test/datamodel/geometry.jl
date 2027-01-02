using LineCableModels.DataModel: SectorShaped, Elliptic, Polygonal, ArcPolygon
using LineCableModels.BaseGeometry: Curve, Segment, Arc, EllipticArc, Contour, parallel,
                                    istangent, stationary,
                                    dimension, turn, apsides, winding,
                                    moment

@testset "DataModel geometry" begin
    @testset "mapping scales real fields" begin
        placement = Placement(1.0, -2.0, 0.25)
        mapped = map(x -> 2x, placement)
        @test (mapped.x, mapped.y, mapped.φ) == (2.0, -4.0, 0.5)
        circle = map(x -> 2x, Circular(1.5e-3, placement))
        @test circle.r == 3.0e-3
        @test (circle.at.x, circle.at.y, circle.at.φ) == (2.0, -4.0, 0.5)
        pattern = CircularPattern(6; r = 1.0e-3, start_angle = 0.25, span = π,
            gap_frac = 0.1)
        mapped = map(x -> 2x, pattern)
        @test (mapped.n, mapped.r, mapped.start_angle, mapped.span, mapped.gap_frac) ==
              (6, 2.0e-3, 0.5, 2π, 0.2)
    end

    @testset "the layer around a circle or an annulus is an annulus" begin
        inner = offset(Circular(1.5e-3), 1.0e-3)
        @test (r_in(inner), r_ex(inner)) == (1.5e-3, 2.5e-3)
        outer = offset(inner, 2.0e-3)
        @test r_ex(outer) ≈ 4.5e-3
        # The layer around a part is the layer around its outline.
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        @test offset(Solid(:core, Circular(1.5e-3), copper), 1.0e-3) == inner
        @test_throws DomainError offset(Circular(1.5e-3), -1.0e-3)
        @test_throws DomainError offset(Circular(1.5e-3), Inf)
    end

    @testset "a circular layer has the outline of the generic offset" begin
        place = Placement(0.013, -0.7, 0.4)
        probed = (Circular(2.0e-3), Circular(2.0e-3, place), Tubular(1.0e-3, 3.0e-3, place))
        for inner in probed, t in (1.0e-4, 7.0e-4, 2.5e-3)

            layer = offset(inner, t)
            general = invoke(offset, Tuple{LineCableModels.AbstractShape, Real}, inner, t)
            @test layer isa Tubular
            a, b = Contour(layer), Contour(general)
            @test length.(a.paths) == length.(b.paths) == [4, 4]
            curves = [(c, d)
                      for (p, q) in zip(a.paths, b.paths)
                      for (c, d) in zip(p, q)]
            @test all((c.at.x, c.at.y, c.r) === (d.at.x, d.at.y, d.r) for (c, d) in curves)
            # The parallel takes its angles from `atan` of points known to eps(D), where
            # D is the center's distance from the origin. The start-angle bound includes two such
            # errors divided by the radius. The span bound includes two start-angle errors.
            D = hypot(inner.at.x, inner.at.y)
            @test all(isapprox(rem2pi(c.at.φ - d.at.φ, RoundNearest), 0;
                          rtol = 0, atol = eps(2π) + 2eps(D) / c.r) &&
                      isapprox(c.span, d.span;
                          rtol = 0, atol = 2 * (eps(2π) + 2eps(D) / c.r))
            for (c, d) in curves)
            # The general layer's area comes from Green's integrals, the annulus's from its
            # closed form. They differ by 1.6e-15 relative at most, at 0.1 mm on the placed
            # circle.
            @test area(layer) ≈ area(general) rtol = 4.0e-15
            @test dimension(layer)≈dimension(general) rtol=0 atol=2eps(D)+2eps(layer.ro)
        end
    end

    @testset "the generic offset rests on the outer boundary" begin
        layer = invoke(offset, Tuple{LineCableModels.AbstractShape, Real},
            Tubular(1.0e-3, 3.0e-3), 2.5e-3)
        @test area(layer) ≈ π * ((3.0e-3 + 2.5e-3)^2 - (3.0e-3)^2) rtol = 1.0e-12
        bar = LineCableModels.PerforatedShape(Rectangular(12.0e-3, 6.0e-3),
            [Circular(0.5e-3, Placement(2.0e-3, 0))])
        for t in (0.4e-3, 1.0e-3)
            layer = offset(bar, t)
            @test area(layer) ≈ 36.0e-3 * t + π * t^2 rtol = 1.0e-12
        end
    end

    @testset "a circular pattern lays round wires on its circle" begin
        course = placements(CircularPattern(6; r = 3.0e-3), Circular(1.5e-3))
        @test length(course) == 6
        @test all(placement -> hypot(placement.x, placement.y) ≈ 3.0e-3, course)
        @test_throws LineCableModels.DataModel.OverlapError LineCableModels.validate(
            CircularPattern(7; r = 3.0e-3), Circular(1.5e-3))
        # `repeat` returns the wire at each place, and refuses wires that do not fit.
        copies = repeat(Circular(1.5e-3), CircularPattern(6; r = 3.0e-3))
        @test all(copy -> copy.r == 1.5e-3, copies)
        @test centroid.(copies) ≈ 3.0e-3 .* cis.((0:5) .* (π / 3))
        @test_throws LineCableModels.DataModel.OverlapError repeat(
            Circular(1.5e-3), CircularPattern(7; r = 3.0e-3))
        # Two wires on a line lie a pitch apart about the center, and touch at the least.
        @test centroid.(repeat(Circular(1.0e-3), LinearPattern(2, 4.0e-3, π / 2))) ≈
              [-2.0e-3im, 2.0e-3im]
        @test_throws DomainError repeat(Circular(1.0e-3), LinearPattern(2, 1.9e-3))
    end

    @testset "a circular pattern on an outline lies against it" begin
        @test CircularPattern(6, Circular(1.5e-3), Circular(1.5e-3)).r ≈ 3.0e-3
        @test CircularPattern(6, Circular(1.5e-3), Rectangular(3.0e-3, 3.0e-3)).r ≈ 3.0e-3
        @test CircularPattern(12, Circular(4.5e-3), Circular(1.5e-3); gap = 1.0e-3).r ≈
              7.0e-3
        # A negative gap would put the members inside the outline.
        @test_throws DomainError CircularPattern(
            12, Circular(4.5e-3), Circular(1.5e-3); gap = -1.0e-3)
        # The outline of a shape that is not round is taken at its far distance.
        bar = Rectangular(6.0e-3, 8.0e-3)
        @test CircularPattern(12, bar, Circular(1.0e-3)).r ≈ 6.0e-3
        # With no part inside, one wire lies on the center and more wires touch each other.
        @test CircularPattern(1, Circular(1.0e-3)).r == 0
        @test CircularPattern(5, Circular(1.0e-3)).r ≈ 1.0e-3 / sin(π / 5)
        ring = repeat(Circular(1.0e-3), CircularPattern(5, Circular(1.0e-3)))
        @test abs(centroid(ring[1]) - centroid(ring[2])) ≈ 2.0e-3
    end

    @testset "a circular pattern bends rectangular strands into annular sectors of their area" begin
        strand = Rectangular(3.0e-3, 3.0e-3)
        sector = only(repeat(strand, CircularPattern(1; r = 6.0e-3)))
        @test r_in(sector) ≈ 4.5e-3 && r_ex(sector) ≈ 7.5e-3
        @test sector.span ≈ 0.5
        @test area(sector) ≈ area(strand)
        annulus = only(
            repeat(Rectangular(6π * 1.0e-3, 1.0e-3), CircularPattern(1; r = 3.0e-3)))
        @test annulus.span ≈ 2π
        @test all(abs.(centroid(annulus)) .< 1.0e-15)
        # `repeat` returns the bent strand at each angle, and refuses strands that do not
        # fit along the circle.
        copies = repeat(strand, CircularPattern(12; r = 6.0e-3))
        @test all(
            copy -> (copy.ri, copy.ro, copy.span) == (sector.ri, sector.ro, sector.span),
            copies)
        @test [copy.at.φ for copy in copies] ≈ (0:11) .* (π / 6)
        @test_throws LineCableModels.DataModel.OverlapError repeat(
            strand, CircularPattern(13; r = 6.0e-3))
    end

    @testset "a circular pattern of radius zero turns a sector about its center" begin
        segment = SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0))
        course = placements(CircularPattern(6; r = 0.0), segment)
        @test all(placement -> placement.x == 0 && placement.y == 0, course)
        @test [placement.φ for placement in course] ≈ (0:5) .* (π / 3)
        @test_throws DomainError LineCableModels.validate(CircularPattern(6; r = 1.0e-3), segment)
        @test_throws DomainError LineCableModels.validate(CircularPattern(7; r = 0.0), segment)
        wide = SectorShaped(0, 31.15e-3, π / 3 + 1.0e-9, 0, 0, Placement(0, 0))
        @test length(placements(CircularPattern(6; r = 0.0), wide)) == 6
        copies = repeat(segment, CircularPattern(6; r = 0.0))
        @test [copy.at.φ for copy in copies] ≈ (0:5) .* (π / 3)
        @test_throws DomainError repeat(segment, CircularPattern(6; r = 1.0e-3))
        @test_throws DomainError repeat(segment, CircularPattern(7; r = 0.0))
    end

    @testset "a placement locates a cross-section in its frame" begin
        wire = LineCableModels.resolve(Placement(0, -1), Circular(1.5e-3, Placement(3.0e-3, 0)))
        @test centroid(wire) ≈ complex(3.0e-3, -1.0)
        @test far(wire) ≈ hypot(3.0e-3, 1.0) + 1.5e-3
    end

    @testset "the inverse of a placement undoes it" begin
        for p in (Placement(1.0e-3, -2.0e-3, 0.3), Placement(-0.25, 0.5, 2.0),
            Placement(0.04, 0.0, -π / 3))
            for q in (inv(p) * p, p * inv(p))
                @test [q.x, q.y, q.φ] ≈ [0, 0, 0] atol = 1e-15
            end
        end
    end

    @testset "the nearest distance of a shape from the origin" begin
        @test distance(Circular(1.0e-3, Placement(3.0e-3, 0))) ≈ 2.0e-3
        @test distance(Circular(1.0e-3)) == 0
        @test distance(Tubular(2.0e-3, 3.0e-3)) == 2.0e-3
        sector = first(repeat(Rectangular(3.0e-3, 3.0e-3), CircularPattern(18; r = 9.0e-3)))
        @test distance(sector) ≈ 7.5e-3
        @test distance(Elliptic(3e-3, 2e-3, Placement(0, 10e-3))) ≈ 8e-3 rtol = 1e-12
        @test distance(Elliptic(3e-3, 2e-3, Placement(0, 10e-3, π / 2))) ≈ 7e-3 rtol = 1e-12
    end

    @testset "the distance of a sector is its contour's nearest point" begin
        at = Placement(0, 0)
        for shape in (SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, at),
                SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, at),
                SectorShaped(10.0e-3, 10.2e-3, π, 0, 0, at),
                SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at),
                SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3, 0, at)),
            place in (Placement(0, 10.0), Placement(0.02, -0.01, π / 5))

            placed = LineCableModels.resolve(place, shape)
            curves, parameters = first(Contour(placed).paths), range(0, 1; length = 20_001)
            sample = minimum(abs(curve(s)) for curve in curves, s in parameters)
            @test distance(placed) <= sample
            @test distance(placed) ≈ sample rtol = 1e-10
        end
    end

    @testset "a cross-section with holes" begin
        hole = Circular(1.0e-3, Placement(2.0e-3, 0))
        shape = LineCableModels.PerforatedShape(Circular(4.0e-3), [hole])
        @test area(shape) ≈ 15π * 1.0e-6
        @test centroid(shape) ≈ -2.0e-3 / 15
        @test (far(shape), distance(shape)) == (4.0e-3, 0)
        moved = LineCableModels.resolve(Placement(1.0e-3, 0), shape)
        @test centroid(moved) ≈ 1.0e-3 - 2.0e-3 / 15
    end

    # An annulus of zero inner radius is the disc of its outer radius, at a real number and
    # at a measurement.
    @testset "an annulus of zero inner radius has the contour of the circle" begin
        at = Placement(2.0e-3, -1.0e-3, 0.3)
        for ri in (0.0, measurement(0.0, 1.0e-4))
            annulus = Tubular(ri, 10.0e-3, at)
            @test area(Contour(annulus)) == area(Contour(Circular(10.0e-3, at)))
            @test dimension(annulus) == dimension(Circular(10.0e-3, at))
        end
    end

    # The origin lies in a hole centered on it, in a hole off it, in the region, or far
    # outside the cross-section. Far outside, the distance is that of the outer cross-section.
    @testset "the distance of a cross-section with holes from the origin" begin
        far = Circular(3.0e-3, Placement(10.0e-3, 0))
        for (outer, hole, nearest) in (
            (Circular(12.0e-3), Circular(8.0e-3), 8.0e-3),
            (Circular(12.0e-3), Circular(3.0e-3, Placement(1.0e-3, 0)), 2.0e-3),
            (Circular(12.0e-3), Circular(3.0e-3, Placement(6.0e-3, 0)), 0.0),
            (far, Circular(1.0e-3, Placement(10.0e-3, 0)), distance(far)))
            shape = LineCableModels.PerforatedShape(outer, [hole])
            @test distance(shape) ≈ nearest rtol = 1e-12
        end
    end

    @testset "a lay lengthens the helical path" begin
        ratio = LayRatio(12)
        @test overlength(ratio, 3.0e-3) ≈ sqrt(1 + (π / 12)^2)
        @test overlength(ratio, 0.0) == 1
        @test pitch(ratio, 3.0e-3) ≈ 72.0e-3
        @test pitch(ratio, 0.0) === Inf
        # A lay length and a lay angle that describe that helix at the radius 3 mm.
        r = 3.0e-3
        for lay in (Pitch(72.0e-3), LayAngle(atan(2π * r, 72.0e-3)))
            @test pitch(lay, r) ≈ pitch(ratio, r) rtol = 1.0e-14
            @test overlength(lay, r) ≈ overlength(ratio, r) rtol = 1.0e-14
            @test overlength(lay, 0.0) == 1
            @test pitch(lay, 0.0) === Inf
        end
        # A lay length is the same at every radius, and so is a lay angle.
        @test pitch(Pitch(72.0e-3), 2r) == 72.0e-3
        @test overlength(Pitch(72.0e-3), 2r) ≈ sqrt(1 + (4π * r / 72.0e-3)^2)
        @test pitch(LayAngle(π / 12), 2r) ≈ 4π * r / tan(π / 12)
        @test overlength(LayAngle(π / 12), 2r) ≈ sec(π / 12)
        @test_throws DomainError LayRatio(0.0)
        @test_throws DomainError Pitch(0.0)
        @test_throws DomainError LayAngle(π / 2)
    end

    @testset "mixed inputs" begin
        @test Tubular(1, 2.0) isa Tubular{Float64}
    end

    @testset "the five sector configurations and their bounds" begin
        at = Placement(0, 0)
        S1 = SectorShaped(5.0e-3, 10.0e-3, π / 3, 0, 0, at)
        S2 = SectorShaped(5.0e-3, 10.0e-3, π / 2, 0, 1.0e-3, at)
        S3 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at)
        S4 = SectorShaped(0, 0.03115, π / 3, 0, 0.04 * 0.03115, at)
        S5 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 0, at)
        for sector in (S1, S2, S3, S4, S5)
            @test sector isa SectorShaped{Float64}
        end
        let sector = S3
            @test_throws DomainError SectorShaped(-1.0e-3, sector.ro, sector.span,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(Inf, sector.ro, sector.span,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ri, sector.span,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, Inf, sector.span,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, 0,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, 2π + 0.1,
                sector.apex, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                -1.0e-3, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                Inf, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                sector.ro * cos(sector.span / 2) + 1.0e-3, sector.fillet, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                sector.apex, -1.0e-3, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                sector.apex, Inf, at)
            @test_throws DomainError SectorShaped(sector.ri, sector.ro, sector.span,
                sector.apex, sector.ro, at)
            @test_throws DomainError SectorShaped(0, sector.ro, sector.span,
                0, 1.01sector.ro / (csc(sector.span / 2) + 1), at)
            # With an inner radius, the sides meet inside the inner circle. The fillets of a
            # side fit between the two circles and within the span.
            @test_throws "SectorShaped.apex must be below ri" SectorShaped(
                1.0e-3, sector.ro, sector.span, 3.0e-3, 0, at)
            @test_throws "SectorShaped.apex must be below ri" SectorShaped(
                1.0e-3, sector.ro, sector.span, 3.0e-3, 1.0e-3, at)
            @test_throws "SectorShaped.apex must be below ro" SectorShaped(
                0, sector.ro, 4π / 3, 1.2sector.ro, 0, at)
            @test_throws "ri + 2 fillet < ro" SectorShaped(
                0.9sector.ro, sector.ro, sector.span, 0, 1.0e-3, at)
            @test_throws "fillet (csc(span / 2) - 1) + apex < ri" SectorShaped(
                1.0e-3, sector.ro, 0.2, 0, 1.0e-3, at)
            t = sector.apex * sin(sector.span / 2) + 1.0e-3
            layer = offset(sector, t)
            @test area(layer) ≈ perimeter(sector) * t + π * t^2 rtol = 1e-12
            @test perimeter(boundary(layer)) ≈ perimeter(sector) + 2π * t rtol = 1e-12
        end
    end

    @testset "the area, the centroid and the perimeter of a sharp sector" begin
        at = Placement(0, 0)
        S1 = SectorShaped(5.0e-3, 10.0e-3, π / 3, 0, 0, at)
        @test area(S1) ≈ S1.span * (S1.ro^2 - S1.ri^2) / 2 rtol = 1e-12
        d = 4sin(S1.span / 2) * (S1.ro^3 - S1.ri^3) /
            (3S1.span * (S1.ro^2 - S1.ri^2))
        @test centroid(S1) ≈ d rtol = 1e-12
        @test perimeter(S1) ≈ S1.span * (S1.ro + S1.ri) + 2(S1.ro - S1.ri) rtol = 1e-12
        S5 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 0, at)
        α = S5.span / 2
        g = S5.apex * sin(α)
        a, r = S5.apex, S5.ro
        A = α * (r^2 - a^2) -
            (r^2 * asin(g / r) + g * sqrt(r^2 - g^2) -
             a^2 * asin(g / a) - g * sqrt(a^2 - g^2))
        M = 2sin(α) * ((r^2 - g^2)^(3 / 2) - (a^2 - g^2)^(3 / 2)) / 3 -
            g * cos(α) * (r^2 - a^2)
        @test area(S5) ≈ A rtol = 1e-12
        @test centroid(S5) ≈ M / A rtol = 1e-12
        @test perimeter(S5) ≈ 2r * (α - asin(g / r)) +
                              2(sqrt(r^2 - g^2) - a * cos(α)) rtol = 1e-12
        # Off the origin, each is nearest at a corner: the end of the inner arc, and the apex.
        placed = Placement(0.02, -0.01)
        corner = (S1.ri * cos(S1.span / 2), S1.ri * sin(S1.span / 2))
        @test distance(LineCableModels.resolve(placed, S1)) ≈
              hypot(placed.x + corner[1], placed.y + corner[2]) rtol = 1e-12
        @test distance(LineCableModels.resolve(placed, S5)) ≈
              hypot(placed.x + S5.apex, placed.y) rtol = 1e-12
    end

    @testset "rounded sectors agree with independent chords" begin
        at = Placement(0, 0)
        S2 = SectorShaped(5.0e-3, 10.0e-3, π / 2, 0, 1.0e-3, at)
        S3 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at)
        S4 = SectorShaped(0, 0.03115, π / 3, 0, 0.04 * 0.03115, at)
        for (sector, A, x, y, P) in (
            (S2, 5.8070608729313431e-05, 0.0070197713396683358,
                -1.7908672166583439e-79, 0.031887982680126824),
            (S3, 8.3590913574623174e-05, 0.006094058395038585,
                -7.9958233757167357e-80, 0.035513403959788118),
            (S4, 0.00050628577182981569, 0.019860545479483984,
                -2.3901619677833067e-79, 0.092091223162218932))
            @test area(sector) ≈ A rtol = 1e-6
            @test centroid(sector) ≈ complex(x, y) rtol = 1e-6
            @test perimeter(sector) ≈ P rtol = 1e-6
        end
        for (φ, value) in zip((0, π / 2, π, 3π / 2, 1.0),
            (0.01, 0.0072856175163482457, -0.0013867513459481288,
                0.0072856175163482457, 0.0097329367889796402))
            @test support(S3, φ) ≈ value rtol = 1e-6
        end
    end

    @testset "the fillets change the wedge first moments" begin
        at = Placement(0, 0)
        S3 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at)
        S5 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 0, at)
        upper_center = complex(0.0062270827117790768, 0.0057856236397351443)
        upper_back = complex(0.0073259796609165609, 0.0068066160467472286)
        upper_side = complex(0.0049280446061024188, 0.0065356236397351443)
        tip_center = complex(0.0028867513459481288, 0.0)
        tip_upper = complex(0.0015877132402714709, 0.00075)
        tip_lower = complex(0.0015877132402714709, -0.00075)
        lower_center = complex(0.0062270827117790768, -0.0057856236397351443)
        lower_side = complex(0.0049280446061024188, -0.0065356236397351443)
        lower_back = complex(0.0073259796609165609, -0.0068066160467472286)
        α = S3.span / 2
        β = α - asin(S3.apex * sin(α) / S3.ro)
        γ = angle(upper_back)
        vertex_upper = S3.ro * cis(β)
        vertex_lower = conj(vertex_upper)
        upper = ArcPolygon(Curve{Float64}[
        Arc(Placement(0, 0, γ), S3.ro, β - γ),
        Segment(vertex_upper, upper_side),
        Arc(Placement(upper_center, α + π / 2), S3.fillet, γ - α - π / 2)])
        tip = ArcPolygon(Curve{Float64}[
        Segment(tip_upper, complex(S3.apex, 0.0)),
        Segment(complex(S3.apex, 0.0), tip_lower),
        Arc(Placement(tip_center, 3π / 2 - α), S3.fillet, S3.span - π)])
        lower = ArcPolygon(Curve{Float64}[
        Arc(Placement(0, 0, -β), S3.ro, β - γ),
        Arc(Placement(lower_center, -γ), S3.fillet, γ - α - π / 2),
        Segment(lower_side, vertex_lower)])
        moments = area(S5) * centroid(S5)
        for corner in (upper, tip, lower)
            moments -= area(corner) * centroid(corner)
        end
        @test area(S3) * centroid(S3) ≈ moments rtol = 1e-12
        @test centroid(S3) != centroid(S5)
    end

    @testset "a wedge offset satisfies Steiner's formula" begin
        S3 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        t = 0.5e-3
        layer = offset(S3, t)
        @test area(layer) ≈ perimeter(S3) * t + π * t^2 rtol = 1e-12
        @test perimeter(boundary(layer)) ≈ perimeter(S3) + 2π * t rtol = 1e-12
    end

    # The layer around a sector core has a sector as its outline, with the span and the center of the
    # core. The model reads the layers of a core from it. A layer thicker than the gap between the
    # sides and the center has its sides meet on the other side of the center. Its measures are those
    # of the parallel of the contour. Up to dd8e56f02 the outline was an `ArcPolygon`.
    @testset "the layer around a sector whose sides meet is a sector" begin
        at = Placement(3.0e-3, -1.0e-3, 0.7)
        for (core, t) in
            ((SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at), 0.5e-3),
            (SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at), 1.7e-3),
            (SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, at), 0.1e-3),
            (SectorShaped(0, 8.0e-3, π, 0, 1.0e-3, at), 1.0e-3))
            outline = LineCableModels.DataModel.parallel(core, t)
            @test (outline.ro, outline.span, outline.at) ==
                  (core.ro + t, core.span, core.at)
            @test offset(core, t).outer == outline
            contour = ArcPolygon(only(parallel(Contour(core), t).paths))
            @test area(outline) ≈ area(contour) rtol = 1e-12
            @test perimeter(outline) ≈ perimeter(contour) rtol = 1e-12
            @test abs(centroid(outline) - centroid(contour)) <= 1e-12 * core.ro
            @test far(outline) ≈ far(contour) rtol = 1e-12
            # The inward parallel bounds the skin of a core in the finite element mesh.
            @test area(ArcPolygon(only(parallel(Contour(core), -0.5e-3).paths))) <
                  area(core)
            # Two layers of one thickness in all are the layer.
            twice = LineCableModels.DataModel.parallel(
                LineCableModels.DataModel.parallel(core, t / 4), 3t / 4)
            @test all(isapprox(getfield(twice, k), getfield(outline, k); atol = 1e-15)
            for k in 1:5)
        end
    end

    # Four quadrants with their sides 1 mm from the axes touch each other with insulations of 1 mm,
    # and overlap with thicker ones. Each pair of neighbors lies in its own angles about the center,
    # and yet overlaps, because each insulation covers the center.
    @testset "insulated sectors overlap where their insulations cover the center" begin
        function quadrant(t, k)
            at = Placement(0, 0, k * π / 2)
            sector = SectorShaped(0, 10.0e-3, π / 2, 1.0e-3 / sin(π / 4), 1.0e-3, at)
            return LineCableModels.DataModel.parallel(sector, t)
        end
        for k in 1:3
            @test isdisjoint(quadrant(0.9e-3, 0), quadrant(0.9e-3, k))
            @test isdisjoint(quadrant(1.0e-3, 0), quadrant(1.0e-3, k))
        end
        @test !isdisjoint(quadrant(1.1e-3, 0), quadrant(1.1e-3, 1))
        @test !isdisjoint(quadrant(1.1e-3, 0), quadrant(1.1e-3, 3))
    end

    @testset "a layer around a sector rests on its contour's parallel" begin
        at = Placement(0, 0)
        for (shape, t) in ((SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, at), 0.5e-3),
            (SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, at), 0.1e-3),
            (SectorShaped(10.0e-3, 10.2e-3, π, 0, 0, at), 0.5e-3),
            (SectorShaped(10.0e-3, 10.2e-3, 2π - 0.1, 0, 0, at), 0.3e-3))
            layer = offset(shape, t)
            @test area(layer) ≈ perimeter(shape) * t + π * t^2 rtol = 1e-12
            @test perimeter(boundary(layer)) ≈ perimeter(shape) + 2π * t rtol = 1e-12
            @test @inferred(parallel(Contour(shape), t)) isa Contour{Float64}
        end
        # The inner boundary of the mesh layer of a half-round conductor. Its two sides are one line. With an
        # arc of zero length between them, the outline touched itself and had no parallel inside. At a span
        # of 3.1416, the outline did not have a parallel outside either.
        for span in (π, π - 1.0e-6, 3.1416, 3.0)
            half, t = SectorShaped(0, 8.0e-3, span, 0, 1.0e-3, at), 0.5e-3
            inner = LineCableModels.ArcPolygon(only(parallel(Contour(half), -t).paths))
            @test area(inner) ≈ area(half) - perimeter(half) * t + π * t^2 rtol = 1.0e-6
        end
        strand = SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, at)
        @test offset(strand, 0.99 * 8.5e-3) isa LineCableModels.PerforatedShape
        @test_throws DomainError offset(strand, 8.5e-3)
        @test_throws "the parallel at 0.0085 m has degenerated" offset(strand, 8.5e-3)
        tape = SectorShaped(10.0e-3, 10.2e-3, 2π - 0.1, 0, 0, at)
        @test_throws DomainError offset(tape, 1.0e-3)
        @test_throws "the parallel at 0.001 m has degenerated" offset(tape, 1.0e-3)
    end

    @testset "a placement preserves rounded sector moments" begin
        S3 = SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        at = Placement(0.02, -0.01, π / 5)
        placed = LineCableModels.resolve(at, S3)
        @test area(placed) ≈ area(S3) rtol = 1e-12
        @test centroid(placed) ≈ at(centroid(S3)) rtol = 1e-12
    end

    @testset "an arc polygon bounds a rounded rectangle" begin
        w, h, ρ = 4.0e-3, 2.0e-3, 0.5e-3
        shape = ArcPolygon(Curve{Float64}[
        Segment(complex(-w / 2, -h / 2 - ρ), complex(w / 2, -h / 2 - ρ)),
        Arc(Placement(w / 2, -h / 2, -π / 2), ρ, π / 2),
        Segment(complex(w / 2 + ρ, -h / 2), complex(w / 2 + ρ, h / 2)),
        Arc(Placement(w / 2, h / 2, 0), ρ, π / 2),
        Segment(complex(w / 2, h / 2 + ρ), complex(-w / 2, h / 2 + ρ)),
        Arc(Placement(-w / 2, h / 2, π / 2), ρ, π / 2),
        Segment(complex(-w / 2 - ρ, h / 2), complex(-w / 2 - ρ, -h / 2)),
        Arc(Placement(-w / 2, -h / 2, π), ρ, π / 2)])
        @test area(shape) ≈ w * h + 2ρ * (w + h) + π * ρ^2 rtol = 1e-12
        @test perimeter(shape) ≈ 2(w + h) + 2π * ρ rtol = 1e-12
        @test abs(centroid(shape)) <= 1e-12 * hypot(w, h)
        @test distance(shape) == 0
        placed = LineCableModels.resolve(Placement(0.01, 0.0), shape)
        @test distance(placed) ≈ 0.01 - w / 2 - ρ rtol = 1e-12
        @test far(placed) ≈ hypot(0.01 + w / 2, h / 2) + ρ rtol = 1e-12
    end

    @testset "rectangles contain regions and shapes have directional supports" begin
        w, h = 4.0e-3, 2.0e-3
        rectangle = Rectangular(w, h)
        @test far(rectangle) ≈ hypot(w, h) / 2 rtol = 1e-12
        @test distance(rectangle) == 0
        @test perimeter(rectangle) ≈ 2(w + h) rtol = 1e-12
        @test centroid(rectangle) == 0
        at = Placement(0.01, 0.005)
        placed = LineCableModels.resolve(at, rectangle)
        @test far(placed) ≈ hypot(at.x, at.y) + hypot(w, h) / 2 rtol = 1e-12
        @test distance(placed) ≈ hypot(0.008, 0.004) rtol = 1e-12
        @test perimeter(placed) ≈ 2(w + h) rtol = 1e-12
        @test centroid(placed) == at(0)
        circle = Circular(1.0e-3, at)
        annulus = Tubular(0.5e-3, 1.0e-3, at)
        for φ in (0, π / 2, π, 3π / 2, 1.0)
            projection = at.x * cos(φ) + at.y * sin(φ)
            @test support(placed, φ) ≈
                  projection + w * abs(cos(φ)) / 2 +
                  h * abs(sin(φ)) / 2 rtol = 1e-12
            @test support(circle, φ) ≈ projection + circle.r rtol = 1e-12
            @test support(annulus, φ) ≈ projection + annulus.ro rtol = 1e-12
        end
    end
    @testset "ellipse moments and directional support" begin
        ellipse = Elliptic(3.0e-3, 2.0e-3, Placement(0.01, -0.02, π / 7))
        @test_throws DomainError Elliptic(0, 2.0e-3)
        @test_throws DomainError Elliptic(3.0e-3, -1.0e-3)
        @test_throws DomainError Elliptic(Inf, 2.0e-3)
        @test area(ellipse) ≈ 6π * 1.0e-6 rtol = 1e-12
        @test centroid(ellipse) ≈ complex(0.01, -0.02) rtol = 1e-12
        @test perimeter(ellipse) ≈ 0.012 * 1.3221199657742158 rtol = 1e-12
        @test perimeter(Elliptic(2.0e-3, 3.0e-3)) ≈ perimeter(ellipse) rtol = 1e-12
        for φ in (0, π / 2, π, 3π / 2, 1.0)
            @test support(ellipse, φ) ≈
                  0.01cos(φ) - 0.02sin(φ) +
                  sqrt(9.0e-6 * cos(φ - π / 7)^2 + 4.0e-6 * sin(φ - π / 7)^2) rtol = 1e-12
        end
        # A semi-axis with an uncertainty gives the perimeter the uncertainty of its
        # derivative.
        P = perimeter(Elliptic(measurement(3.0e-3, 1.0e-5), 2.0e-3))
        dP = ForwardDiff.derivative(a -> perimeter(Elliptic(a, 2.0e-3)), 3.0e-3)
        @test Measurements.value(P) ≈ perimeter(Elliptic(3.0e-3, 2.0e-3)) rtol = 1e-14
        @test Measurements.uncertainty(P) ≈ dP * 1.0e-5 rtol = 1e-8
    end

    @testset "an elliptic arc bounds a half ellipse" begin
        shape = ArcPolygon(Curve{Float64}[
        EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π),
        Segment(complex(-3.0e-3, 0.0), complex(3.0e-3, 0.0))])
        @test area(shape) ≈ 3π * 1.0e-6 rtol = 1e-12
        @test centroid(shape) ≈ complex(0, 8.0e-3 / (3π)) rtol = 1e-12
        @test perimeter(shape) ≈ 6.0e-3 + 0.006 * 1.3221199657742158 rtol = 1e-12
    end

    @testset "polygon moments and directional support" begin
        @test_throws DomainError Polygonal([(0, 0), (1, 0)])
        @test_throws DomainError Polygonal([(0, 0), (0, 1), (1, 0)])
        @test_throws DomainError Polygonal([(0, 0), (3, 2), (0, 2), (2, 0)])
        pentagon = [
            (0.0, 0.0), (0.004, 0.0), (0.005, 0.003), (0.002, 0.005), (-0.001, 0.003)]
        L = [(0.0, 0.0), (0.004, 0.0), (0.004, 0.001),
            (0.001, 0.001), (0.001, 0.003), (0.0, 0.003)]
        for (vertices, A, c, P, d, projections) in (
            (pentagon, 21.0e-6, complex(0.002, 46.0e-3 / 21),
                (4 + 2sqrt(10) + 2sqrt(13)) * 1.0e-3, sqrt(370) * 1.0e-3,
                (0.005, 0.005, 0.001, 0.0, 0.002cos(1) + 0.005sin(1))),
            (L, 6.0e-6, complex(0.0015, 0.001), 0.014, 0.02,
                (0.004, 0.003, 0.003sin(π), 0.0, 0.001cos(1) + 0.003sin(1))))
            polygon = Polygonal(vertices)
            @test area(polygon) ≈ A rtol = 1e-12
            @test centroid(polygon) ≈ c rtol = 1e-12
            @test perimeter(polygon) ≈ P rtol = 1e-12
            @test distance(Polygonal(vertices, Placement(-0.0005, -0.0005))) == 0
            @test distance(Polygonal(vertices, Placement(0.02, 0.0))) ≈ d rtol = 1e-12
            for (φ, projection) in zip((0, π / 2, π, 3π / 2, 1.0), projections)
                @test support(polygon, φ)≈projection rtol=1e-12 atol=1e-18
            end
        end
    end

    @testset "the polygon's constructors infer on vertices of one type" begin
        vertices = [(0.0, 0.0), (4.0e-3, 0.0), (4.0e-3, 3.0e-3), (0.0, 3.0e-3)]
        at = Placement(1.0e-3, -2.0e-3, 0.3)
        polygon = Polygonal(vertices)
        @test @inferred(Polygonal(vertices, at)) isa Polygonal{Float64}
        @test @inferred(LineCableModels.resolve(at, polygon)) isa Polygonal{Float64}
        @test @inferred(polygon ⊆ Circular(10.0e-3))
        # Literals that mix integers and floats build the same polygon.
        for mixed in ([(0, 0.0), (4.0e-3, 0), (4.0e-3, 3.0e-3), (0, 3.0e-3)],
            [(0, 0.0), (4.0e-3, 0.0), (4.0e-3, 3.0e-3), (0, 3.0e-3)])
            @test Polygonal(mixed) isa Polygonal{Float64} &&
                  Polygonal(mixed).vertices == [complex(v...) for v in vertices]
        end
    end

    @testset "contour offsets satisfy Steiner's formulas" begin
        pentagon = Polygonal([
            (0.0, 0.0), (0.004, 0.0), (0.005, 0.003), (0.002, 0.005), (-0.001, 0.003)])
        for (shape, A, P) in ((Rectangular(4.0e-3, 2.0e-3), 8.0e-6, 0.012),
            (pentagon, 21.0e-6, (4 + 2sqrt(10) + 2sqrt(13)) * 1.0e-3))
            layer = offset(shape, 0.5e-3)
            @test layer isa LineCableModels.PerforatedShape
            @test area(layer) ≈ P * 0.5e-3 + π * 0.5e-3^2 rtol = 1e-12
            @test perimeter(boundary(layer)) ≈ P + 2π * 0.5e-3 rtol = 1e-12
            @test area(boundary(layer)) ≈ A + P * 0.5e-3 + π * 0.5e-3^2 rtol = 1e-12
            second = offset(boundary(layer), 0.25e-3)
            @test area(boundary(second)) ≈ A + P * 0.75e-3 + π * 0.75e-3^2 rtol = 1e-12
        end
        # Each of the five convex right corners of the L adds π t² / 4, and its reflex corner
        # removes t² tan(π / 4).
        L = Polygonal([(0.0, 0.0), (0.004, 0.0), (0.004, 0.001),
            (0.001, 0.001), (0.001, 0.003), (0.0, 0.003)])
        t = 0.5e-3
        layer = offset(L, t)
        @test area(boundary(layer)) ≈ 6.0e-6 + 0.014 * t + (5π / 4 - 1) * t^2 rtol = 1e-12
        # The rectangle less the upper half of an ellipse has cusps at its two lower corners.
        # Its parallel is simple, and a count of 400 000 random points gives the area of the
        # dilation as 1.932462e-5 ± 2.0e-8 m².
        clockwise = ArcPolygon(Curve{Float64}[
        Segment(complex(3.0e-3, 0.0), complex(3.0e-3, 3.0e-3)),
        Segment(complex(3.0e-3, 3.0e-3), complex(-3.0e-3, 3.0e-3)),
        Segment(complex(-3.0e-3, 3.0e-3), complex(-3.0e-3, 0.0)),
        EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, π, -π)])
        layer = offset(clockwise, t)
        P = 12.0e-3 + perimeter(Elliptic(3.0e-3, 2.0e-3)) / 2
        @test area(boundary(layer)) ≈ (18 - 3π) * 1.0e-6 + P * t + π * t^2 rtol = 1e-12
        @test abs(area(boundary(layer)) - 1.932462e-5) <= 3 * 2.0e-8
    end
    @testset "an elliptic arc carries its normal offset" begin
        t = 0.5e-3
        @test_throws DomainError EllipticArc(
            Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, -1.4e-3)
        @test_throws DomainError EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, Inf)
        arc = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, t)
        for (s, point) in ((0, 3.5e-3),
            (1 / 2, complex(3.0e-3 / √2 + t * 2 / √13, 2.0e-3 / √2 + t * 3 / √13)),
            (1, 2.5e-3im))
            @test arc(s) ≈ point rtol = 1e-12
        end
    end

    @testset "the parallel of an ellipse satisfies Steiner's formulas" begin
        t = 0.5e-3
        at = Placement(0.01, -0.02, π / 7)
        for (a, b, P) in ((3.0e-3, 2.0e-3, 0.012 * 1.3221199657742158),
            (2.0e-3, 3.0e-3, 0.012 * 1.3221199657742158),
            (2.0e-3, 2.0e-3, 4π * 1.0e-3))
            layer = offset(Elliptic(a, b, at), t)
            @test layer isa LineCableModels.PerforatedShape
            parallel = boundary(layer)
            @test parallel isa ArcPolygon
            @test length(parallel.outer) == 4
            @test all(curve -> curve isa EllipticArc && curve.offset == t, parallel.outer)
            @test area(parallel) ≈ π * a * b + P * t + π * t^2 rtol = 1e-12
            @test perimeter(parallel) ≈ P + 2π * t rtol = 1e-12
            @test centroid(parallel) ≈ complex(0.01, -0.02) rtol = 1e-12
            @test area(layer) ≈ P * t + π * t^2 rtol = 1e-12
            points = Tuple{Float64, Float64}[]
            for k in 0:4095
                θ = 2π * k / 4096
                ρ = hypot(b * cos(θ), a * sin(θ))
                x = a * cos(θ) + t * b * cos(θ) / ρ
                y = b * sin(θ) + t * a * sin(θ) / ρ
                push!(points,
                    (0.01 + x * cos(π / 7) - y * sin(π / 7),
                        -0.02 + x * sin(π / 7) + y * cos(π / 7)))
            end
            tessellation = Polygonal(points)
            @test area(tessellation) ≈ π * a * b + P * t + π * t^2 rtol = 1e-6
            @test perimeter(tessellation) ≈ P + 2π * t rtol = 1e-6
            @test centroid(tessellation) ≈ complex(0.01, -0.02) rtol = 1e-6
            for φ in (0, π / 2, π, 3π / 2, 1.0, 2.5)
                @test support(parallel, φ) ≈
                      0.01cos(φ) - 0.02sin(φ) +
                      sqrt(a^2 * cos(φ - π / 7)^2 + b^2 * sin(φ - π / 7)^2) + t rtol = 1e-12
            end
        end
    end

    @testset "the parallel of a half ellipse" begin
        t = 0.5e-3
        for (a, b, P) in ((3.0e-3, 2.0e-3, 0.012 * 1.3221199657742158),
            (2.0e-3, 3.0e-3, 0.012 * 1.3221199657742158),
            (2.0e-3, 2.0e-3, 4π * 1.0e-3))
            half = ArcPolygon(Curve{Float64}[
            EllipticArc(Placement(0, 0), a, b, 0, π), Segment(
                complex(-a, 0.0), complex(a, 0.0))])
            parallel = boundary(offset(half, t))
            @test area(parallel) ≈ π * a * b / 2 + (2a + P / 2) * t + π * t^2 rtol = 1e-12
            @test perimeter(parallel) ≈ 2a + P / 2 + 2π * t rtol = 1e-12
            points = Tuple{Float64, Float64}[]
            for k in 0:2048
                θ = π * k / 2048
                ρ = hypot(b * cos(θ), a * sin(θ))
                push!(points, (a * cos(θ) + t * b * cos(θ) / ρ,
                    b * sin(θ) + t * a * sin(θ) / ρ))
            end
            for k in 1:1024
                θ = π + π / 2 * k / 1024
                push!(points, (-a + t * cos(θ), t * sin(θ)))
            end
            for k in 0:1022
                θ = 3π / 2 + π / 2 * k / 1023
                push!(points, (a + t * cos(θ), t * sin(θ)))
            end
            tessellation = Polygonal(points)
            @test area(tessellation) ≈ area(parallel) rtol = 1e-6
            @test centroid(tessellation) ≈ centroid(parallel) rtol = 1e-6
        end
    end

    @testset "a second offset adds the distances" begin
        E = Elliptic(3.0e-3, 2.0e-3, Placement(0.01, -0.02, π / 7))
        second = boundary(offset(boundary(offset(E, 0.3e-3)), 0.2e-3))
        single = boundary(offset(E, 0.5e-3))
        @test area(second) ≈ area(single) rtol = 1e-15
        @test [curve.offset for curve in second.outer] ==
              [curve.offset for curve in single.outer]
    end

    @testset "a layer contains what lies in its band" begin
        band = offset(Rectangular(4.0e-3, 2.0e-3), 1.0e-3)
        @test Circular(0.4e-3, Placement(0, 1.5e-3)) ⊆ band
        @test !(Circular(0.4e-3, Placement(0, 1.2e-3)) ⊆ band)
        @test !(Circular(0.4e-3, Placement(0, 1.8e-3)) ⊆ band)
        band = LineCableModels.PerforatedShape(Rectangular(10.0e-3, 10.0e-3),
            AbstractShape{Float64}[Circular(2.0e-3)])
        @test Circular(1.0e-3, Placement(3.5e-3, 0)) ⊆ band
        @test !(Circular(1.0e-3, Placement(2.5e-3, 0)) ⊆ band)
    end

    @testset "a content in a pocket of its container lies outside it" begin
        # The notch of this L, 10 mm by 10 mm at its upper right, lies inside its hull.
        L = Polygonal([(0.0, 0.0), (20.0e-3, 0.0), (20.0e-3, 10.0e-3), (10.0e-3, 10.0e-3),
            (10.0e-3, 20.0e-3), (0.0, 20.0e-3)])
        @test @inferred(Circular(3.0e-3, Placement(5.0e-3, 5.0e-3)) ⊆ L)
        @test !(Circular(2.0e-3, Placement(13.0e-3, 13.0e-3)) ⊆ L)
        @test !(Circular(2.0e-3, Placement(9.0e-3, 9.0e-3)) ⊆ L)
        # A content that touches its container lies within it.
        @test Circular(hypot(2.0e-3, 2.0e-3), Placement(8.0e-3, 8.0e-3)) ⊆ L
        @test Circular(3.0e-3, Placement(3.0e-3, 3.0e-3)) ⊆ L
        @test L ⊆ L
        @test Rectangular(20.0e-3, 10.0e-3, Placement(10.0e-3, 5.0e-3)) ⊆ L
        @test !(Rectangular(20.0e-3 + 2.0e-7, 10.0e-3, Placement(10.0e-3, 5.0e-3)) ⊆ L)
        # A wire between the inner arc of a segment and the chord of that arc.
        segment = SectorShaped(5.9e-3, 20.0e-3, deg2rad(58), 0, 0, Placement(0, 0))
        outline = ArcPolygon(first(Contour(segment).paths))
        for (x, inside) in ((5.55e-3, false), (6.2e-3, true), (6.2e-3 - 1.0e-7, false))
            wire = Circular(0.3e-3, Placement(x, 0))
            @test (wire ⊆ outline) == inside
            @test (wire ⊆ segment) == inside
        end
        # A stranded part refuses a wire in the notch of its container.
        air = Material(:insulator; electric = (; rho = Inf))
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        inside,
        pocket = map((Placement(5.0e-3, 5.0e-3), Placement(13.0e-3, 13.0e-3))) do at
            [Solid(:wire, Circular(2.0e-3, at), copper)]
        end
        @test build(CableDesign, "wire", Terminal(:core, Stranded(:fill, L, air, inside))) isa
              CableDesign
        @test_throws DomainError Stranded(:fill, L, air, pocket)
    end

    @testset "an ellipse contains what its outline of elliptic arcs contains" begin
        E = Elliptic(6.0e-3, 3.0e-3, Placement(1.0e-3, -2.0e-3, 0.4))
        outline = ArcPolygon(first(Contour(E).paths))
        # Each content has its placement in the frame of the ellipse.
        for (content, inside) in ((Circular(1.0e-3), true),
            (Circular(1.0e-3, Placement(4.0e-3, 0.0)), true),
            (Circular(1.0e-3, Placement(5.5e-3, 0.0)), false),
            (Circular(1.0e-3, Placement(0.0, 2.0e-3)), true),
            (Circular(1.0e-3, Placement(0.0, 2.0e-3 + 1.0e-7)), false),
            (Circular(1.0e-3, Placement(9.0e-3, 0.0)), false),
            (Rectangular(8.0e-3, 4.0e-3), true), (Rectangular(10.0e-3, 4.0e-3), false))
            B = LineCableModels.resolve(E.at, content)
            @test (B ⊆ E) == inside
            @test (B ⊆ outline) == inside
        end
    end

    # Each distance of the curve geometry runs along the outward normal: positive out of the
    # region, negative into it. A path runs counterclockwise about the region it bounds.
    @testset "a curve's direction and turn" begin
        segment = Segment(complex(0.0, 0.0), complex(3.0e-3, 4.0e-3))
        arc = Arc(Placement(0, 0, π / 6), 2.0e-3, π / 2)
        reversed = Arc(Placement(0, 0, 0), 2.0e-3, -π / 2)
        elliptic = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, 0.5e-3)
        for t in (0, 1 / 2, 1)
            @test LineCableModels.BaseGeometry.direction(segment, t) ≈ cis(atan(4, 3)) rtol = 1e-12
            @test LineCableModels.BaseGeometry.direction(arc, t) ≈ cis(2π / 3 + t * π / 2) rtol = 1e-12
            @test LineCableModels.BaseGeometry.direction(reversed, t) ≈
                  cis(-π / 2 - t * π / 2) rtol = 1e-12
        end
        @test LineCableModels.BaseGeometry.direction(elliptic, 0) ≈ im rtol = 1e-12
        @test LineCableModels.BaseGeometry.direction(elliptic, 1) ≈ -1 rtol = 1e-12
        @test turn(segment) == 0
        @test perimeter(segment) ≈ 5.0e-3 rtol = 1e-12
        @test turn(arc) ≈ 1 / 4 rtol = 1e-12
        @test perimeter(arc) ≈ π * 1.0e-3 rtol = 1e-12
        @test turn(elliptic) ≈ 1 / 4 rtol = 1e-12
        @test perimeter(elliptic) ≈ 0.003 * 1.3221199657742158 + 0.5e-3 * π / 2 rtol = 1e-12
    end

    @testset "the parallel of a curve" begin
        moved = parallel(Segment(complex(0.0, 0.0), complex(4.0e-3, 0.0)), 0.5e-3)
        @test moved.p ≈ complex(0, -0.5e-3) atol = 1e-15
        @test moved.q ≈ complex(4.0e-3, -0.5e-3) atol = 1e-15
        @test parallel(Arc(Placement(0, 0, 0), 2.0e-3, π / 2), 0.5e-3).r ≈ 2.5e-3 rtol = 1e-12
        @test parallel(Arc(Placement(0, 0, 0), 2.0e-3, π / 2), -0.5e-3).r ≈ 1.5e-3 rtol = 1e-12
        @test parallel(Arc(Placement(0, 0, 0), 2.0e-3, -π / 2), 0.5e-3).r ≈ 1.5e-3 rtol = 1e-12
        elliptic = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, 0.5e-3)
        @test parallel(elliptic, -0.2e-3).offset ≈ 0.3e-3 rtol = 1e-12
        # The smallest radius of curvature of this quarter is b² / a = 4/3 mm, at θ = 0.
        @test EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, -1.3e-3).offset ==
              -1.3e-3
        @test_throws DomainError EllipticArc(
            Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, -1.4e-3)
    end

    @testset "the inward parallel of an ellipse satisfies Steiner's formulas" begin
        a, b, d = 3.0e-3, 2.0e-3, -1.2e-3
        P = 0.012 * 1.3221199657742158
        inner = ArcPolygon(first(parallel(
            Contour(Elliptic(a, b, Placement(0.01, -0.02, π /
                                                          7))), d).paths))
        @test all(curve -> curve isa EllipticArc && curve.offset == d, inner.outer)
        @test area(inner) ≈ π * a * b + P * d + π * d^2 rtol = 1e-12
        @test perimeter(inner) ≈ P + 2π * d rtol = 1e-12
        @test centroid(inner) ≈ complex(0.01, -0.02) rtol = 1e-12
        points = Tuple{Float64, Float64}[]
        for k in 0:4095
            θ = 2π * k / 4096
            ρ = hypot(b * cos(θ), a * sin(θ))
            x = a * cos(θ) + d * b * cos(θ) / ρ
            y = b * sin(θ) + d * a * sin(θ) / ρ
            push!(points,
                (0.01 + x * cos(π / 7) - y * sin(π / 7),
                    -0.02 + x * sin(π / 7) + y * cos(π / 7)))
        end
        tessellation = Polygonal(points)
        @test area(tessellation) ≈ area(inner) rtol = 1e-6
        @test perimeter(tessellation) ≈ perimeter(inner) rtol = 1e-6
        @test centroid(tessellation) ≈ centroid(inner) rtol = 1e-6
    end

    # The parallel of an outline has one vertex where the parallels of two consecutive curves
    # meet: at a converging corner, a convex corner inward or a concave one outward, and at a
    # tangent junction, where the shared point moves along the shared normal. Where the two
    # diverge, an arc about the corner joins their ends, each moved along its own normal.
    @testset "the junctions of two parallels" begin
        at = Placement(0, 0)
        starts(outline) = [curve(0) for curve in first(outline.paths)]
        lengths(outline) = [perimeter(curve) for curve in first(outline.paths)]
        among(values, x) = any(v -> isapprox(v, x; rtol = 1e-12), values)
        @testset "a sharp quarter sector at the depth $e m" for e in
                                                                (1.0e-3, 2.0e-3, 3.0e-3)
            r = 10.0e-3
            inner = parallel(Contour(SectorShaped(0, r, π / 2, 0, 0, at)), -e)
            s = sqrt((r - e)^2 - e^2)
            p = complex(s + e, e - s) / sqrt(2)
            @test length(first(inner.paths)) == 3
            @test all(z -> among(starts(inner), z), (p, conj(p), e * sqrt(2)))
            @test sort(lengths(inner)) ≈
                  sort([s - e, s - e, (r - e) * (π / 2 - 2atan(e / s))]) rtol = 1e-12
        end
        @testset "a bent strand at the depth $e m" for e in (0.5e-3, 1.0e-3, 1.4e-3)
            ri, ro = 8.5e-3, 11.5e-3
            inner = parallel(Contour(SectorShaped(ri, ro, 0.3, 0, 0, at)), -e)
            so, si = sqrt((ro - e)^2 - e^2), sqrt((ri + e)^2 - e^2)
            p = (so + e * im) * cis(-0.15)
            q = (si - e * im) * cis(0.15)
            @test length(first(inner.paths)) == 4
            @test all(z -> among(starts(inner), z), (p, conj(p), q, conj(q)))
            @test sort(lengths(inner)) ≈
                  sort([so - si, so - si, (ro - e) * (0.3 - 2asin(e / (ro - e))),
                (ri + e) * (0.3 - 2asin(e / (ri + e)))]) rtol = 1e-12
        end
        @testset "a Milliken segment at the depth $e m" for e in (0.3e-3, 0.6e-3, 0.9e-3)
            R, ρ = 31.15e-3, 1.25e-3
            outline = Contour(SectorShaped(0, R, π / 3, 0, ρ, at))
            outer, back, side, tip = first(outline.paths)[1:4]
            inner = parallel(outline, -e)
            a, b = side(0), side(1)
            for point in (outer(1) * ((R - e) / R), a + (e / ρ) * (back.at(0) - a),
                b + (e / ρ) * (tip.at(0) - b))
                @test among(starts(inner), point)
            end
            @test length(first(inner.paths)) == length(first(outline.paths))
            @test among(lengths(inner), abs(b - a))
            @test among(lengths(inner), (ρ - e) * abs(back.span))
        end
        @testset "a reflex corner inward and a convex corner outward diverge" begin
            e = 1.0e-3
            inner = parallel(Contour(SectorShaped(0, 10.0e-3, 4π / 3, 0, 0, at)), -e)
            joint = only(filter(curve -> curve isa Arc && curve.r ≈ e, first(inner.paths)))
            @test abs(joint.at(0)) <= 1e-15
            @test joint(0) ≈ complex(e * sqrt(3) / 2, e / 2) rtol = 1e-12
            @test joint(1) ≈ complex(e * sqrt(3) / 2, -e / 2) rtol = 1e-12
            outer = parallel(Contour(Rectangular(4.0e-3, 2.0e-3)), 0.5e-3)
            joint = only(filter(first(outer.paths)) do curve
                curve isa Arc && abs(curve.at(0) - complex(2.0e-3, -1.0e-3)) <= 1e-15
            end)
            @test joint(0) ≈ complex(2.0e-3, -1.5e-3) rtol = 1e-12
            @test joint(1) ≈ complex(2.5e-3, -1.0e-3) rtol = 1e-12
        end
        @testset "two arcs at a corner" begin
            e = 0.5e-3
            a = Arc(Placement(-1.0e-3, 0, -π / 3), 2.0e-3, 2π / 3)
            b = Arc(Placement(1.0e-3, 0, 2π / 3), 2.0e-3, 2π / 3)
            inner = parallel(Contour([Curve{Float64}[a, b]]), -e)
            @test length(first(inner.paths)) == 2
            for point in (sqrt(1.25) * 1.0e-3im, -sqrt(1.25) * 1.0e-3im)
                @test any(z -> isapprox(z, point; atol = 1e-15), starts(inner))
            end
        end
        @testset "an elliptic arc at a corner" begin
            arc = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π)
            chord = Segment(complex(-3.0e-3, 0.0), complex(3.0e-3, 0.0))
            half = Contour([Curve{Float64}[arc, chord]])
            joint = only(filter(first(parallel(half, 0.5e-3).paths)) do curve
                curve isa Arc && abs(curve.at(0) + 3.0e-3) <= 1e-15
            end)
            @test joint(0) ≈ -3.5e-3 atol = 1e-15
            @test joint(1) ≈ complex(-3.0e-3, -0.5e-3) atol = 1e-15
            # Inward, the parallel of the arc meets that of the chord on the chord's.
            inner = parallel(half, -0.5e-3)
            @test length(first(inner.paths)) == 2
            @test all(z -> isapprox(imag(z), 0.5e-3; atol = 1e-15), starts(inner))
            @test first(first(inner.paths)).offset == -0.5e-3
        end
    end

    @testset "the parallel of a contour" begin
        t = 0.5e-3
        hand = Curve{Float64}[
        Segment(complex(-2.0e-3, -1.5e-3), complex(2.0e-3, -1.5e-3)),
        Arc(
            Placement(2.0e-3, -1.0e-3, -π / 2), t, π / 2),
        Segment(
            complex(2.5e-3, -1.0e-3), complex(2.5e-3, 1.0e-3)),
        Arc(
            Placement(2.0e-3, 1.0e-3, 0), t, π / 2),
        Segment(
            complex(2.0e-3, 1.5e-3), complex(-2.0e-3, 1.5e-3)),
        Arc(
            Placement(-2.0e-3, 1.0e-3, π / 2), t, π / 2),
        Segment(
            complex(-2.5e-3, 1.0e-3), complex(-2.5e-3, -1.0e-3)),
        Arc(
            Placement(-2.0e-3, -1.0e-3, π), t, π / 2)]
        outline = first(parallel(Contour(Rectangular(4.0e-3, 2.0e-3)), t).paths)
        @test length(outline) == length(hand)
        for (curve, expected) in zip(outline, hand), s in (0, 1 / 2, 1)

            @test curve(s) ≈ expected(s) atol = 1e-15
        end
        annulus = parallel(Contour(Tubular(1.0e-3, 3.0e-3, Placement(0, 0))), -t)
        @test all(arc -> arc.r ≈ 2.5e-3, first(annulus.paths))
        @test all(arc -> arc.r ≈ 1.5e-3, only(annulus.paths[2:end]))
        reflex = Contour(SectorShaped(0, 10.0e-3, 4π / 3, 0, 0, Placement(0, 0)))
        @test length(first(parallel(reflex, -1.0e-3).paths)) ==
              length(first(reflex.paths)) + 1
    end

    # The largest circle in a sector wider than π touches its apex and its outer arc, wherever
    # the sector lies. Measured: 1.6e-14 at 10 m from the origin.
    @testset "the inward parallel of a sector wider than π" begin
        r = 10.0e-3
        sector = SectorShaped(0, r, 4π / 3, 0, 0, Placement(0, 0))
        @test dimension(sector) ≈ r rtol = 1e-12
        for at in (Placement(0, 0), Placement(0, 10.0), Placement(3.0, -10.0, 0.7)),
            span in (4π / 3, 5π / 3)

            placed = SectorShaped(0, r, span, 0, 0, at)
            @test dimension(placed) ≈ r rtol = 1e-13
            @test parallel(Contour(placed), -0.45 * dimension(placed)) isa Contour{Float64}
        end
        for e in (1.0e-3, 2.5e-3, 4.5e-3)
            R, s = r - e, sqrt((r - e)^2 - e^2)
            outline = parallel(Contour(sector), -e)
            @test length(first(outline.paths)) == 4
            @test area(outline) ≈ R^2 * (4π / 3 - 2atan(e, s)) / 2 - e * s - π / 6 * e^2 rtol = 1e-12
        end
    end

    @testset "the inward parallel refuses a piece that vanishes" begin
        r = 10.0e-3
        reflex = Contour(SectorShaped(0, r, 4π / 3, 0, 0, Placement(0, 0)))
        @test parallel(reflex, -0.4999r) isa Contour{Float64}
        for e in (0.5001r, 0.51r)
            @test_throws DomainError parallel(reflex, -e)
            @test_throws "has degenerated: the distance across is $(dimension(reflex)) m" parallel(
                reflex, -e)
        end
        L = Contour(Polygonal([(0.0, 0.0), (0.004, 0.0), (0.004, 0.001),
            (0.001, 0.001), (0.001, 0.003), (0.0, 0.003)]))
        @test parallel(L, -0.4e-3) isa Contour{Float64}
        @test_throws DomainError parallel(L, -0.6e-3)
        @test_throws "has degenerated: the distance across is 0.001 m" parallel(
            L, -0.6e-3)
    end

    @testset "the least distance of two curves" begin
        least(a, b) = argmin(last, stationary(a, b))
        # Every pair on a common normal of two parallel segments is nearest.
        lower = Segment(complex(0.0, 0.0), complex(4.0e-3, 0.0))
        upper = Segment(complex(5.0e-3, 1.0e-3), complex(1.0e-3, 1.0e-3))
        s, t, d = least(lower, upper)
        @test d ≈ 1.0e-3 rtol = 1e-12
        @test upper(t) - lower(s) ≈ 1.0e-3im rtol = 1e-12
        segment = Segment(complex(-3.0e-3, -2.0e-3), complex(3.0e-3, -2.0e-3))
        half = Arc(Placement(0, 0, π), 1.0e-3, π)
        s, t, d = least(segment, half)
        @test segment(s) ≈ complex(0, -2.0e-3) atol = 1e-15
        @test half(t) ≈ complex(0, -1.0e-3) atol = 1e-15
        @test d ≈ 1.0e-3 rtol = 1e-12
        inner = Arc(Placement(0, 0, 0), 2.0e-3, π / 2)
        outer = Arc(Placement(0, 0, π / 4), 3.0e-3, π / 2)
        # Every pair at one angle of the common range [π/4, π/2] is nearest. The bounds are
        # two spacings of floating-point numbers at the radii and at the angle.
        s, t, d = least(inner, outer)
        φ = angle(inner(s))
        @test inner(s) ≈ 2.0e-3 * cis(φ) rtol = 2eps()
        @test outer(t) ≈ 3.0e-3 * cis(φ) rtol = 2eps()
        @test d ≈ 3.0e-3 - 2.0e-3 rtol = 2eps()
        @test π / 4 - 2eps(float(π)) <= φ <= π / 2 + 2eps(float(π))
        quarter = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2)
        moved = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, 0.5e-3)
        s, t, d = least(quarter, moved)
        @test d ≈ 0.5e-3 rtol = 1e-12
        @test abs(moved(t) - quarter(s)) ≈ 0.5e-3 rtol = 1e-12
        opposite = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, π, π / 2, 0.5e-3)
        s, t, d = least(quarter, opposite)
        @test (s, t) == (0, 1)
        @test d ≈ hypot(3.0e-3, 2.5e-3) rtol = 1e-12
        # Two arcs of different ellipses are nearest at their ends.
        another = EllipticArc(Placement(0, 0), 3.0e-3, 2.5e-3, π, π / 2)
        s, t, d = least(quarter, another)
        @test (s, t) == (1, 0)
        @test d ≈ hypot(3.0e-3, 2.0e-3) rtol = 1e-12
    end

    # The distance across the metal is twice the depth at which the inward parallel of the
    # outline first degenerates. The bent strand's inner arc closes between its two sides. A
    # sharp sector's sides close on its arc at its inscribed radius. A fully filleted outline
    # holds a disk of its fillet's radius, and an ellipse twice its smallest radius of curvature.
    @testset "the distance across the metal" begin
        at = Placement(0, 0)
        shapes = (
            ("bar", Rectangular(30.0e-3, 12.0e-3), 12.0e-3),
            ("bent strand", SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, at),
                2 * 8.5e-3 * sin(0.15) / (1 - sin(0.15))),
            ("bent tape", SectorShaped(14.95e-3, 15.05e-3, 5π / 3, 0, 0, at), 0.1e-3),
            ("rounded wedge",
                SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, at), 3.0e-3),
            ("Milliken segment", SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, at), 2.5e-3),
            ("sharp quarter", SectorShaped(0, 10.0e-3, π / 2, 0, 0, at),
                2 * 10.0e-3 * sin(π / 4) / (1 + sin(π / 4))),
            ("sharp third", SectorShaped(0, 10.0e-3, 2π / 3, 0, 0, at),
                2 * 10.0e-3 * sin(π / 3) / (1 + sin(π / 3))),
            ("perforated bar",
                LineCableModels.PerforatedShape(Rectangular(30.0e-3, 12.0e-3),
                    LineCableModels.AbstractShape{Float64}[Circular(2.0e-3)]), 4.0e-3),
            ("ellipse", Elliptic(3.0e-3, 2.0e-3), 2 * 2.0e-3^2 / 3.0e-3),
            ("round ellipse", Elliptic(2.1e-3, 2.0e-3), 2 * 2.0e-3^2 / 2.1e-3),
            ("duct wall",
                offset(Elliptic(30.0e-3, 20.0e-3), 3.0e-3),
                3.0e-3))
        @testset "at y = $y m" for y in (0.0, 10.0)
            place = Placement(0.0, y)
            circle = LineCableModels.resolve(place, Circular(1.5e-3))
            annulus = LineCableModels.resolve(place, Tubular(20.5e-3, 21.5e-3, Placement(0, 0)))
            @test dimension(circle) === 2 * 1.5e-3
            # The distance across a placed annulus differs from the difference of its radii by at
            # most the spacing of floating-point numbers at its coordinate y.
            @test dimension(annulus) ≈ 21.5e-3 - 20.5e-3 atol = eps(y)
            @testset "$id" for (id, shape, across) in shapes
                @test dimension(LineCableModels.resolve(place, shape)) ≈ across rtol = 1e-12
            end
            half = ArcPolygon(Curve{Float64}[
            EllipticArc(Placement(0, y), 3.0e-3, 2.0e-3, 0, π),
            Segment(complex(-3.0e-3, y), complex(3.0e-3, y))])
            @test dimension(half) ≈ 2.0e-3 rtol = 1e-12
        end
    end

    @testset "the downward support of an ellipse" begin
        ellipse = Elliptic(9.0e-3, 3.0e-3)
        for (shape, low) in (
            (ellipse, -3.0e-3im),
            (Elliptic(9.0e-3, 3.0e-3, Placement(0, 0, π / 2)), -9.0e-3im),
            (Elliptic(9.0e-3, 3.0e-3, Placement(0, 10)), complex(0, 10 - 3.0e-3)),
            (offset(ellipse, 1.0e-3), -4.0e-3im))
            @test support(Contour(shape), 3π / 2) ≈ -imag(low) atol = 1e-15
        end
        quarter = EllipticArc(Placement(0, 0), 9.0e-3, 3.0e-3, 0, π / 2)
        @test support(quarter, 3π / 2) ≈ 0 atol = 1e-15
    end

    @testset "the downward support of a strand of a course in a fill" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf))
        core = Terminal(:core, Solid(:core_metal, Circular(0.01), copper))
        wire, strand = Circular(0.001), Rectangular(0.004, 0.002)
        # The wires lie on the core, and the strands on the circle around the wires.
        course = repeat(Solid(:wires, wire, copper),
            CircularPattern(6, boundary(core), wire))
        bent = repeat(Solid(:strands, strand, copper),
            CircularPattern(3, Circular(far(first(course).shape)), strand))
        design = build(CableDesign, "mixed_courses", core,
            Terminal(:screen,
                Stranded(:fill, offset(core, 0.004), polymer, [course; bent])))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 2]], id = "mixed_courses")
        sector = regions(system)[8].shape
        @test support(Contour(sector), 3π / 2) ≈ 1.0 + 0.014sin(2 / 13)
    end

    @testset "the far distance is that of the farthest point" begin
        rectangle = LineCableModels.resolve(Placement(0.01, 0), Rectangular(4.0e-3, 2.0e-3))
        @test far(rectangle) ≈ hypot(0.012, 0.001) rtol = 1e-14
        sector = LineCableModels.resolve(Placement(0.02, 0, π / 2),
            SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, Placement(0, 0)))
        @test far(sector) ≈
              sqrt(0.02^2 + 11.5e-3^2 + 2 * 0.02 * 11.5e-3 * sin(0.15)) rtol = 1e-14
        ellipse = Elliptic(3.0e-3, 2.0e-3, Placement(0, 0.01))
        @test far(ellipse) ≈ 0.012 rtol = 1e-14
        @test far(Contour(ellipse)) ≈ 0.012 rtol = 1e-14
        arc = EllipticArc(Placement(0, 0.01), 3.0e-3, 2.0e-3, π, π / 2)
        @test far(arc) ≈ hypot(3.0e-3, 0.01) rtol = 1e-14
    end

    @testset "a hole that touches its outer leaves no metal" begin
        shape = LineCableModels.PerforatedShape(Rectangular(0.25, 0.125),
            LineCableModels.AbstractShape{Float64}[Circular(0.03125, Placement(0, 0.03125))])
        @test dimension(shape) == 0
    end

    @testset "an elliptic arc's least offset is its ellipse's convex bound" begin
        limit = -dimension(Elliptic(9.0e-3, 3.0e-3)) / 2
        @test EllipticArc(Placement(0, 0), 9.0e-3, 3.0e-3, 0, 2π, nextfloat(limit)).offset ==
              nextfloat(limit)
        @test_throws DomainError EllipticArc(
            Placement(0, 0), 9.0e-3, 3.0e-3, 0, 2π, prevfloat(limit))
        base = EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, π, -π)
        least = -dimension(reverse(base)) / 2
        @test EllipticArc(Placement(0, 0), 3.0e-3, 2.0e-3, π, -π, nextfloat(least)).offset ==
              nextfloat(least)
        @test_throws DomainError EllipticArc(
            Placement(0, 0), 3.0e-3, 2.0e-3, π, -π, prevfloat(least))
    end

    @testset "a small hole far from the sides keeps the bar's dimension" begin
        shape = LineCableModels.PerforatedShape(Rectangular(30.0e-3, 12.0e-3),
            LineCableModels.AbstractShape{Float64}[Circular(0.5e-3)])
        @test dimension(shape) ≈ 6.0e-3 - 0.5e-3 rtol = 1e-12
    end

    @testset "the area and centroid of a layer infer" begin
        t = 0.5e-3
        inner = Rectangular(4.0e-3, 2.0e-3, Placement(0.01, 0.02))
        layer = offset(inner, t)
        @test @inferred(area(layer)) ≈ 2 * (4.0e-3 + 2.0e-3) * t + π * t^2 rtol = 1e-12
        @test @inferred(centroid(layer)) ≈ complex(0.01, 0.02) rtol = 1e-12
    end

    @testset "a rectangle placed by its constructor" begin
        at = Placement(0.01, -0.02, π / 7)
        placed = Rectangular(4.0e-3, 2.0e-3, at)
        moved = LineCableModels.resolve(at, Rectangular(4.0e-3, 2.0e-3))
        @test area(placed) == area(moved)
        @test centroid(placed) == centroid(moved)
        @test far(placed) == far(moved)
        @test support(placed, 0.3) == support(moved, 0.3)
    end

    @testset "the apsides of a curve about a point" begin
        @test apsides(Segment(complex(1.0, -1.0), complex(1.0, 2.0)), 0.0im) ==
              (near = 1 / 3, far = 1.0)
        @test apsides(Arc(Placement(3.0, 0.0, π / 2), 1.0, π), 0.0im).near == 0.5
        # About its center, both apsides of an arc are its start, with no derivative.
        @test apsides(Arc(Placement(0.0, 0.0, 0.3), 1.0, π), 0.0im) == (near = 0, far = 0)
        @test ForwardDiff.derivative(
            r -> apsides(Arc(Placement(0.0, 0.0, 0.3), r, π), 0.0im).far, 0.5) == 0
        @test @inferred(distance(Arc(Placement(3.0, 0.0, π / 2), 1.0, π))) == 2.0
        @test @inferred(distance(Segment(complex(1.0, -1.0), complex(1.0, 2.0)))) ≈ 1.0
        @test @inferred(distance(EllipticArc(Placement(0, 10e-3), 3e-3, 2e-3, 0, 2π))) ≈
              8e-3 rtol = 1e-12
    end

    @testset "the distance across shapes with elliptic arcs" begin
        D = Contour([
            Curve{Float64}[EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π),
        Segment(complex(-20e-3, 0.0), complex(-20e-3, -1e-3)),
        Segment(complex(-20e-3, -1e-3), complex(20e-3, -1e-3)),
        Segment(complex(20e-3, -1e-3), complex(20e-3, 0.0))]])
        @test dimension(D) == 0.002
        @test dimension(LineCableModels.PerforatedShape(Rectangular(40e-3, 20e-3),
            [Elliptic(8e-3, 4e-3)])) == 0.006
        @test dimension(LineCableModels.PerforatedShape(Elliptic(30e-3, 20e-3),
            [Circular(10e-3)])) == 0.01
        # Two ellipses that are not one moved along its normals, and two elliptic holes.
        @test dimension(LineCableModels.PerforatedShape(Elliptic(30e-3, 20e-3),
            [Elliptic(10e-3, 15e-3)])) ≈ 5e-3 rtol = 1e-12
        @test dimension(LineCableModels.PerforatedShape(Rectangular(80e-3, 20e-3),
            [Elliptic(8e-3, 4e-3, Placement(-20e-3, 0)),
                Elliptic(8e-3, 4e-3, Placement(20e-3, 0))])) ≈ 6e-3 rtol = 1e-12
    end

    @testset "the directional support of a shape is its contour's" begin
        for shape in (Circular(3e-3, Placement(1e-3, 2e-3)),
            Tubular(1e-3, 3e-3, Placement(-2e-3, 1e-3)),
            Elliptic(4e-3, 2e-3, Placement(1e-3, -2e-3, 0.3)),
            Polygonal([(0.0, 0.0), (4e-3, 0.0), (0.0, 3e-3)], Placement(1e-3, 1e-3, 0.2)))
            for φ in (0, π / 2, π, 3π / 2, 0.7)
                @test support(shape, φ) == support(Contour(shape), φ)
            end
        end
    end

    @testset "the winding about a point and a point in a contour" begin
        @test winding(Segment(complex(1.0, 0.0), complex(0.0, 1.0)), 0.0im) ≈ 0.25
        @test winding(Arc(Placement(0, 0), 1e-3, π), 0.5e-3im) ≈
              (atan(-1, -0.75) + 2π) / 2π
        @test winding(Arc(Placement(0, 0), 1e-3, 2π), 0.0im) ≈ 1
        @test winding(Arc(Placement(0, 0), 1e-3, 2π), complex(2e-3)) ≈ 0 atol = 1e-15
        @test complex(0.0) ∈ Contour(Circular(1e-3))
        @test complex(2e-3) ∉ Contour(Circular(1e-3))
        @test complex(0.0) ∉ Contour(Tubular(1e-3, 2e-3))
        @test complex(1.5e-3) ∈ Contour(Tubular(1e-3, 2e-3))
        arc = EllipticArc(Placement(0, 0), 10e-3, 1e-3, π / 2 - 0.1, 0.2, -1.5e-3)
        m = (arc(1 / 2) + (arc(0) + arc(1)) / 2) / 2
        u, v = arc(0) - m, arc(1) - m
        @test winding(arc, m) ≈ (angle(conj(u) * v) + 2π) / 2π
        duct = offset(Elliptic(30e-3, 20e-3), 3e-3)
        @test complex(31.5e-3) ∈ Contour(duct)
        @test complex(0.0) ∉ Contour(duct)
        @test complex(34e-3) ∉ Contour(duct)
        @test @inferred(complex(0.0) ∈ Contour(Circular(1e-3)))
        @test @inferred(complex(31.5e-3) ∈ Contour(duct))
    end

    @testset "a content apart from a hole" begin
        @test isdisjoint(Circular(0.5e-3, Placement(5e-3, 0.0)), Circular(2e-3))
        @test !isdisjoint(Circular(0.5e-3, Placement(2e-3, 0.0)), Circular(2e-3))
        @test isdisjoint(Circular(0.5e-3, Placement(5e-3, 0.0)), Rectangular(2e-3, 2e-3))
        @test !isdisjoint(Circular(0.5e-3, Placement(1e-3, 0.0)), Rectangular(2e-3, 2e-3))
        # No line separates a square from the angle around its corner, nor two bent strips
        # of neighboring courses. An outline inside another overlaps it.
        angle = Polygonal([(0, 0), (3e-3, 0), (3e-3, 1e-3), (1e-3, 1e-3), (1e-3, 3e-3),
            (0, 3e-3)])
        square(x) = Rectangular(1e-3, 1e-3, Placement(x, x))
        strip(r, φ) = only(repeat(Rectangular(8e-3, 1e-3),
            CircularPattern(1; r, start_angle = φ)))
        drawn(shape) = LineCableModels.DataModel.ArcPolygon(first(Contour(shape).paths))
        disc(x) = Circular(0.5e-3, Placement(x, x))
        for (A, B, apart) in (
            (square(1.5e-3), angle, true), (square(1.4e-3), angle, false),
            (square(0.5e-3), angle, false), (disc(1.5e-3), angle, true),
            (disc(1.4e-3), angle, false),
            (Rectangular(1e-3, 1e-3), Rectangular(3e-3, 3e-3), false),
            (Elliptic(3e-3, 1e-3), drawn(Circular(5e-3)), false),
            (Elliptic(3e-3, 1e-3), Elliptic(3e-3, 1e-3, Placement(6e-3, 0)), true),
            (Elliptic(3e-3, 1e-3), Elliptic(1e-3, 3e-3, Placement(4e-3, 0)), true),
            (strip(10e-3, 0), strip(11e-3, 0.1), true),
            (strip(10e-3, 0), strip(10e-3, 0.1), false),
            (strip(10e-3, 0), strip(10.9e-3, 0.1), false),
            (drawn(strip(10e-3, 0)), drawn(strip(11e-3, 0.1)), true),
            (drawn(strip(10e-3, 0)), drawn(strip(10e-3, 0.1)), false),
            (drawn(strip(10e-3, 0)), drawn(strip(10.9e-3, 0.1)), false))
            @test isdisjoint(A, B) == isdisjoint(B, A) == apart
        end
    end

    # A margin k places a content k tolerances clear of the circle, or into it when negative.
    @testset "a shape touches a circle within the tolerance of containment" begin
        r, w = 0.017, 0.5e-3
        tolerance = sqrt(eps(r)) * max(1.0, r)
        A = Circular(r, Placement(0.01, -0.02))
        for (k, touches) in ((0.0, true), (-0.9, true), (0.9, true), (-1.2, false),
            (1.2, false))
            inside = Circular(w, Placement(0.01 + r - w - k * tolerance, -0.02))
            outside = Circular(w, Placement(0.01 + r + w + k * tolerance, -0.02))
            @test istangent(inside, A) == touches
            @test istangent(outside, A) == touches
        end
        sector = SectorShaped(0.01, 0.012, π / 3, 0.0, 0.0, Placement(0.01, -0.02, 0.25))
        @test istangent(sector, Circular(0.01, Placement(0.01, -0.02)))
        @test istangent(sector, Circular(0.012, Placement(0.01, -0.02)))
        @test !istangent(sector, Circular(0.011, Placement(0.01, -0.02)))
        @test @inferred(istangent(Circular(w, Placement(r - w, 0.0)), Circular(r)))
        @test @inferred(istangent(sector, Circular(0.012, Placement(0.01, -0.02))))
        # Uncertainties larger than the tolerance: the nominal values decide.
        @test istangent(Circular(w ± 1e-6, Placement(r - w, 0.0)), Circular(r ± 1e-6))
        @test !istangent(Circular(w ± 1e-6, Placement(r - w + 1.2tolerance, 0.0)),
            Circular(r ± 1e-6))
    end

    # The radii of this annulus lie in two binades. An overlap of 1.5e-9 m exceeds the
    # tolerance of the inner radius alone.
    @testset "an annulus compares a content with each circle within its own tolerance" begin
        A = Tubular(0.0155, 0.017)
        hole, rim = Circular(A.ri), Circular(A.ro)
        inner = sqrt(eps(A.ri)) * max(1.0, A.ri)
        outer = sqrt(eps(A.ro)) * max(1.0, A.ro)
        w = 0.5e-3
        for (k, admitted) in ((-1.2, false), (-0.9, true))
            at_hole = Circular(w, Placement(A.ri + w + k * inner, 0.0))
            at_rim = Circular(w, Placement(A.ro - w - k * outer, 0.0))
            @test (at_hole ⊆ A) == admitted
            @test istangent(at_hole, hole) == admitted
            @test (at_rim ⊆ A) == admitted
            @test istangent(at_rim, rim) == admitted
        end
        into = Circular(w, Placement(A.ri + w - 1.5e-9, 0.0))
        @test !(into ⊆ A)
        @test !istangent(into, hole)
    end

    @testset "the area and moment of a curve about a point and of a path" begin
        segment = Segment(complex(1.0, 0.0), complex(0.0, 1.0))
        @test @inferred(area(segment, 0.0im)) == 0.5
        @test @inferred(moment(segment, 0.0im)) ≈ complex(1 / 6, 1 / 6) rtol = 1e-12
        circle = Arc(Placement(0, 0), 1.0, 2π)
        @test @inferred(area(circle, complex(1.0))) ≈ π rtol = 1e-12
        @test @inferred(moment(circle, complex(1.0))) ≈ -π rtol = 1e-12
        ellipse = EllipticArc(Placement(0, 0), 3.0, 2.0, 0, 2π, 0.5)
        A = 6π + 0.5 * perimeter(Elliptic(3.0, 2.0)) + 0.25π
        @test @inferred(area(ellipse, complex(3.5))) ≈ A rtol = 1e-12
        @test @inferred(moment(ellipse, complex(3.5))) ≈ -3.5A rtol = 1e-12
        path = first(Contour(Rectangular(4.0e-3, 2.0e-3, Placement(0.01, 0.02))).paths)
        @test @inferred(area(path)) ≈ 8.0e-6 rtol = 1e-12
        @test @inferred(moment(path)) ≈ complex(0.01, 0.02) .* 8.0e-6 rtol = 1e-12
    end

    @testset "a wedge far from the origin keeps its area and centroid" begin
        S0 = SectorShaped(0, 10e-3, 2π / 3, 1e-3 / sin(π / 3), 1.5e-3, Placement(0.0, 0.0))
        S10 = SectorShaped(
            0, 10e-3, 2π / 3, 1e-3 / sin(π / 3), 1.5e-3, Placement(0.0, 10.0))
        @test area(S10) ≈ area(S0) rtol = 1e-12
        @test abs(centroid(S10) - 10.0im - centroid(S0)) <= 1e-14
        C0 = Contour(offset(S0, 0.5e-3))
        C10 = Contour(offset(S10, 0.5e-3))
        @test area(C10) ≈ area(C0) rtol = 1e-12
        @test abs(centroid(C10) - 10.0im - centroid(C0)) <= 1e-14
    end

    @testset "a curve reversed twice is itself" begin
        for curve in (Segment(complex(0.0, 0.0), complex(1.0e-3, 2.0e-3)),
            Arc(Placement(1.0e-3, 0, 0.25), 2.0e-3, 0.5),
            EllipticArc(Placement(0, 0, 0.25), 3.0e-3, 2.0e-3, 0.25, 0.5, 0.5e-3))
            @test reverse(reverse(curve)) == curve
        end
    end

    @testset "a placed shape and an offset layer hold against the check they do not take" begin
        validate = LineCableModels.validate
        at = Placement(1.0e-3, -2.0e-3, 0.3)
        strand = SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, Placement(0, 0))
        outline = offset(strand, 0.5e-3).outer
        polygon = Polygonal([(0.0, 0.0), (4.0e-3, 0.0), (4.0e-3, 3.0e-3), (0.0, 3.0e-3)])
        arc = EllipticArc(Placement(0, 0, 0.2), 4.0e-3, 2.0e-3, 0.1, 1.5, 0.3e-3)
        for shape in (outline, LineCableModels.resolve(at, outline))
            @test validate(shape) === shape
        end
        @test LineCableModels.resolve(at, polygon) == Polygonal(polygon.vertices, at)
        @test LineCableModels.resolve(at, arc) ==
              EllipticArc(at * arc.at, arc.a, arc.b, arc.φ0, arc.span, arc.offset)
        # The typed constructors take no check, since a derivation of the package calls
        # them on a value that it derived from a checked one.
        crossed = [(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]
        @test_throws DomainError Polygonal(crossed)
        @test Polygonal{Float64}([complex(v...) for v in crossed], Placement(0.0, 0.0)).vertices ==
              [complex(v...) for v in crossed]
        @test_throws DomainError EllipticArc(Placement(0, 0), 4.0e-3, 2.0e-3, 0.0, 0.0)
        @test EllipticArc{Float64}(Placement(0.0, 0.0), 4.0e-3, 2.0e-3, 0.0, 0.0, 0.0).span ==
              0
        open = Curve{Float64}[Segment(complex(0.0, 0.0), complex(1.0, 0.0)), Segment(
            complex(1.0, 0.0), complex(1.0, 1.0))]
        @test_throws DomainError ArcPolygon(open)
        @test ArcPolygon{Float64}(open).outer == open
    end
end
