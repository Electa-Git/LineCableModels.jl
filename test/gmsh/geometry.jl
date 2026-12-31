function geometry_entities(path)
    points = Dict{Int, NTuple{3, Float64}}()
    entities = Dict(name => Dict{Int, Vector{Int}}()
    for name in ("Line", "Circle", "Curve Loop", "Plane Surface"))
    for line in eachline(path)
        entity = match(r"^(Point|Line|Circle|Curve Loop|Plane Surface)\((\d+)\)\s*=\s*\{([^}]*)\};", line)
        if entity !== nothing
            name, tag, entries = entity.captures
            values = split(entries, ',')
            if name == "Point"
                points[parse(Int, tag)] = Tuple(parse.(Float64, values[1:3]))
            else
                entities[name][parse(Int, tag)] = parse.(Int, values)
            end
        end
    end
    return (; points, entities)
end

@testset "Gmsh geometry" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    Geometry, FieldModel = extension.Geometry, extension.FieldModel
    options = ComputationOptions(GmshBackend, FEM)
    @testset "the circle rule counts segments" begin
        for (τ, count) in ((1e-3, 96), (1e-2, 48), (1e-4, 384), (2.0, 12))
            @test extension.segments(τ) == count
        end
    end
    @testset "the mesh parameters of round, annular and cornered sections" begin
        dimension = LineCableModels.BaseGeometry.dimension
        controls = merge(options.overrides, (ConductorThicknessElements = 3,))
        for (x, radius) in ((LineCableModels.Elliptic(3.0e-3, 2.0e-3), 2.0e-3^2 / 3.0e-3),
            (LineCableModels.Elliptic(9.0e-3, 3.0e-3), 1.0e-3),
            (LineCableModels.Elliptic(3.0e-3, 3.0e-3), 3.0e-3), (Circular(2.0e-3), 2.0e-3))
            s = @inferred extension.section(x, x, controls)
            @test s.h ≈ radius atol = 1e-15
            @test s.width ≈ radius atol = 1e-15
            @test (s.divisions, s.fraction, s.depth) == (5, 0.5, 0)
        end
        annulus = Tubular(1.0e-3, 3.0e-3)
        s = @inferred extension.section(annulus, annulus, controls)
        @test s.h ≈ 1.0e-3 rtol = 1e-12
        @test s.width ≈ 2.0e-3 rtol = 1e-12
        @test (s.divisions, s.fraction, s.depth) == (3, 0.45, 0)
        band = offset(Rectangular(4.0e-3, 2.0e-3), 0.5e-3)
        fill = LineCableModels.PerforatedShape(band,
            LineCableModels.AbstractShape{Float64}[Circular(0.2e-3, Placement(0, 1.25e-3))])
        for shape in (band, fill)
            s = @inferred extension.section(shape, shape, controls)
            @test s.h ≈ 0.25e-3 rtol = 1e-12
            @test s.width ≈ 0.5e-3 rtol = 1e-12
            @test (s.divisions, s.fraction, s.depth) == (3, 0.45, 0)
        end
        # The size h reads the sides of `resolve(at, x)`, and the width the `dimension`
        # of that shape. At the placement 1.2 m away, the rectangle's `dimension` is
        # 2.9e-15 m off its 2 mm. The band is a layer by its two outlines, as above, however
        # it is declared.
        sector = LineCableModels.SectorShaped(2.0e-3, 5.0e-3, π / 3, 0, 0, Placement(0, 0))
        polygon = LineCableModels.Polygonal([
            (0.0, 0.0), (0.004, 0.0), (0.005, 0.003), (0.002, 0.005), (-0.001, 0.003)])
        square = LineCableModels.Polygonal(
            [(-5.0e-3, -5.0e-3), (5.0e-3, -5.0e-3), (5.0e-3, 5.0e-3), (-5.0e-3, 5.0e-3)])
        for (x, side, width) in ((Rectangular(4.0e-3, 2.0e-3), 2.0e-3, 2.0e-3),
            (sector, 3.0e-3, dimension(sector)), (square, 10.0e-3, 10.0e-3),
            (polygon, dimension(polygon), dimension(polygon)))
            for at in (Placement(0, 0), Placement(0, 10.0), Placement(0.3, -1.2, 0.7))
                shape = LineCableModels.resolve(at, x)
                s = @inferred extension.section(shape, shape, controls)
                @test s.h ≈ side / 2 rtol = 1e-12
                @test s.width === dimension(shape)
                @test s.width ≈ width atol = 1e-14
                @test s.depth === 0.45 * dimension(shape)
                @test (s.divisions, s.fraction) == (5, 0.45)
            end
        end
    end

    # The measurement line of each wire is the vertical under its center up to its
    # insulation, 1 mm thick, then the segment to the nearest point of its metal.
    @testset "the measurement line of a wire crosses its insulation to its metal" begin
        model = FieldModel(Dict(REFERENCES)["two_insulated_wires"], FEM())
        gmsh.initialize()
        try
            geometry = build(Geometry, model, options)
            system = model.problem.system
            for (t, at) in enumerate(system.placements)
                x, y = reim(geometry.targets[t].vertices)
                radius = LineCableModels.BaseGeometry.far(boundary(system.designs[t]))
                @test x ≈ [at.x, at.x] atol = 1e-12
                @test y ≈ [at.y - radius, at.y - radius + 1.0e-3] atol = 1e-12
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "rectangle vertices split neighboring edges" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        gmsh.initialize()
        try
            gmsh.model.add("rectangles")
            geometry = Geometry(model, options)
            @test geometry.segments == 96
            # Draw the smaller neighbor first to register its vertices on the edge.
            neighbor = Contour([
                Curve{Float64}[
            Segment(complex(2.0, 0.5), complex(3.0, 0.5)),
            Segment(complex(3.0, 0.5), complex(3.0, 1.5)),
            Segment(complex(3.0, 1.5), complex(2.0, 1.5)),
            Segment(complex(2.0, 1.5), complex(2.0, 0.5))]])
            rectangle = Contour([
                Curve{Float64}[
            Segment(complex(0.0, 0.0), complex(2.0, 0.0)),
            Segment(complex(2.0, 0.0), complex(2.0, 2.0)),
            Segment(complex(2.0, 2.0), complex(0.0, 2.0)),
            Segment(complex(0.0, 2.0), complex(0.0, 0.0))]])
            neighbor = draw(geometry, first(neighbor.paths))
            rectangle = draw(geometry, first(rectangle.paths))
            @test length(rectangle.curves) == 6
            @test length(intersect(abs.(rectangle.curves), abs.(neighbor.curves))) == 1
            @test Set(minmax(imag(geometry.positions[p]), imag(geometry.positions[q]))
            for (p, q) in keys(geometry.lines)
            if real(geometry.positions[p]) == real(geometry.positions[q]) == 2.0) ==
                  Set([(0.0, 0.5), (0.5, 1.5), (1.5, 2.0)])
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    # The test cuts the ends of the neighbor's segments before it draws a curve. The larger
    # rectangle comes first, and `draw` splits it at them.
    @testset "a cut neighbor splits an edge drawn before it" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        gmsh.initialize()
        try
            gmsh.model.add("rectangles")
            geometry = Geometry(model, options)
            neighbor = Contour([
                Curve{Float64}[
            Segment(complex(2.0, 0.5), complex(3.0, 0.5)),
            Segment(complex(3.0, 0.5), complex(3.0, 1.5)),
            Segment(complex(3.0, 1.5), complex(2.0, 1.5)),
            Segment(complex(2.0, 1.5), complex(2.0, 0.5))]])
            rectangle = Contour([
                Curve{Float64}[
            Segment(complex(0.0, 0.0), complex(2.0, 0.0)),
            Segment(complex(2.0, 0.0), complex(2.0, 2.0)),
            Segment(complex(2.0, 2.0), complex(0.0, 2.0)),
            Segment(complex(0.0, 2.0), complex(0.0, 0.0))]])
            extension.cut!(geometry, rectangle, Inf)
            extension.cut!(geometry, neighbor, Inf)
            @test isempty(geometry.points)
            rectangle = draw(geometry, first(rectangle.paths))
            neighbor = draw(geometry, first(neighbor.paths))
            @test length(rectangle.curves) == 6
            @test length(intersect(abs.(rectangle.curves), abs.(neighbor.curves))) == 1
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    # The lowest point of the wire lies on the upper side of the insulation of the bar. The two
    # regions beside that side, the insulation and the filler, share its two pieces.
    #
    # What it guards: before 279799199, a wire declared after the bar split that side in the
    # filler alone. No field crossed the side, and Y between the wire and the bar was 20 to 60
    # times too small, without an error.
    @testset "a wire on a flat side splits it in both regions, $order" for order in
                                                                           (1:2, 2:-1:1)
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf, eps_r = 2.3))
        bar = Terminal(:bar, Solid(:bar, Rectangular(20.0e-3, 5.0e-3), copper))
        insulated = Group(bar, Solid(:insulation, offset(bar, 1.1e-3), polymer))
        wire = Terminal(:wire,
            Solid(:wire, Circular(1.5e-3, Placement(4.0e-3, 5.1e-3)), copper))
        filler = Enclosure(:filler, Circular(17.0e-3), polymer, [insulated, wire][order])
        design = build(CableDesign, "flat", filler)
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:bar => 1, :wire => 2]], id = "flat", line_length = 1.0)
        model = FieldModel(
            LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies = [50.0]), FEM())
        gmsh.initialize()
        try
            gmsh.option.setNumber("General.Verbosity", 0)
            geometry = build(Geometry, model, options)
            sides = map((:insulation, :filler)) do tag
                i = findfirst(region -> region.tag === tag, model.regions)
                return filter(extension.curves(geometry.surfaces[i])) do c
                    curve = geometry.curves[c]
                    return curve isa Segment &&
                           imag(curve(0)) ≈ imag(curve(1)) ≈ -1 + 3.6e-3
                end
            end
            @test length(first(sides)) == 2
            @test allequal(sides)
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    # Two circles touch from outside or one inside the other, where each also has a quarter
    # cut. At x = 50 m, the spacing of the coordinates is 7e-12 rad on the smaller circle.
    # The chords have the size of the region, or a part of a turn of the smaller circle.
    @testset "two circles in contact end in chords of one length, x = $x m, $side, h = $h m" for x in
                                                                                                 (
            0.0, 50.0),
        (side, distance) in (("outside", 3.5e-3), ("inside", 1.5e-3)), h in (20.0e-6, 1.0)

        r, R = 1.0e-3, 2.5e-3
        contact = complex(x, -1.0) + R * cis(0.3)
        circles = (Circular(r, Placement(complex(x, -1.0) + distance * cis(0.3), 0.3)),
            Circular(R, Placement(complex(x, -1.0), 0.3)))
        gmsh.initialize()
        try
            gmsh.model.add("contact")
            geometry = Geometry(FieldModel(last(first(REFERENCES)), FEM()), options)
            contours = Contour.(circles)
            foreach(contour -> extension.cut!(geometry, contour, h), contours)
            extension.cut!(geometry)
            drawn = [draw(geometry, only(contour.paths)).curves for contour in contours]
            gmsh.model.geo.synchronize()
            for tags in drawn
                chords = filter(tag -> gmsh.model.getType(1, tag) == "Line", abs.(tags))
                @test length(tags) == 6
                @test length(chords) == 2
                for chord in chords
                    lengths = [abs(geometry.positions[p] - contact)
                               for p in geometry.ends[chord]]
                    @test minimum(lengths) <= 1e-12
                    @test maximum(lengths) ≈ min(h, 2π * r / geometry.segments) rtol = 1e-3
                end
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    # A wire touches a layer of 50 µm, whose elements have half its thickness. The chords of
    # that contact are as long as an element, in a refined mesh too. With chords of 25 µm,
    # Gmsh refused such a mesh at a quarter of the size.
    @testset "the chords of a contact have the size of the elements, factor $m" for m in
                                                                                    (
        1.0, 0.25)
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf, eps_r = 2.3))
        core = Terminal(:core, Solid(:core, Circular(5.0e-3), copper))
        wire = Solid(:wire, Circular(1.0e-3, Placement(6.0e-3, 0)), copper)
        screen = Terminal(
            :screen, Stranded(:bed, offset(core, 2.0e-3), polymer, [wire]))
        design = build(CableDesign, "wire-on-layer", core, screen,
            Solid(:layer, offset(screen, 50.0e-6), polymer))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1, :screen => 2]], id = "wire-on-layer",
            line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0)); frequencies = [50.0])
        refined = ComputationOptions(GmshBackend, FEM; mesh_size_factor = m)
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), refined)
            @test minimum(values(geometry.chords)) ≈ m * 25.0e-6 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    # The wires of a pressed strand share faces, and two wires that share a face do not
    # always end it at the same points. A wire beside the sector shares a stretch of the
    # sector's own curve, and its arc crosses the arc of a rounded corner at 2°. Each
    # shared stretch is one curve of the drawing. The curves that bound the surfaces of
    # the cable together are then the curves of its outline.
    @testset "the regions of $n pressed strands tile the outline" for n in (1, 3)
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
        wedge = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        names = (:a, :b, :c)[1:n]
        members = map(names) do name
            strand = Terminal(name,
                stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
                    lay = LayRatio(12), boundary = wedge, packing = PowerDiagram(),
                    fill = Material(:insulator; electric = (; rho = Inf)), start_angle = π /
                                                                                         6, tag = :wires))
            return Group(strand, Solid(:insulation, offset(strand, 1.1e-3), pvc))
        end
        design = build(CableDesign, "pressed",
            Enclosure(:filler, Circular(13.57e-3), pvc, cores(members; r = 0)))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[name => k for (k, name) in enumerate(names)]], id = "pressed", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100)); frequencies = [50.0])
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test length(geometry.surfaces) == 21n + 1
            @test extension.curves(reduce(vcat, geometry.surfaces)) ==
                  sort(abs.(only(geometry.outlines).curves))
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "a hole 1 µm inside a circle lies in its face" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        gmsh.initialize()
        try
            gmsh.model.add("walk")
            geometry = Geometry(model, options)
            # The hole passes 1 µm inside the circle at the angle 17π/64.
            at = Placement(8.999e-3 * cos(17π / 64), 8.999e-3 * sin(17π / 64))
            circle = draw(geometry, first(Contour(Circular(10e-3)).paths))
            hole = draw(geometry, first(Contour(Circular(1e-3, at)).paths))
            apart = draw(geometry, first(Contour(Circular(1e-3, Placement(20e-3, 0.0))).paths))
            surfaces, outside = extension.walk!(geometry, (circle.curves, -hole.curves))
            @test length(surfaces) == 1
            @test isempty(outside)
            surfaces, outside = extension.walk!(geometry, (circle.curves, -apart.curves))
            @test length(surfaces) == 1
            @test Set(only(outside)) == Set(-apart.curves)
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "an elliptic arc is drawn once and reused in either sense" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        gmsh.initialize()
        try
            gmsh.model.add("elliptic")
            geometry = Geometry(model, options)
            for offset in (0.0, 0.5e-3)
                arc = LineCableModels.BaseGeometry.EllipticArc(
                    Placement(0.1, 0.2, π / 6), 3.0e-3, 2.0e-3, π / 8, 3π / 4, offset)
                reversed = LineCableModels.BaseGeometry.EllipticArc(
                    arc.at, arc.a, arc.b, arc.φ0 + arc.span, -arc.span, offset)
                drawn = draw(geometry, arc)
                stored = length(geometry.curves)
                @test draw(geometry, reversed) == -reverse(drawn)
                @test draw(geometry, arc) == drawn
                @test length(geometry.curves) == stored
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "the chord of an elliptic arc of equal axes is the circular arc's" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        chord = LineCableModels.BaseGeometry.direction
        gmsh.initialize()
        try
            for offset in (0.0, 0.4e-3), (φ0, span) in ((π / 8, π / 4), (3π / 8, -π / 4))

                gmsh.model.add("chord")
                geometry = Geometry(model, options)
                elliptic = only(draw(geometry,
                    LineCableModels.BaseGeometry.EllipticArc(
                        Placement(0.1, 0.2), 3.0e-3, 3.0e-3, φ0, span, offset)))
                radius = 3.0e-3 + offset
                circular = only(draw(geometry,
                    LineCableModels.BaseGeometry.Arc(Placement(0.1, 0.2, φ0), radius, span)))
                for sense in (1, -1), ds in (1e-5, 1e-4)

                    @test chord(geometry, sense * elliptic, ds) ≈
                          chord(geometry, sense * circular, ds) atol = 1e-12
                end
                gmsh.model.remove()
            end
        finally
            gmsh.finalize()
        end
    end

    @testset "the boundary walk turns at the elliptic arcs of the D and the duct" begin
        reference = last(first(REFERENCES))
        model = FieldModel(reference, FEM())
        D = Contour([
            LineCableModels.BaseGeometry.Curve{Float64}[
        LineCableModels.BaseGeometry.EllipticArc(Placement(0, 0), 20e-3, 5e-3, 0, π),
        LineCableModels.BaseGeometry.Segment(complex(-20e-3, 0.0), complex(-20e-3, -1e-3)),
        LineCableModels.BaseGeometry.Segment(complex(-20e-3, -1e-3), complex(20e-3, -1e-3)),
        LineCableModels.BaseGeometry.Segment(complex(20e-3, -1e-3), complex(20e-3, 0.0))]])
        gmsh.initialize()
        try
            gmsh.model.add("D")
            geometry = Geometry(model, options)
            outline = draw(geometry, first(D.paths))
            surfaces, outside = extension.walk!(geometry, (outline.curves,))
            @test length(surfaces) == 1
            @test isempty(outside)
            gmsh.model.remove()
            gmsh.model.add("duct")
            geometry = Geometry(model, options)
            duct = draw(geometry, first(Contour(LineCableModels.Elliptic(30e-3, 20e-3)).paths))
            core = draw(geometry, first(Contour(Circular(10e-3)).paths))
            surfaces, outside = extension.walk!(geometry, (duct.curves, -core.curves))
            @test length(surfaces) == 1
            @test isempty(outside)
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "the parallel of an elliptical duct is drawn within the tolerance" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 3))
        bore = Enclosure(:duct, LineCableModels.Elliptic(30e-3, 20e-3), air,
            [Terminal(:core, Solid(:core, Circular(0.01), copper))])
        design = build(CableDesign, "duct_wall", bore,
            Solid(:wall, offset(bore, 3e-3), pvc))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "duct_wall", line_length = 1.0)
        arc = LineCableModels.BaseGeometry.EllipticArc(
            Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, 0.5e-3)
        @test LineCableModels.BaseGeometry.turn(arc) ≈ 1 / 4 rtol = 1e-12
        @test LineCableModels.BaseGeometry.perimeter(arc) ≈
              0.003 * 1.3221199657742158 + 0.5e-3 * π / 2 rtol = 1e-12
        @test LineCableModels.BaseGeometry.perimeter(LineCableModels.BaseGeometry.EllipticArc(
            Placement(0, 0), 3.0e-3, 2.0e-3, 0, π / 2, 0)) ≈
              0.003 * 1.3221199657742158 rtol = 1e-12
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [0.1])
        (; shape) = last(regions(system))
        wall = extension.section(shape, shape, options.overrides)
        @test wall.h ≈ 1.5e-3 rtol = 1e-12
        @test wall.width ≈ 3e-3 rtol = 1e-12
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            gmsh.model.geo.synchronize()
            points = Tuple{Float64, Float64}[]
            for tag in geometry.outlines[1].curves
                low, high = gmsh.model.getParametrizationBounds(1, abs(tag))
                parameters = collect(range(only(low), only(high); length = 4096))
                tag < 0 && reverse!(parameters)
                for parameter in parameters
                    xyz = gmsh.model.getValue(1, abs(tag), [parameter])
                    push!(points, (xyz[1], xyz[2]))
                end
                @test geometry.curves[abs(tag)] isa LineCableModels.BaseGeometry.EllipticArc
                @test geometry.curves[abs(tag)].offset == 3e-3
            end
            A_d = sum(points[k][1] * points[mod1(k + 1, length(points))][2] -
                      points[k][2] * points[mod1(k + 1, length(points))][1]
            for k in eachindex(points)) / 2
            @test abs((A_d - π * 30e-3 * 20e-3) /
                      (0.12 * 1.3221199657742158 * 3e-3 + π * 3e-3^2) - 1) <= 1e-3
            repeated = draw(
                geometry, first(Contour(LineCableModels.resolve(Placement(0, -1), boundary(design))).paths))
            @test repeated.curves == geometry.outlines[1].curves
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    # One core in a duct: the filler of an enclosure, and a layer of a group. The size depends
    # on the cross-section alone.
    @testset "a layer and a filler of one cross-section have one size, the core at $at" for (
        duct, at) in (
        (Circular(12.0e-3), 0.0im), (Circular(12.0e-3), -8.0e-3im),
        (Rectangular(36.0e-3, 26.0e-3), 13.0e-3 + 0.0im),
        (boundary(offset(Rectangular(30.0e-3, 20.0e-3), 3.0e-3)), -9.0e-3im))
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf, eps_r = 2.3))
        core = Circular(4.0e-3, Placement(at))
        metal = Terminal(:core, Solid(:core, core, copper))
        sizes = map(((Enclosure(:fill, duct, polymer, [metal]),),
            (metal, Solid(:fill, LineCableModels.PerforatedShape(duct, [core]), polymer)))) do parts
            design = build(CableDesign, "duct", parts...)
            (; shape) = only(r for r in regions(design) if r.tag === :fill)
            return extension.section(shape, shape, options.overrides)
        end
        @test allequal(sizes)
        gap = 2 * (area(duct) - area(core)) / (perimeter(duct) + perimeter(core))
        @test first(sizes).width ≈ gap rtol = 1e-12
    end

    @testset "a layer of $t m around a sector has half its thickness" for t in
                                                                          (1.0e-4, 3.0e-3)
        sector = boundary(offset(
            SectorShaped(0, 10.0e-3, 2π / 3, 1.0e-3, 1.5e-3,
                Placement(0, 0)), 1.0e-3))
        layer = offset(sector, t)
        @test extension.section(layer, layer, options.overrides).h ≈ t / 2 rtol = 1e-10
    end

    @testset "an annular fill around round and rectangular courses" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf))
        metal = Terminal(:core, Solid(:core_metal, Circular(0.01), copper))
        wire, strip = Circular(0.001), Rectangular(0.004, 0.002)
        course = repeat(Solid(:wires, wire, copper),
            CircularPattern(6, boundary(metal), wire))
        strips = repeat(Solid(:strands, strip, copper),
            CircularPattern(3, Circular(maximum(part -> far(part.shape), course)), strip))
        design = build(CableDesign, "mixed_courses", metal,
            Terminal(:screen,
                Stranded(:fill, offset(metal, 0.004), polymer, [course; strips])))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 2]], id = "mixed_courses", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100)); frequencies = [50.0])
        strand, container = map((8, length(regions(system)))) do i
            (; shape) = regions(system)[i]
            return extension.section(shape, shape, options.overrides)
        end
        @test [strand.h, strand.width, strand.depth] ≈ [0.001, 0.002, 0.45 * 0.002] rtol = 1e-12
        @test container.h ≈ 0.002 rtol = 1e-12
        @test container.width ≈ 0.004 rtol = 1e-12
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test length.(geometry.surfaces) == [fill(1, 7); fill(5, 3); 3]
            @test length(gmsh.model.getEntities(2)) == 25
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "an armour moved within the tolerance of containment keeps its fill" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = Inf))
        steel = Material(:conductor;
            electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
        moves = (-1.5e-9, -1e-10, 1e-12, 1e-10, 1.5e-9)
        @testset "the pattern radius moved by $δ m" for δ in moves
            metal = Terminal(:core, Solid(:core, Circular(21.5e-3), copper))
            layer = Solid(:bedding, offset(metal, 3.0e-3), polymer)
            armour = Terminal(:armour,
                Stranded(:armour_fill, offset(layer, 4.0e-3), polymer,
                    helical.(
                        repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3 + δ)),
                        LayRatio(10), 26.5e-3 + δ)))
            design = build(CableDesign, "armour", metal, layer, armour,
                Solid(:jacket, offset(armour, 4.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :armour => 2]], id = "armour", line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100));
                frequencies = [50.0])
            index = findfirst(region -> region.shape isa LineCableModels.PerforatedShape,
                regions(system))
            gmsh.initialize()
            try
                geometry = build(Geometry, FieldModel(problem, FEM()), options)
                @test length(geometry.surfaces[index]) == 40
            finally
                gmsh.model.remove()
                gmsh.finalize()
            end
        end
    end

    @testset "$case" for (case, reference) in REFERENCES
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        frozen = geometry_entities(joinpath(
            @__DIR__, "..", "references", case, "physical.geo"))
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test length(geometry.surfaces) == length(regions(problem.system))
            @test length(geometry.outlines) == length(problem.system.designs)
            mktempdir() do directory
                path = joinpath(directory, "physical.geo_unrolled")
                gmsh.write(path)
                actual = geometry_entities(path)
                @test length(actual.points) == length(frozen.points)
                @test keys(actual.points) == keys(frozen.points)
                difference = maximum(maximum(abs.(actual.points[tag] .- xyz))
                for (tag, xyz) in frozen.points)
                @test difference <= 1e-12
                for name in ("Line", "Circle", "Curve Loop", "Plane Surface")
                    @test length(actual.entities[name]) == length(frozen.entities[name])
                    @test actual.entities[name] == frozen.entities[name]
                end
                # The measurement line of each terminal has an even number of points. All but the last
                # lie on one vertical, in ascending order.
                for t in eachindex(problem.system.terminals)
                    x, y = reim(geometry.targets[t].vertices)
                    @test iseven(length(y))
                    @test allequal(x[1:(end - 1)])
                    @test issorted(y[1:(end - 1)])
                end
                mkpath(joinpath(directory, "input"))
                extension.make_geometry(directory, FieldModel(problem, FEM()), options)
                written = joinpath(directory, "input", "physical.geo")
                @test !isfile(written * "_unrolled")
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "Registry loops" begin
        @testset "Bare wires" begin
            reference = last(REFERENCES[1])
            problem = LineParametersProblem(reference.system, reference.earth;
                temperature = reference.temperature,
                frequencies = reference.frequencies[1:10:end])
            gmsh.initialize()
            try
                geometry = build(Geometry, FieldModel(problem, FEM()), options)
                # Calls to draw visit two regions and two outlines: four paths. Each wire's
                # circle serves its region and its outline.
                @test length(geometry.loops) == 2
            finally
                gmsh.model.remove()
                gmsh.finalize()
            end
        end
        @testset "Insulated wires" begin
            reference = last(REFERENCES[2])
            problem = LineParametersProblem(reference.system, reference.earth;
                temperature = reference.temperature,
                frequencies = reference.frequencies[1:10:end])
            gmsh.initialize()
            try
                geometry = build(Geometry, FieldModel(problem, FEM()), options)
                # Calls to draw visit two conductors and two insulations with an outer path
                # and a hole each. With the two outlines, there are eight paths.
                # Each insulation's outer circle serves the outline. The hole of an
                # insulation runs clockwise and has its own loop, beside its conductor's.
                @test length(geometry.loops) == 6
                @test isempty(geometry.patches)
                @test all(==(1), length.(geometry.surfaces))
                @test length(gmsh.model.getEntities(2)) == 4
            finally
                gmsh.model.remove()
                gmsh.finalize()
            end
        end
    end

    # Outlines that touch each other or the ground surface lie 1e-3 of their radii apart in the
    # model, by one factor on the placements about the ground surface. Each is then one hole
    # of its medium.
    @testset "a film separates $case" for (case, y, air) in (
        ("a buried trefoil", -1.0, 0), ("a buried row", -1.0, 0),
        ("wires in a row on the ground", 43.5e-3, 3),
        ("wires in a row under the ground surface", -43.5e-3, 0))
        reference = last(REFERENCES[2])
        design = first(reference.system.designs)
        R = 43.5e-3
        placements = case == "a buried trefoil" ?
                     trefoil(design; spacing = 2R, at = Placement(0.3, y)) :
                     flat(design; n = 3, spacing = 2R, at = Placement(0.3, y))
        system = build(CableSystem, fill(design, 3), placements;
            connections = [[:core => k] for k in 1:3], id = "film", line_length = 1.0)
        problem = LineParametersProblem(system, reference.earth; frequencies = [1.0e3])
        model = FieldModel(problem, FEM())
        at = model.problem.system.placements
        @test [p.x for p in at] ≈ [0.3 + 1.001 * (p.x - 0.3) for p in placements] rtol = 1e-12
        @test [p.y for p in at] ≈ [1.001 * p.y for p in placements] rtol = 1e-12
        @test problem.system.placements == placements
        gmsh.initialize()
        try
            geometry = build(Geometry, model, options)
            @test length.((geometry.holes.air, geometry.holes.earth)) == (air, 3 - air)
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end
    @testset "cables apart keep their placements" begin
        for (_, problem) in REFERENCES
            @test FieldModel(problem, FEM()).problem.system === problem.system
        end
    end
end
