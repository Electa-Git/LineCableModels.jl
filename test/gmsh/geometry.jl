function geometry_entities(path)
    points = Dict{Int, NTuple{3, Float64}}()
    entities = Dict(name => Dict{Int, Vector{Int}}()
    for name in ("Line", "Circle", "Curve Loop", "Plane Surface"))
    patches = 0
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
        count = match(r"^NumAnnularPatches = (\d+);", line)
        count === nothing || (patches = parse(Int, count[1]))
    end
    return (; points, entities, patches)
end

@testset "Gmsh geometry" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    Geometry, FieldModel = extension.Geometry, extension.FieldModel
    Strand, Solid = extension.Strand, extension.Solid
    options = ComputationOptions(GmshBackend, FEM)
    @testset "the circle rule counts segments" begin
        for (τ, count) in ((1e-3, 96), (1e-2, 48), (1e-4, 384), (2.0, 12))
            @test extension.segments(τ) == count
        end
    end
    @testset "the mesh parameters of round, annular and strip sections" begin
        dimension = LineCableModels.BaseGeometry.dimension
        controls = merge(options.overrides, (ConductorThicknessElements = 3,))
        for (x, radius) in ((LineCableModels.Elliptic(3.0e-3, 2.0e-3), 2.0e-3^2 / 3.0e-3),
            (LineCableModels.Elliptic(9.0e-3, 3.0e-3), 1.0e-3),
            (LineCableModels.Elliptic(3.0e-3, 3.0e-3), 3.0e-3), (Circular(2.0e-3), 2.0e-3))
            for (construction, h) in ((Solid(), radius / 5), (Strand(), radius))
                s = @inferred extension.section(x, x, construction, controls)
                @test s.h ≈ h atol = 1e-15
                @test s.width ≈ radius atol = 1e-15
                @test (s.divisions, s.fraction, s.depth) == (5, 0.5, 0)
            end
        end
        annulus = Tubular(1.0e-3, 3.0e-3)
        for construction in (Solid(), Strand())
            s = @inferred extension.section(annulus, annulus, construction, controls)
            @test s.h ≈ 1.0e-3 rtol = 1e-12
            @test s.width ≈ 2.0e-3 rtol = 1e-12
            @test (s.divisions, s.fraction, s.depth) == (3, 0.45, 0)
        end
        # The insulated wire's layer, 1 mm thick at the radius 43.5 mm, region 2 of its model.
        insulated = FieldModel(Dict(REFERENCES)["two_insulated_wires"], FEM())
        for (patches, τ, h) in ((0, 1e-3, 0.5e-3), (1, 1e-3, 2π * 43.5e-3 / 96),
            (1, 1e-2, 2π * 43.5e-3 / 48))
            override = (ThinLayerStrips = patches, ConductorGeometryTolerance = τ)
            s = extension.section(insulated, 2, merge(controls, override))
            @test s.h ≈ h rtol = 1e-12
            @test s.width ≈ 1.0e-3 rtol = 1e-12
            @test (s.divisions, s.fraction, s.depth) == (3, 0.45, 0)
        end
        band = offset(Rectangular(4.0e-3, 2.0e-3), 0.5e-3)
        fill = LineCableModels.PerforatedShape(band,
            LineCableModels.AbstractShape{Float64}[Circular(0.2e-3, Placement(0, 1.25e-3))])
        for shape in (band, fill)
            s = @inferred extension.section(shape, shape, Solid(), controls)
            @test s.h ≈ 0.25e-3 rtol = 1e-12
            @test s.width ≈ 0.5e-3 rtol = 1e-12
            @test (s.divisions, s.fraction, s.depth) == (3, 0.45, 0)
        end
        # A strip's size h reads the sides of `resolve(at, x)`, and its width the `dimension`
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
                for (construction, n) in ((Solid(), 5), (Strand(), 2))
                    s = @inferred extension.section(shape, shape, construction, controls)
                    @test s.h ≈ side / n rtol = 1e-12
                    @test s.width === dimension(shape)
                    @test s.width ≈ width atol = 1e-14
                    @test s.depth === 0.45 * dimension(shape)
                    @test (s.divisions, s.fraction) == (5, 0.45)
                end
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
                radius = LineCableModels.BaseGeometry.far(system.designs[t].outer)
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
            extension.cut!(geometry, rectangle)
            extension.cut!(geometry, neighbor)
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

    # The wires of a pressed strand share faces, and two wires that share a face do not
    # always end it at the same points. A wire beside the sector shares a stretch of the
    # sector's own curve, and its arc crosses the arc of a rounded corner at 2°. Each
    # shared stretch is one curve of the drawing. The curves that bound the surfaces of
    # the cable together are then the curves of its outline.
    @testset "the regions of $n pressed strands tile the outline" for n in (1, 3)
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        wedge = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        names = (:a, :b, :c)[1:n]
        members = map(names) do name
            strand = Terminal(name,
                stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
                    lay = LayRatio(12), boundary = wedge, packing = PowerDiagram(),
                    fill = Material(:insulator, Inf), start_angle = π / 6, tag = :wires))
            return Stack(strand, CablePart(:insulation, offset(strand, 1.1e-3), pvc))
        end
        design = build(CableDesign, "pressed",
            Enclosure(:filler, Circular(13.57e-3), pvc, cores(members; r = 0)))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[name => k for (k, name) in enumerate(names)]], id = "pressed", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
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
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        air = Material(:insulator, Inf)
        pvc = Material(:insulator, Inf, 3)
        bore = Enclosure(:duct, LineCableModels.Elliptic(30e-3, 20e-3), air,
            [Terminal(:core, CablePart(:core, Circular(0.01), copper))])
        design = build(CableDesign, "duct_wall", bore,
            CablePart(:wall, offset(bore, 3e-3), pvc))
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
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        wall = extension.section(FieldModel(problem, FEM()), length(system.regions),
            options.overrides)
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
                geometry, first(Contour(LineCableModels.resolve(Placement(0, -1), design.outer)).paths))
            @test repeated.curves == geometry.outlines[1].curves
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "an annular fill around round and rectangular courses" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, Inf)
        metal = Terminal(:core, CablePart(:core_metal, Circular(0.01), copper))
        wire, strip = Circular(0.001), Rectangular(0.004, 0.002)
        course = repeat(CablePart(:wires, wire, copper),
            CircularPattern(6, boundary(metal), wire))
        strips = repeat(CablePart(:strands, strip, copper),
            CircularPattern(3, Circular(maximum(part -> far(part.shape), course)), strip))
        design = build(CableDesign, "mixed_courses", metal,
            Terminal(:screen, Group(:fill, offset(metal, 0.004), polymer, [course;
                                                                           strips])))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 2]], id = "mixed_courses", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        plan = extension.compartments(last(system.regions).shape)
        @test (
            plan.center, plan.inner_radius, plan.outer_radius, plan.shell_outer_radius) ==
              (complex(0.0, -1.0), 0.01, 0.012, 0.014)
        @test plan.angles ≈ collect(0:5) .* (π / 3)
        @test length(plan.holes) == 6
        @test length(plan.outer_spans) == 3
        @test first.(plan.outer_spans) ≈ [2 / 13 + k * 2π / 3 for k in 0:2]
        @test last.(plan.outer_spans) ≈ fill(2π / 3 - 4 / 13, 3)
        model = FieldModel(problem, FEM())
        strand = extension.section(model, 8, options.overrides)
        @test [strand.h, strand.width, strand.depth] ≈ [0.001, 0.002, 0.45 * 0.002] rtol = 1e-12
        container = extension.section(model, length(system.regions), options.overrides)
        @test container.h ≈ 0.002 rtol = 1e-12
        @test container.width ≈ 0.004 rtol = 1e-12
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test length.(geometry.surfaces) == [fill(1, 7); fill(5, 3); 9]
            @test length(gmsh.model.getEntities(2)) == 31
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "an armour moved within the tolerance of containment keeps its fill" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, Inf)
        steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
        moves = (-1.5e-9, -1e-10, 1e-12, 1e-10, 1.5e-9)
        @testset "the pattern radius moved by $δ m" for δ in moves
            metal = Terminal(:core, CablePart(:core, Circular(21.5e-3), copper))
            layer = CablePart(:bedding, offset(metal, 3.0e-3), polymer)
            armour = Terminal(:armour,
                Group(:armour_fill, offset(layer, 4.0e-3), polymer,
                    helical.(
                        repeat(CablePart(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3 + δ)),
                        LayRatio(10), 26.5e-3 + δ)))
            design = build(CableDesign, "armour", metal, layer, armour,
                CablePart(:jacket, offset(armour, 4.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :armour => 2]], id = "armour", line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(rho = 100);
                frequencies = [50.0])
            index = findfirst(region -> region.shape isa LineCableModels.PerforatedShape,
                system.regions)
            plan = extension.compartments(system.regions[index].shape)
            @test length(plan.holes) == 40
            @test plan.outer_radius == plan.shell_outer_radius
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
            @test length(geometry.surfaces) == length(problem.system.regions)
            @test length(geometry.outlines) == length(problem.system.designs)
            @test length(geometry.patches) == frozen.patches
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
                # Calls to draw visit two conductors and two outlines: four paths. Each of
                # the eight patches makes its own loop outside the registry.
                @test length(geometry.loops) == 4
            finally
                gmsh.model.remove()
                gmsh.finalize()
            end
        end
        @testset "Insulated wires without strips" begin
            reference = last(REFERENCES[2])
            problem = LineParametersProblem(reference.system, reference.earth;
                temperature = reference.temperature,
                frequencies = reference.frequencies[1:10:end])
            gmsh.initialize()
            try
                geometry = build(Geometry, FieldModel(problem, FEM()),
                    ComputationOptions(GmshBackend, FEM; overrides = (ThinLayerStrips = 0,)))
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

    @testset "Touching trefoil" begin
        reference = last(REFERENCES[2])
        design = first(reference.system.designs)
        R = 0.0425 + 1.0e-3
        placements = [Placement(-R, -1), Placement(R, -1),
            Placement(0, -1 + sqrt(3) * R)]
        system = build(CableSystem, fill(design, 3), placements;
            connections = [[:core => 1], [:core => 2], [:core => 3]],
            id = "touching_trefoil", line_length = 1.0)
        problem = LineParametersProblem(system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test isempty(geometry.holes.air)
            @test isempty(geometry.pockets.air)
            @test length(geometry.holes.earth) == 1
            @test length(geometry.pockets.earth) == 1
            # The three cables around the pocket form one group, numbered by the first.
            mktempdir() do directory
                mkpath(joinpath(directory, "input"))
                data = extension.make_geometry(directory, FieldModel(problem, FEM()), options)
                @test [cable.Contact for cable in data.FEMCable] == [0, 0, 0]
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end

    @testset "Flat row" begin
        reference = last(REFERENCES[2])
        design = first(reference.system.designs)
        R = 0.0425 + 1.0e-3
        placements = [Placement(-2R, -1), Placement(0, -1), Placement(2R, -1)]
        system = build(CableSystem, fill(design, 3), placements;
            connections = [[:core => 1], [:core => 2], [:core => 3]],
            id = "touching_row", line_length = 1.0)
        problem = LineParametersProblem(system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        gmsh.initialize()
        try
            geometry = build(Geometry, FieldModel(problem, FEM()), options)
            @test isempty(geometry.holes.air)
            @test isempty(geometry.pockets.air)
            @test length(geometry.holes.earth) == 1
            @test isempty(geometry.pockets.earth)
            # Cables in contact that enclose no pocket do not form a group.
            mktempdir() do directory
                mkpath(joinpath(directory, "input"))
                data = extension.make_geometry(directory, FieldModel(problem, FEM()), options)
                @test [cable.Contact for cable in data.FEMCable] == [0, 1, 2]
            end
        finally
            gmsh.model.remove()
            gmsh.finalize()
        end
    end
end
