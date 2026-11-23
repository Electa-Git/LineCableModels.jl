using Makie: Makie, Poly, Axis
using GeometryBasics: GeometryBasics, Point2d
using Measurements: measurement
using LineCableModels.BaseGeometry: Contour, draw

include("../datamodel/shape_gallery.jl")

@testset "Makie extension" begin
    @testset "a shape is a polygon with the holes and the area of its contour" begin
        for shape in shape_gallery()
            polygon = only(Makie.convert_arguments(Poly, shape))
            @test length(polygon.interiors) == length(Contour(shape).holes)
            # 256 chords per turn: the polygon of a circle is 1.0e-4 below its area.
            @test abs(GeometryBasics.area(polygon.exterior)) -
                  sum(hole -> abs(GeometryBasics.area(hole)), polygon.interiors;
                init = 0.0) ≈ area(shape) rtol = 2.0e-4
        end
    end

    @testset "a path gives each vertex once, the start of its first curve last" begin
        for (shape, count) in ((Rectangle(4.0e-3, 2.0e-3), 4), (Circle(2.0e-3), 256))
            path = Contour(shape).outer
            vertices = draw(Poly, path)
            @test length(vertices) == count
            @test allunique(vertices)
            # The end of each curve is a vertex. The end of the last curve is the start of
            # the first.
            @test vertices[(count ÷ length(path)) .* (1:length(path))] ≈
                  [Point2d(nominal.(curve(1))) for curve in path]
            @test last(vertices) ≈ Point2d(nominal.(first(path)(0)))
        end
    end

    @testset "a design, a system and a blueprint are one polygon per region, in its material" begin
        problem = only(problem
        for (name, problem) in REFERENCES
        if name == "coaxial_circular_strands")
        design = only(problem.system.designs)
        blueprint = LineCableModels.flatten(design)
        # The blueprint has one region per conductor and per layer, where the design has
        # one per wire.
        @test length(blueprint.regions) == 8 < length(design.regions)
        for subject in (design, problem.system, blueprint)
            spec = Makie.convert_arguments(Poly, subject)
            polygons = only(spec.args)
            @test length(polygons) == length(subject.regions)
            @test polygons == [only(Makie.convert_arguments(Poly, placed.shape))
                   for placed in subject.regions]
            @test spec.kwargs[:color] ==
                  [Makie.to_color(placed.source.material) for placed in subject.regions]
        end
        @test Makie.plottype(design) === Poly
        @test Makie.plottype(blueprint) === Poly
        @test Makie.preferred_axis_attributes(Axis, design).title == design.id
        @test Makie.preferred_axis_attributes(Axis, blueprint).title == design.id
    end

    @testset "a conductor's color is graded by its resistivity" begin
        copper = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
        steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
        uncertain = Material(:conductor, measurement(1.7241e-8, 1.0e-10), 1.0, 1.0, 20.0,
            0.00393)
        @test Makie.to_color(copper) != Makie.to_color(steel)
        @test Makie.to_color(uncertain) == Makie.to_color(copper)
    end
end
