using Makie: Makie, Poly, Axis
using GeometryBasics: GeometryBasics, Point2d
using Measurements: measurement
using LineCableModels.BaseGeometry: Contour, draw

include("../datamodel/shape_gallery.jl")

@testset "Makie extension" begin
    @testset "a shape is a polygon with the holes and the area of its contour" begin
        for shape in shape_gallery()
            polygon = only(Makie.convert_arguments(Poly, shape))
            @test length(polygon.interiors) == length(Contour(shape).paths[2:end])
            # 256 chords per turn: the polygon of a circle is 1.0e-4 below its area.
            @test abs(GeometryBasics.area(polygon.exterior)) -
                  sum(hole -> abs(GeometryBasics.area(hole)), polygon.interiors;
                init = 0.0) ≈ area(shape) rtol = 2.0e-4
        end
    end

    @testset "a path gives each vertex once, the start of its first curve last" begin
        for (shape, count) in ((Rectangular(4.0e-3, 2.0e-3), 4), (Circular(2.0e-3), 256))
            path = first(Contour(shape).paths)
            vertices = draw(Poly, path)
            @test length(vertices) == count
            @test allunique(vertices)
            # The end of each curve is a vertex. The end of the last curve is the start of
            # the first.
            @test vertices[(count ÷ length(path)) .* (1:length(path))] ≈
                  [Point2d(reim(nominal(curve(1)))) for curve in path]
            @test last(vertices) ≈ Point2d(reim(nominal(first(path)(0))))
        end
    end

    @testset "a design, a system and the data of a cable are one polygon per region, in its material" begin
        problem = only(problem
        for (name, problem) in REFERENCES
        if name == "coaxial_circular_strands")
        design = only(problem.system.designs)
        data = CableData(design)
        # The data have one region per conductor and per layer, where the design has
        # one per wire.
        @test length(data.regions) == 8 < length(regions(design))
        for subject in (design, problem.system, data)
            spec = Makie.convert_arguments(Poly, subject)
            polygons = only(spec.args)
            @test length(polygons) == length(regions(subject))
            # The perforated regions come first, then the others, each in the subject's order.
            drawn = regions(subject)[sortperm([!(placed.shape isa
                                                                  PerforatedShape)
                                                                for placed in
                                                                    regions(subject)])]
            @test spec.kwargs[:color] ==
                  [Makie.to_color(placed.material) for placed in drawn]
        end
        # In the design, the outermost circle takes 128 chords and a wire max(32, 128√(r/R)).
        # The fill between the wires has no interior left, and an annulus keeps its one hole.
        R = far(boundary(design))
        polygons = only(Makie.convert_arguments(Poly, design).args)
        drawn = regions(design)[sortperm([!(placed.shape isa
                                                            PerforatedShape)
                                                          for placed in regions(design)])]
        tagged = Dict(placed.tag => polygon
        for (placed, polygon) in zip(drawn, polygons))
        @test length(tagged[:armour_jacket].exterior) == 128
        @test length(tagged[:core_centre].exterior) ==
              ceil(Int, max(32, 128 * sqrt(1.5e-3 / R))) == 32
        @test isempty(tagged[:core_fill].interiors)
        @test length(tagged[:core_insulation].interiors) == 1
        # At 128 chords per turn, the outermost circle is 4.0e-4 below its area.
        @test 1 - abs(GeometryBasics.area(tagged[:armour_jacket].exterior)) / (π * R^2) ≈
              4.0e-4 rtol = 0.01
        @test Makie.plottype(design) === Poly
        @test Makie.plottype(data) === Poly
        @test Makie.preferred_axis_attributes(Axis, design).title == design.id
        @test Makie.preferred_axis_attributes(Axis, data).title == design.id
    end

    @testset "a hole that no region has as its cross-section stays a hole" begin
        # The fill of the pipe contains the three insulated cores, whose outlines are no region.
        problem = only(problem
        for (name, problem) in REFERENCES
        if name == "three_cores_steel_pipe")
        design = only(unique(problem.system.designs))
        polygons = only(Makie.convert_arguments(Poly, design).args)
        drawn = regions(design)[sortperm([!(placed.shape isa
                                                            PerforatedShape)
                                                          for placed in regions(design)])]
        @test [length(polygon.interiors) for polygon in polygons] ==
              [length(Contour(placed.shape).paths[2:end]) for placed in drawn]
        @test length(first(polygons).interiors) == 3
    end

    @testset "a conductor's color is graded by its resistivity" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        steel = Material(:conductor;
            electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
        uncertain = Material(:conductor;
            electric = (; rho = measurement(1.7241e-8, 1.0e-10), alpha = 0.00393))
        @test Makie.to_color(copper) != Makie.to_color(steel)
        @test Makie.to_color(uncertain) == Makie.to_color(copper)
    end
end
