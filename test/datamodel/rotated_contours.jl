using InteractiveUtils: subtypes
using LineCableModels.BaseGeometry: Contour, parallel, dimension

include("shape_gallery.jl")

@testset "a rotated copy of a shape has the same contour" begin
    gallery = shape_gallery()
    @testset "the gallery holds every concrete shape type" begin
        family = Any[LineCableModels.AbstractShape]
        for type in family
            append!(family, subtypes(type))
        end
        @test Set(Base.typename(typeof(shape)).wrapper for shape in gallery) ==
              Set(filter(
            type -> !isabstracttype(type) &&
                    parentmodule(type) === LineCableModels.DataModel, family))
    end
    # A placement rounds each coordinate in two products, two sums, a sine and a cosine.
    # Each magnitude is below 1/16 m, with error at most 4eps(1/16). Either order places
    # each point twice and rounds the sum of two rotations below 8 rad. That angular
    # rounding moves a point within 0.01 m of its center by less than 4eps(1/16).
    # The copies of each point differ by at most 24eps(1/16).
    bound = 24eps(1 / 16)
    @testset "$(nameof(typeof(shape))) turned by $α rad" for shape in gallery,
        α in (0.3, 2.0, -1.1)

        at = Placement(0.0, 0.0, α)
        placed = Contour(LineCableModels.resolve(at, shape))
        turned = LineCableModels.resolve(at, Contour(shape))
        paths = placed.paths
        turned_paths = turned.paths
        @test length.(paths) == length.(turned_paths)
        @test [typeof.(path) for path in paths] == [typeof.(path) for path in turned_paths]
        @test maximum(maximum(abs, curve(t) .- turned_curve(t))
        for (path, turned_path) in zip(paths, turned_paths)
        for (curve, turned_curve) in zip(path, turned_path) for t in (0, 1 / 2, 1)) <=
              bound
    end
end

# A circle computes its area from its radius. The contour of the circle gives the area by
# the integrals that serve every outline. The gallery has every concrete type of
# cross-section, and each quantity below has one value by either computation. The closed
# forms and the integrals differ by 1.1e-15 relative at most, on the area of the rectangle.
# A coordinate of a centroid differs by 1.4e-17 m at most.
@testset "each quantity of a shape is its contour's" begin
    @testset "$(nameof(typeof(shape)))" for shape in shape_gallery()
        contour = Contour(shape)
        @test area(shape) ≈ area(contour) rtol = 1.0e-14
        @test perimeter(shape) ≈ perimeter(contour) rtol = 1.0e-14
        @test maximum(abs, centroid(shape) .- centroid(contour)) <= 8eps(1 / 16)
        @test support(shape) ≈ support(contour) rtol = 1.0e-14
        @test distance(shape) ≈ distance(contour) rtol = 1.0e-14
        @test dimension(shape) ≈ dimension(contour) rtol = 1.0e-14
        for φ in (0.0, 0.7, 2.1, 3.9, 5.5)
            @test support(shape, φ) ≈ support(contour, φ) rtol = 1.0e-14
        end
    end
end

# An offset declares a layer around a cross-section, and the layer has two outlines. The
# inner one is the outline of the cross-section inside it. The outer one is the parallel of
# that outline at the thickness. Each point of an outline of the layer lies on its curve,
# whatever method resolves the layer. Each point of the curve lies on the outline. The
# distance across the layer is its thickness.
#
# A placement moves a point to the origin. The distance between the point and a path is
# then the least `distance` of the curves of the path. Every point lies within 0.05 m of
# the origin. A placement there has an error of 6.9e-18 m at most on a coordinate.
@testset "the layer of an offset lies between the outline and its parallel" begin
    bound = 16eps(1 / 16)
    @testset "$(nameof(typeof(shape))) under $t m" for shape in shape_gallery(),
        t in (1.0e-4, 7.0e-4)

        outline = Contour(boundary(shape))
        layer = Contour(LineCableModels.resolve(shape, Offset(t)))
        @test length(layer.paths[2:end]) == 1
        for (drawn, expected) in ((first(layer.paths), first(parallel(outline, t).paths)),
            (only(layer.paths[2:end]), first(outline.paths)))
            for (path, other) in ((drawn, expected), (expected, drawn))
                @test maximum(
                    minimum(distance(LineCableModels.resolve(Placement(-p), curve))
                    for curve in other)
                for p in (curve(s) for curve in path for s in 0:(1 / 8):1)) <= bound
            end
        end
        @test dimension(LineCableModels.resolve(shape, Offset(t))) ≈ t atol = bound
    end
end

# No check of the ends runs where a cross-section builds its contour. Each such method
# closes its paths, the sector's in each of its forms.
@testset "the contour of each shape is closed" begin
    at = Placement(0.012, -0.007, 0.4)
    sectors = [SectorShaped(ri, 10.0e-3, span, apex, fillet, at)
               for (ri, span, apex, fillet) in (
        (0, 2π, 0, 0), (4.0e-3, 2π, 0, 0), (0, 2π / 3, 0, 0), (4.0e-3, 2π / 3, 0, 0),
        (0, 2π / 3, 1.0e-3, 0), (4.0e-3, 2π / 3, 1.0e-3, 0),
        (0, 2π / 3, 1.0e-3, 1.0e-3), (4.0e-3, 2π / 3, 1.0e-3, 1.0e-3))]
    @testset "$(nameof(typeof(shape)))" for shape in
                                            [shape_gallery(); sectors;
                                             Tubular(0, 3.0e-3, at)]
        contour = Contour(shape)
        @test LineCableModels.validate(contour) === contour
    end
end
