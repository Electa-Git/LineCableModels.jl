using LineCableModels.DataModel: SectorShaped, Elliptic, Polygonal, ArcPolygon,
                                 PackedShape, PerforatedShape
using LineCableModels.BaseGeometry: Curve, Segment, Arc

# Sample every concrete shape type away from the origin, at rotations that are no
# multiple of π/2. The bar contains two round holes. The course has six wires tangent
# to both circles of an annulus. The shell has three wires tangent to the inner circle
# alone. The pressed wire is a half disc, with the round wire of its area at its
# centroid. Every point and center of curvature lies within 0.05 m of the origin.
function shape_gallery()
    bar = Placement(0.005, 0.03, 0.25)
    course = Placement(-0.025, -0.01, 0.35)
    shell = Placement(0.03, 0.01, 1.9)
    half = Arc(Placement(0.025, -0.03, 0.3), 3.0e-3, π)
    pressed = Arc(Placement(-0.03, 0.03, 1.1), 2.0e-3, π)
    outline = Curve{Float64}[pressed, Segment(pressed(1), pressed(0))]
    c = LineCableModels.centroid(ArcPolygon(outline))
    return [Circular(2.0e-3, Placement(0.03, -0.02, 0.4)),
        Tubular(1.5e-3, 3.0e-3, Placement(-0.02, 0.01, 1.2)),
        Rectangular(4.0e-3, 2.0e-3, Placement(0.01, 0.025, 0.6)),
        SectorShaped(0, 10.0e-3, 2π / 3, 0, 0, Placement(0.015, -0.01, 0.5)),
        SectorShaped(5.0e-3, 10.0e-3, π / 2, 0, 1.0e-3, Placement(-0.01, -0.02, 2.3)),
        Elliptic(3.0e-3, 2.0e-3, Placement(0.02, 0.02, 0.7)),
        Polygonal(
            [(0.0, 0.0), (4.0e-3, 0.0), (5.0e-3, 3.0e-3), (2.0e-3, 5.0e-3),
                (-1.0e-3, 3.0e-3)],
            Placement(-0.03, 0.005, 0.9)),
        ArcPolygon(Curve{Float64}[half, Segment(half(1), half(0))]),
        PackedShape{Float64}(outline,
            Circular(2.0e-3 / sqrt(2), Placement(real(c), imag(c)))),
        PerforatedShape(Rectangular(12.0e-3, 6.0e-3, bar),
            [Circular(1.0e-3, bar * Placement(3.0e-3, 0.5e-3, 0.8)),
                Circular(1.5e-3, bar * Placement(-2.5e-3, -0.5e-3, -0.6))]),
        PerforatedShape(Tubular(4.0e-3, 6.0e-3, course),
            [Circular(1.0e-3, course * Placement(0, 0, k * π / 3) *
                              Placement(5.0e-3, 0, 0.2))
             for k in 0:5]),
        PerforatedShape(Tubular(4.0e-3, 7.0e-3, shell),
            [Circular(1.0e-3, shell * Placement(0, 0, 2k * π / 3) *
                              Placement(5.0e-3, 0, 0.2))
             for k in 0:2])]
end
