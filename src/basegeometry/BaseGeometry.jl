"""
    LineCableModels.BaseGeometry

Describe the plane geometry of a cross-section, free of any cable part. It defines the
placement, the segments, circular arcs and elliptic arcs, and the contour of closed paths,
with their areas, supports, parallels, clearances and distance across. The function
[`draw`](@ref) traverses a contour, its paths and their curves, and the methods of a target
determine how each curve is drawn in its own primitives.
"""
module BaseGeometry

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: resolve, validate
using ..Commons: nominal, tolerance
using QuadGK: QuadGK, quadgk
using LinearAlgebra: dot
using IntervalSets: ClosedInterval, leftendpoint, rightendpoint

export Placement, area, perimeter, centroid, support, distance
public Segment, Arc, EllipticArc, Curve, Contour, turn, parallel, clearance, dimension,
       direction, lowest, draw, overlap, vertex, stationary, apsides, winding, moment,
       istangent, power_diagram

include("placement.jl")
include("contour.jl")
include("gmd.jl")
public gmd

"""
$(TYPEDSIGNATURES)

Draw on `target` in the target's own primitives. A contour is drawn path by path, and a
path curve by curve. Coordinates are in \\[m\\] and angles in \\[rad\\].

Methods for [`Segment`](@ref) and [`Arc`](@ref) are defined for a target, and a method of
the target for any level above them overrides the default. Each method returns the result of
the target.

For a contour, the result is a named tuple of the `outer` and `holes` results.
For a path, the result is a vector of the results of its curves.
"""
function draw end

function draw(target, contour::Contour)
    return (outer = draw(target, contour.outer),
        holes = [draw(target, hole) for hole in contour.holes])
end
draw(target, path::AbstractVector{<:Curve}) = [draw(target, curve) for curve in path]

end
