"""
    LineCableModels.BaseGeometry

Describe the plane geometry of a cross-section, free of any cable part. It defines the
placement, the segments, circular arcs and elliptic arcs, and the contour of closed paths,
with their areas, supports, parallels, clearances and distance across. The function
[`draw`](@ref) traverses a contour, its paths and their curves, and the methods of a canvas
determine how each curve is drawn in its own primitives.
"""
module BaseGeometry

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: resolve, validate, defaults, integrate, initialize_buffers
using ..Commons: nominal, tolerance
using QuadGK: QuadGK, quadgk

# A path holds curves of three types, so a call on two curves is dispatched at run time.
# Julia would also compile each candidate method for a pair of unknown curves. In that
# code the closures lose the types of the curves, and the complex arithmetic calls
# `Complex`, `hypot` and `abs` on unknown reals. A package that adds a method to one of
# those functions makes the session discard that code, with the callers that the workload
# compiled. With one candidate at most, no method is compiled for unknown curves.
Base.Experimental.@max_methods 1

export Placement, area, perimeter, centroid, support, distance, far
public Segment, Arc, EllipticArc, Curve, Contour, turn, parallel, dimension,
       direction, draw, stationary, apsides, parameter, winding, moment,
       istangent, power_diagram, meets, clip

include("placement.jl")
include("contour.jl")
include("parallel.jl")
include("gmd.jl")
public gmd, LogEnergyIntegral

"""
$(TYPEDSIGNATURES)

Draw on `canvas` in the canvas's own primitives. A contour is drawn path by path, and a
path curve by curve. Coordinates are in \\[m\\] and angles in \\[rad\\].

Methods for [`Segment`](@ref) and [`Arc`](@ref) are defined for a canvas, and a method of
the canvas for any level above them overrides the default. Each method returns the result of
the canvas.

For a contour, the result is a vector of the results of its paths.
For a path, the result is a vector of the results of its curves.
"""
function draw end

draw(canvas, contour::Contour) = [draw(canvas, path) for path in contour.paths]
draw(canvas, path::AbstractVector{<:Curve}) = [draw(canvas, curve) for curve in path]

end
