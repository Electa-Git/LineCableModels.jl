"""
    LineCableModels.DataModel

Describe the cross-section of a cable. A design contains the parts of a cable, and
[`build`](@ref) makes it from them. Designs placed
in one cross-section of a line, with the conductor index of each terminal, form a system.
The macros [`@design`](@ref) and [`@terminal`](@ref) and the builders declare the parts of a
cable, and [`@at`](@ref) places a part in a duct. The formations return the placements of
the cables of a system, and [`@system`](@ref) builds it.
"""
module DataModel

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: build, resolve, validate, defaults, integrate, initialize_buffers
using ..Materials: Material
using ..Commons: nominal, tolerance
import AbstractTrees: children, printnode
using AbstractTrees: PostOrderDFS, PreOrderDFS, print_tree
import ..BaseGeometry: Contour, area, perimeter, centroid, support, distance, far,
                       dimension, draw, istangent, gmd, parallel
using ..BaseGeometry: Placement, Segment, Arc, EllipticArc, Curve, direction,
                      apsides, power_diagram, clip, meets, LogEnergyIntegral

export AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular, SectorShaped,
       Elliptic, Polygonal
export AbstractLayoutPattern, CircularPattern, LinearPattern, LayRatio, Pitch, LayAngle
export boundary, r_in, r_ex, placements, overlength, pitch, offset, helical, pack
export PerforatedShape, ArcPolygon, PackedShape
export AbstractCablePart, Solid, Group, Stranded, Enclosure, Terminal, PowerDiagram
export CableDesign, CableSystem, CableData, regions, terminals
public OverlapError, gmr, CONDUCTOR, equivalent_circuit, equivalent_material,
       equivalent_tubular, segments, solenoid_correction, magnetic, hasconductor
export @design, @terminal, @at, @system, @duct, @trefoil, @flat
export solid, shell, core, filler, insulation, screen, sheath, bedding, jacket, stranded,
       rope, wires, tape, cores, duct, trefoil, flat

Base.Experimental.@max_methods 1

include("geometry.jl")
include("contour.jl")
include("placement.jl")
include("gmd.jl")
include("parts.jl")
include("design.jl")
include("system.jl")
include("equivalents.jl")
include("data.jl")
include("packing.jl")
include("compaction.jl")
include("builders.jl")
include("show.jl")

end
