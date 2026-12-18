"""
    LineCableModels.DataModel

Describe the cross-section of a cable. A design contains the resolved parts of a cable, its
placed regions and the tables of its terminals and repeats, and [`build`](@ref) makes it
from the declared parts. Designs placed in one cross-section of a line, with the conductor
index of each terminal, form a system. The macros [`@design`](@ref) and [`@terminal`](@ref)
and the builders declare the parts of a cable, and [`@at`](@ref) places a part in an
enclosure. The formations return the placements of the cables of a system, and
[`@system`](@ref) builds it.
"""
module DataModel

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: build, resolve, validate, defaults, integrate, initialize_buffers
using ..Materials: Material
using ..Commons: nominal, tolerance
using SpecialFunctions: ellipe
import AbstractTrees: children, printnode
using AbstractTrees: PostOrderDFS, print_tree
import ..BaseGeometry: Contour, area, perimeter, centroid, support, distance, dimension,
                       draw, istangent, gmd
using ..BaseGeometry: Placement, Segment, Arc, EllipticArc, Curve, parallel, direction,
                      apsides, power_diagram, clip, meets, LogEnergyIntegral

export AbstractShape, AbstractPrimitive, Circular, Tubular, Rectangular, SectorShaped,
       Elliptic, Polygonal, Offset
export AbstractLayoutPattern, CircularPattern, LinearPattern, Helix, LayRatio, Pitch,
       LayAngle
export boundary, r_in, r_ex, placements,
       overlength,
       pitch
export PerforatedShape, ArcPolygon
export AbstractCablePart, Region, Stack, Terminal, Repeat, Lay, Group, Enclosure, Assembly
export Packing, PowerDiagram
export CablePart, CableDesign, CableSystem, CableData
public gmr, CONDUCTOR, equivalent_circuit, equivalent_material, equivalent_tubular,
       solenoid_correction
export @design, @terminal, @at, @system, @duct, @trefoil, @flat, core, solid, filler,
       insulation, screen,
       sheath, bedding, jacket, stranded, rope, wires, tape, cores, duct, trefoil, flat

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
