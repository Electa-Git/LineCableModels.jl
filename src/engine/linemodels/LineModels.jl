"""
    LineCableModels.Engine.LineModels

Represent a line between its two ends by a model derived from the
[`LineParameters`](@ref LineCableModels.Engine.LineParameters) of its sections, their lengths and
the connections of their conductors at the joints and at the ends. A route is a vector of
[`Section`](@ref). The π circuits [`ExactPi`](@ref) and [`NominalPi`](@ref) are the two kinds of
[`PiModel`](@ref), and [`fortescue`](@ref) transforms a model to symmetrical components.
"""
module LineModels

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using ..Engine: LineParameters
using LinearAlgebra: I, opnorm

export Section, bothends, singlepoint, crossbonded, transposed
export PiModel, ExactPi, NominalPi, fortescue
export impedance, admittance, resistance, reactance, conductance, susceptance

include("sections.jl")
include("pi.jl")
include("fortescue.jl")

end
