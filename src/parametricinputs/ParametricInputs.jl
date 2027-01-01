"""
    LineCableModels.ParametricInputs

Define the inputs of a study and the points at which it is computed. An input is a
[`Grid`](@ref), either a list of values or a nominal value with its limits, and the inputs of a
study are a [`Gridspace`](@ref). A point is a named tuple with one value per input. The points
of a study are returned by [`points`](@ref), with a method for each study. A block of code with
inputs is converted by [`parametric`](@ref) to a [`ParametricBuilder`](@ref), which contains the
function that builds an object at a point.
"""
module ParametricInputs

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using Random: AbstractRNG, default_rng

export limits, percent, Combinatorial, MonteCarlo, LinearError
public Limits, Percent, Bounded, Grid, Gridspace, AbstractStudy, ParametricBuilder
public point, points, bounded, deviation, parametric

include("grid.jl")
include("combinatorial.jl")
include("montecarlo.jl")
include("linearerror.jl")
include("builder.jl")

end
