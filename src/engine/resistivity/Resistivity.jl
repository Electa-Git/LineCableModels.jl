"""
    LineCableModels.Engine.Resistivity

Compute the resistivity of a conductor as a function of its temperature. The equations of
the formula `:id` and its callables are documented in the docstring of `Formula(Val(:id))`.
"""
module Resistivity

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions
using ..Engine: AbstractResistivity, LineParametersProblem
import ..Engine: domain
using IntervalSets: (..)
using ...Materials: Material

export Formula, FORMULAS

"Identifiers of the resistivity formulas."
const FORMULAS = (:linear,)

"""
$(TYPEDEF)

Represent a temperature law for conductor resistivity.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractResistivity
    "Options of the formula."
    options::O
    function Formula{ID}(options::O) where {ID, O <: FormulationOptions{Formula{ID}}}
        return new{ID, O}(options)
    end
end

"""
$(TYPEDSIGNATURES)

Build the formula named by `ID` with its declared defaults and supplied options.

# Arguments

- `Val{ID}`: formula identifier from [`FORMULAS`](@ref).

# Keywords

- `kw...`: options declared by [`defaults`](@ref) for `Formula{ID}`.

# Returns

- A [`Formula`](@ref) with a typed option record.

# Errors

- Throws `ArgumentError` for an unknown identifier or option.
"""
Formula(::Val{ID}; kw...) where {ID} = Formula{ID}(FormulationOptions(Formula{ID}; kw...))

# An identifier without a formula has no defaults.
function defaults(::Type{Formula{ID}}) where {ID}
    throw(ArgumentError(
        "unknown resistivity formula :$ID; the formulas are $FORMULAS"))
end

include("linear.jl")

end
