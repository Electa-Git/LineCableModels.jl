"""
    LineCableModels.Engine.Shunt

Compute the potential coefficients inside a cable from the admittivities of its layers.
Above order 0, each layer is represented at each order ``n`` by a loaded line, the method
defined for `Formula` and common to the formulas of the family. The equations of the
formula `:id` and its callables are documented in the docstring of `Formula(Val(:id))`.
"""
module Shunt

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults
using ...Commons: FormulationOptions
using ...DataModel: Circular, Tubular
using ..Engine: AbstractFormula

export Formula, FORMULAS

"Identifiers of the shunt formulas."
const FORMULAS = (:series,)

"""
$(TYPEDEF)

Represent a formula for the potential coefficients inside a cable.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractFormula{ID}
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

include("series.jl")

end
