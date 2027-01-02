"""
    LineCableModels.Engine.Resistivity

Compute the resistivity of a conductor as a function of its temperature. The equations of
the formula `:id` and its callables are documented in the docstring of `Formula(Val(:id))`.
"""
module Resistivity

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions
using ..Engine: AbstractFormula, LineParametersProblem
import ..Engine: domain
import ...Materials: resistivity
using IntervalSets: (..)
using ...Materials: Electric, Material
using ...DataModel: regions

export Formula, FORMULAS

"Identifiers of the resistivity formulas."
const FORMULAS = (:linear,)

"""
$(TYPEDEF)

Represent a relation of the conductor resistivity to the temperature.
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

"""
$(TYPEDSIGNATURES)

Return the electrical resistivity at a temperature, by the constitutive relation of a
formulation, its formula of the slot `resistivity`.

# Arguments

- `relation`: relation of the resistivity to the temperature.
- `electric`: electrical properties of the conductor.
- `θ`: temperature of the conductor \\[°C\\].

# Returns

- Resistivity at the temperature `θ` \\[Ω·m\\].
"""
function resistivity(relation::Formula, electric::Electric, θ::Real)
    T = promote_type(eltype(electric), typeof(θ))
    return relation(convert(Electric{T}, electric), convert(T, θ))
end

include("linear.jl")

end
