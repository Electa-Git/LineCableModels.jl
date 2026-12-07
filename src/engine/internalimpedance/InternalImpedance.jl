"""
    LineCableModels.Engine.InternalImpedance

Compute the inner, outer and transfer surface impedances of a tubular conductor of inner
radius ``r_\\mathrm{in}`` and outer radius ``r_\\mathrm{ex}``, a solid conductor when
``r_\\mathrm{in} = 0``. The equations of the formula `:id` and its callables are documented
in the docstring of `Formula(Val(:id))`.
"""
module InternalImpedance

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions, nominal
using ..Engine: AbstractInternalImpedance, AbstractInsulationImpedance,
                LineParametersProblem
using ...Materials: Material
import ..Engine: domain
using IntervalSets: (..)
using SpecialFunctions: besselix, besselkx

export Formula, FORMULAS

"Identifiers of the internal-impedance formulas."
const FORMULAS = (:schelkunoff1934, :wedepohl1973)

"""
$(TYPEDEF)

Represent a formula for the surface impedances of a tubular conductor.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractInternalImpedance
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
        "unknown internal-impedance formula :$ID; the formulas are $FORMULAS"))
end

# A computation refuses a terminal whose conductor regions all have infinite resistivity. Its
# tube has no conductance, and a material admits an infinite resistivity.
function validate(problem::LineParametersProblem, formula::Formula)
    (; designs, regions, terminals) = problem.system
    for row in terminals
        materials = (region.source.material for region in regions[row.regions])
        rho = [material.rho
               for material in materials
               if material isa Material{eltype(problem.system), :conductor}]
        any(isfinite, rho) && continue
        design = designs[row.cable]
        throw(DomainError(rho,
            "the internal-impedance formula :$(nameof(formula)) computes the surfaces of a tube of finite resistivity; the terminal $(design.terminals[row.terminal].name) of the cable $(design.id) has no region of finite resistivity"))
    end
    return problem
end

# The impedances of an interior take the surfaces and the layers at one order. A formula
# without the option `order` computes at order 0 alone.
function validate(internal::Formula, insulation::AbstractInsulationImpedance)
    iszero(insulation.options.order) || throw(ArgumentError(
        "the internal-impedance formula :$(nameof(internal)) has order 0 and the insulation-impedance formula :$(nameof(insulation)) has order $(insulation.options.order); the impedances of an interior take the surfaces and the layers at one order"))
    return internal
end

include("schelkunoff1934.jl")
include("wedepohl1973.jl")

end
