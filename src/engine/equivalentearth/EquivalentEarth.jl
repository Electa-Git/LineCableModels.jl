"""
    LineCableModels.Engine.EquivalentEarth

Reduce the earth layers below the air to one homogeneous medium, the equivalent earth.

By a homogeneous equivalent earth model, in the slot `equivalent_earth`, the layers below
the air are reduced to one medium. The layers are those described at the frequency by the
relation of the slot `earth_properties`, a formula of [`EarthProperties`](@ref). A model
applied to an earth model, a relation and a frequency, `model(earth, relation, f)`, returns
the two media of the line at that frequency, the air and the equivalent earth, each a
[`Medium`](@ref).

The equations of the formula `:id` and its callables are documented in the docstring of
`Formula(Val(:id))`.
"""
module EquivalentEarth

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions, nominal
using ..Engine: AbstractFormula, EarthProperties, Medium, admittivity, ε₀, μ₀
import ..Engine: domain
using ...Earth: EarthLayer, EarthModel
using IntervalSets: (..)

export Formula, FORMULAS

"Identifiers of the homogeneous equivalent earth models."
const FORMULAS = (:bottommost, :martins2020, :xue2021)

"""
$(TYPEDEF)

Represent a model of the equivalent earth of the layers below the air. Its options form a
record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula identifier. Formulas
of one identifier are equal when their options are equal.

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

include("bottommost.jl")
include("martins2020.jl")
include("xue2021.jl")

# The media of the line at the frequency: the air as declared, and the layers below it reduced by
# the model. The relation describes the electrical properties of a layer, and its thermal
# properties and its thickness stay.
function (model::Formula)(
        earth::EarthModel{T}, relation::EarthProperties.Formula, f::T) where {T <: Real}
    air, layers... = earth.layers
    described = map(layers) do (; electric, thermal, thickness)
        return EarthLayer{T}(relation(electric, f), thermal, thickness)
    end
    (; ρ, εᵣ, μᵣ) = air.electric
    return (Medium{T}(ρ, εᵣ, μᵣ, f), model(described, f))
end

"""
$(TYPEDSIGNATURES)

Warn once when the medium computed by a model of the equivalent earth has a resistivity that
is not positive at some frequency. The models hold for overhead conductors.

# Arguments

- `media`: the air and the equivalent earth at each frequency.
- `formula`: the model of the slot `equivalent_earth` that computed `media`.
- `frequencies`: the frequency of each medium \\[Hz\\].

# Returns

- `media`, unchanged.
"""
function validate(media::AbstractVector{<:NTuple{2, Medium}}, formula::Formula{ID},
        frequencies::AbstractVector{<:Real}) where {ID}
    negative = findall(((_, earth),) -> nominal(earth.ρ) <= 0, media)
    isempty(negative) ||
        @warn "the equivalent earth of :$ID has a resistivity that is not " *
              "positive at $(length(negative)) of $(length(media)) frequencies, " *
              "from $(nominal(frequencies[first(negative)])) Hz to " *
              "$(nominal(frequencies[last(negative)])) Hz; the models of the " *
              "equivalent earth hold for overhead conductors, and the results " *
              "may be nonphysical"
    return media
end

end
