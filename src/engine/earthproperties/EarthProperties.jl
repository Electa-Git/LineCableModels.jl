"""
    LineCableModels.Engine.EarthProperties

Compute the resistivity, relative permittivity and relative permeability of the earth
layers, and their equivalent earth.

A soil law, in the slot `earth_properties`, is the expression of the resistivity
``\\rho(f)`` \\[Ω·m\\] and the relative permittivity ``\\varepsilon_r(f)``
\\[dimensionless\\] of one earth layer at the frequency ``f`` \\[Hz\\]. They depend on the
resistivity ``\\rho_\\mathrm{low}`` \\[Ω·m\\] of the layer and its conductivity
``\\sigma_\\mathrm{low} = 1 / \\rho_\\mathrm{low}`` \\[S/m\\], and
``\\rho(f) = 1 / \\sigma(f)`` unless the law defines it otherwise. The described layer has
the relative permeability and the thickness of `layer`. The constant ``\\varepsilon_0`` is
[`ε₀`](@ref).

By a model of the equivalent earth, in the slot `equivalent_earth`, the layers below the air
are reduced to one medium. The layers are those described by the law at the frequency. A
model applied to an earth model, a law and a frequency, `model(earth, law, f)`, returns the
two media of the line at that frequency, the air and the equivalent earth, each a
[`Medium`](@ref).

The equations of the formula `:id` and its callables are documented in the docstring of
`Formula(Val(:id))`.
"""
module EarthProperties

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions, nominal
using ..Engine: AbstractEarthProperties, Medium, admittivity, ε₀, μ₀
import ..Engine: domain
using ...Earth: EarthLayer, EarthModel
using IntervalSets: (..)

export Formula, FORMULAS

"Identifiers of the earth-properties formulas."
const FORMULAS = (
    :constant, :bottommost, :alipio2014, :cigre2019, :datsios2019, :longmire1975,
    :messier1985, :portela1999, :scott1967, :visacro1987, :visacro2012, :martins2020, :xue2021)

"""
$(TYPEDEF)

Represent a law of the properties of an earth layer, or a model of the equivalent earth.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractEarthProperties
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
        "unknown earth-properties formula :$ID; the formulas are $FORMULAS"))
end

include("constant.jl")
include("bottommost.jl")
include("alipio2014.jl")
include("cigre2019.jl")
include("datsios2019.jl")
include("longmire1975.jl")
include("messier1985.jl")
include("portela1999.jl")
include("scott1967.jl")
include("visacro1987.jl")
include("visacro2012.jl")
include("martins2020.jl")
include("xue2021.jl")

# The media of the line at the frequency: the air as declared, and the layers below it as the
# law describes them, reduced by the model.
function (model::Formula)(earth::EarthModel{T}, law::Formula, f::T) where {T <: Real}
    air, layers... = earth.layers
    return (Medium{T}(air.rho, air.eps_r, air.mu_r, f),
        model(map(layer -> law(layer, f), layers), f))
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
    negative = findall(((_, earth),) -> nominal(earth.rho) <= 0, media)
    isempty(negative) ||
        @warn "the equivalent earth of :$ID has a resistivity that is not " *
              "positive at $(length(negative)) of $(length(media)) frequencies, " *
              "from $(nominal(frequencies[first(negative)])) Hz to " *
              "$(nominal(frequencies[last(negative)])) Hz; the models of the " *
              "equivalent earth hold for overhead conductors, and the results " *
              "may be nonphysical"
    return media
end

# A law describes a layer, and a model reduces the described layers of an earth model to one.
validate(formula::Formula{:constant}, ::Type{EarthLayer}) = formula
validate(formula::Formula{:bottommost}, ::Type{EarthModel}) = formula
function validate(formula::Formula{ID}, ::Type{EarthLayer}) where {ID}
    throw(DomainError(formula,
        "the earth-properties formula :$ID describes no layer; a model of the equivalent earth belongs in the slot equivalent_earth"))
end
function validate(formula::Formula{ID}, ::Type{EarthModel}) where {ID}
    throw(DomainError(formula,
        "the earth-properties formula :$ID reduces no earth model; a law belongs in the slot earth_properties"))
end

end
