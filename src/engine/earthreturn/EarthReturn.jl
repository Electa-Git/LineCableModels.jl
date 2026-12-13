"""
    LineCableModels.Engine.EarthReturn

Compute the earth-return impedances and potential coefficients of cables. The impedance, the
potential coefficients, or both, are computed by the methods defined for a formula. A
formula applies to the pairs of conductors declared for it by their layers, where
`input.earth_layer` is 1 for the air and `k` for the `(k - 1)`-th earth layer.

The equations of the formula `:id` and its callables are documented in the docstring of
`Formula(Val(:id))`.
"""
module EarthReturn

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions, nominal
using ...BaseGeometry: support
using ..Engine: AbstractEarthReturn, CoaxialInput, LineParametersProblem,
                SommerfeldIntegral,
                factorize!, i0m1, integrate, ε₀, μ₀
import ..Engine: domain, impedance!, potential!, to_buffer!, from_buffer,
                 initialize_buffers, modal!, Λ, source_wavenumber
using IntervalSets: (..)
using LinearAlgebra: BlasInt, ldiv!
using SpecialFunctions: besselix, besselkx, besselk

export Formula, FORMULAS

"Identifiers of the earth-return formulas."
const FORMULAS = (
    :martins2026, :ideal, :gary1976, :wedepohl1973, :saad1996, :lucca1994, :martins2024, :ametani2009,
    :carson1926, :pollaczek1926, :papadopoulos2010, :wise1934, :wise1948, :pettersson1999, :xue2018)

"""
$(TYPEDEF)

Represent an earth-return impedance and potential-coefficient formula.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractEarthReturn
    "Options of the formula."
    options::O
    function Formula{ID}(options::O) where {ID, O <: FormulationOptions{Formula{ID}}}
        return new{ID, O}(options)
    end
end

# A formula that does not read the longitudinal wavenumber prescribes none.
source_wavenumber(::Formula) = ()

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
- Throws `ArgumentError` for invalid integration controls.
"""
Formula(::Val{ID}; kw...) where {ID} = Formula{ID}(FormulationOptions(Formula{ID}; kw...))

# An identifier without a formula has no defaults.
function defaults(::Type{Formula{ID}}) where {ID}
    throw(ArgumentError(
        "unknown earth-return formula :$ID; the formulas are $FORMULAS"))
end

# A formula gives the quantities it has a method for, and a slot refuses a formula that does
# not give its quantity.
function validate(formula::Formula{ID}, verb) where {ID}
    throw(DomainError(formula, "the earth-return formula :$ID gives no $(nameof(verb))"))
end

# A formula treats the pairs it declares, each the layer of a target conductor and of a
# source, 1 the air.
function validate(formula::Formula{ID}, t::Int, s::Int) where {ID}
    throw(DomainError(formula,
        "the earth-return formula :$ID treats no pair of a target conductor in the " *
        "$(t == 1 ? "air" : "earth") and a source in the $(s == 1 ? "air" : "earth"); " *
        "select a formula for such pairs"))
end

# Formulas of one identifier are equal when their options are equal.
Base.:(==)(a::Formula{ID}, b::Formula{ID}) where {ID} = a.options == b.options

# A formula's block in the buffers, keyed by its identifier.
from_buffer(::Formula{ID}, buffers) where {ID} = getproperty(buffers, ID)

# The direct and image mean of the family, the paper's Λ_ii and Λ_ij. A source on the axis
# of the target conductor, D = 0, is the conductor itself. The nominal value of D selects
# it, since a distance of zero has no derivative. Below a nominal |κ D′| of 0.5 it evaluates
# the two terms together, with their logarithmic limit at κ = 0. Above, it combines the
# exponents of the exponentially scaled Bessel functions.
function Λ(::Formula, κ, r, D, D′)
    if iszero(nominal(D))
        if abs(nominal(κ * D′)) < 0.5
            iszero(κ) && return complex(log(D′ / r))
            return (besselk(0, κ * r) - besselk(0, κ * D′)) -
                   i0m1(κ * r) * besselk(0, κ * D′)
        end
        ξ = κ * r
        return besselkx(0, ξ) * exp(-ξ) -
               besselix(0, ξ) * besselkx(0, κ * D′) * exp(abs(real(ξ)) - κ * D′)
    else
        if abs(nominal(κ * D′)) < 0.5
            iszero(κ) && return complex(log(D′ / D))
            return besselix(0, κ * r) * exp(abs(real(κ * r))) *
                   (besselk(0, κ * D) - besselk(0, κ * D′))
        end
        ξ = κ * r
        return besselix(0, ξ) * (besselkx(0, κ * D) * exp(abs(real(ξ)) - κ * D) -
                besselkx(0, κ * D′) * exp(abs(real(ξ)) - κ * D′))
    end
end

include("martins2026.jl")
include("ideal.jl")
include("gary1976.jl")
include("wedepohl1973.jl")
include("saad1996.jl")
include("lucca1994.jl")
include("martins2024.jl")
include("pettersson1999.jl")
include("ametani2009.jl")
include("carson1926.jl")
include("pollaczek1926.jl")
include("papadopoulos2010.jl")
include("wise1934.jl")
include("wise1948.jl")
include("xue2018.jl")

end
