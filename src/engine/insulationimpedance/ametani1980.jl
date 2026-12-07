"""
    Formula(Val(:ametani1980); options...)

Magnetic term of the series impedance across an annular dielectric layer, from the field
between its radii [Ametani1980, Ametani2015b](@cite).

The term of a layer of inner radius ``r_\\mathrm{in}`` and outer radius ``r_\\mathrm{ex}``
is

```math
z = \\frac{\\hat{z}}{2 \\pi} \\ln \\frac{r_\\mathrm{ex}}{r_\\mathrm{in}},
```

where

- ``\\hat{z}`` is the impedivity of the layer \\[Ω/m\\], and
- ``r_\\mathrm{in}`` and ``r_\\mathrm{ex}`` are the inner and outer radii of the layer
  \\[m\\].

The calculation returns zero at ``r_\\mathrm{in} = 0`` and evaluates the expression
otherwise.

# Options

- `order`: highest harmonic order of the field around each member of an interior, for the
  impedances \\[dimensionless\\]. Default: 0.

# Callables

`formula(r_in, r_ex, ẑ)` returns ``z`` \\[Ω/m\\].

- `r_in`: inner radius \\[m\\].
- `r_ex`: outer radius \\[m\\].
- `ẑ`: impedivity of the layer \\[Ω/m\\].
"""
Formula(::Val{:ametani1980})

defaults(::Type{Formula{:ametani1980}}) = (order = 0,)

# The highest order is a nonnegative integer.
function validate(options::FormulationOptions{<:Formula{:ametani1980}})
    options.order >= 0 || throw(DomainError(options.order,
        "the option order must be a nonnegative integer: the highest harmonic order of the field around a member that the recipes keep"))
    return options
end

function (::Formula{:ametani1980})(r_in::T, r_ex::T, ẑ::Complex{T}) where {T <: Real}
    factor = ẑ / 2π
    iszero(r_in) && return zero(factor)
    return factor * log(r_ex / r_in)
end
