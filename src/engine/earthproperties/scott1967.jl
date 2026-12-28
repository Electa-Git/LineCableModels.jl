"""
    Formula(Val(:scott1967))

Conductivity and relative permittivity of a layer of moist rock as functions of the
frequency, by the empirical fit of Scott, Carroll and Cunningham [Scott1967](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\log_{10} \\varepsilon_r(f) &= 5.491 + 0.946 u - 1.097 x + 0.069 u^2 - 0.114 u x + 0.067 x^2, \\\\
\\log_{10} \\sigma(f) &= 0.028 + 1.098 u - 0.068 x + 0.036 u^2 - 0.046 u x + 0.018 x^2, \\\\
\\rho(f) &= 1000 / \\sigma(f), \\qquad u = \\log_{10}(1000 / \\rho_\\mathrm{low}), \\qquad x = \\log_{10} f,
\\end{aligned}
```

where

- ``\\sigma`` is in \\[mS/m\\],
- ``\\rho_\\mathrm{low}`` is the resistivity of the layer \\[Ω·m\\], and
- ``f`` is the frequency \\[Hz\\].

A computation warns outside 100 Hz to 1 MHz.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:scott1967})

defaults(::Type{Formula{:scott1967}}) = (;)
domain(::Formula{:scott1967}) = (frequencies = 100.0 .. 1.0e6,)

function (formula::Formula{:scott1967})(electric::Electric{T}, f::T) where {T <: Real}
    u = log10(convert(T, 1000) / electric.ρ)
    x = log10(f)
    ε_r = convert(T,
        10)^(convert(T, 5.491) + convert(T, 0.946) * u -
             convert(T, 1.097) * x + convert(T, 0.069) * u^convert(T, 2) -
             convert(T, 0.114) * u * x + convert(T, 0.067) * x^convert(T, 2))
    σ = convert(T,
        10)^(convert(T, 0.028) + convert(T, 1.098) * u -
             convert(T, 0.068) * x + convert(T, 0.036) * u^convert(T, 2) -
             convert(T, 0.046) * u * x + convert(T, 0.018) * x^convert(T, 2))
    ρ = convert(T, 1000) / σ
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
