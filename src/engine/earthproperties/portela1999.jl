"""
    Formula(Val(:portela1999); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the power-law dispersion of Portela [Portela1999](@cite).

The conductivity and the relative permittivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\sigma(f) &= \\sigma_\\mathrm{low} + 10^{-6} \\beta \\omega^\\alpha, \\\\
\\varepsilon_r(f) &= 10^{-6} \\beta \\tan\\left(\\frac{\\pi \\alpha}{2}\\right)
    \\frac{\\omega^{\\alpha - 1}}{\\varepsilon_0}, \\\\
\\omega &= 2 \\pi f,
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\],
- ``\\varepsilon_0`` is [`ε₀`](@ref), and
- ``\\beta`` and ``\\alpha`` are the options of the relation.

A computation warns outside 100 Hz to 2 MHz [Portela1999, Pascoalato2022](@cite).

# Options

- `beta`: ``\\beta``. Default: 0.1.
- `exponent`: ``\\alpha``. Default: 0.72.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:portela1999})

function defaults(::Type{Formula{:portela1999}})
    (beta = 0.1, exponent = (default = 0.72, range = Interval{:closed, :open}(0.0, 1.0)))
end
domain(::Formula{:portela1999}) = (frequencies = 100.0 .. 2.0e6,)

function (formula::Formula{:portela1999})(electric::Electric{T}, f::T) where {T <: Real}
    β = convert(T, formula.options.beta)
    α = convert(T, formula.options.exponent)
    σ_low = inv(electric.ρ)
    ω = convert(T, 2) * convert(T, π) * f
    σ = σ_low + β * convert(T, 1e-6) * ω^α
    ε_r = β * convert(T, 1e-6) * tan(convert(T, π) * α / convert(T, 2)) *
          ω^(α - one(T)) / convert(T, ε₀)
    ρ = inv(σ)
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
