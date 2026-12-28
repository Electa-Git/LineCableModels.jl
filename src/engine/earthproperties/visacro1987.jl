"""
    Formula(Val(:visacro1987); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the empirical relations of Visacro and Portela [Visacro1987](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\varepsilon_r(f) &= 2.34 \\cdot 10^6 \\sigma_\\mathrm{low}^{0.535} f^{-0.597}, \\\\
\\sigma(f) &= \\sigma_\\mathrm{low} \\left(f / f_0\\right)^{0.072},
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\], and
- ``f_0`` is the option `normalization_frequency` \\[Hz\\].

A computation warns outside 40 Hz to 2 MHz [Visacro1987, Pascoalato2021](@cite).

# Options

- `normalization_frequency`: ``f_0`` \\[Hz\\]. Default: 100.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:visacro1987})

function defaults(::Type{Formula{:visacro1987}})
    (normalization_frequency = (
        default = 100.0, range = OpenInterval(0.0, Inf)),)
end
domain(::Formula{:visacro1987}) = (frequencies = 40.0 .. 2.0e6,)

function (formula::Formula{:visacro1987})(electric::Electric{T}, f::T) where {T <: Real}
    f_0 = convert(T, formula.options.normalization_frequency)
    σ_low = inv(electric.ρ)
    ε_r = convert(T, 2.34e6) * σ_low^convert(T, 0.535) * f^convert(T, -0.597)
    σ = σ_low * (f / f_0)^convert(T, 0.072)
    ρ = inv(σ)
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
