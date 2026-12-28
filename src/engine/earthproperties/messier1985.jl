"""
    Formula(Val(:messier1985); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the square-root relations of Messier [Messier1985](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\varepsilon_r(f) &= \\varepsilon_\\mathrm{high}
    + \\sqrt{\\frac{\\sigma_\\mathrm{low} \\varepsilon_\\mathrm{high}}{\\pi f \\varepsilon_0}}, \\\\
\\sigma(f) &= \\sigma_\\mathrm{low} + \\sqrt{4 \\pi f \\sigma_\\mathrm{low} \\varepsilon_0 \\varepsilon_\\mathrm{high}},
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\],
- ``\\varepsilon_0`` is [`ε₀`](@ref), and
- ``\\varepsilon_\\mathrm{high}`` is the option `epsilon_high`.

A computation warns outside 100 Hz to 1 MHz [Messier1985, Pascoalato2022](@cite).

# Options

- `epsilon_high`: ``\\varepsilon_\\mathrm{high}`` \\[dimensionless\\]. Default: 8.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:messier1985})

function defaults(::Type{Formula{:messier1985}})
    (epsilon_high = (
        default = 8.0, range = Interval{:closed, :open}(0.0, Inf)),)
end
domain(::Formula{:messier1985}) = (frequencies = 100.0 .. 1.0e6,)

function (formula::Formula{:messier1985})(electric::Electric{T}, f::T) where {T <: Real}
    ε_high = convert(T, formula.options.epsilon_high)
    σ_low = inv(electric.ρ)
    ε_r = ε_high +
          sqrt(σ_low * ε_high / (convert(T, π) * f * convert(T, ε₀)))
    σ = σ_low + sqrt(convert(T, 4) * convert(T, π) * f * σ_low *
                     convert(T, ε₀) * ε_high)
    ρ = inv(σ)
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
