"""
    Formula(Val(:alipio2014); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the causal relations of Alipio and Visacro [Alipio2014](@cite).

The conductivity and the relative permittivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\sigma(f) &= \\sigma_\\mathrm{low} \\left[1 + D \\left(f / 10^6\\right)^\\gamma\\right], \\\\
\\varepsilon_r(f) &= \\varepsilon_\\mathrm{high} + \\tan\\left(\\frac{\\pi \\gamma}{2}\\right)
    \\frac{10^{-3} \\sigma_\\mathrm{low} D f^{\\gamma - 1}}{2 \\pi \\varepsilon_0 10^{6 \\gamma}}, \\\\
\\rho(f) &= 1000 / \\sigma(f), \\qquad \\sigma_\\mathrm{low} = 1000 / \\rho_\\mathrm{low},
\\qquad D = a \\sigma_\\mathrm{low}^{b},
\\end{aligned}
```

where

- ``\\sigma`` and ``\\sigma_\\mathrm{low}`` are in \\[mS/m\\],
- ``\\rho_\\mathrm{low}`` is the resistivity of the layer \\[Ω·m\\],
- ``f`` is the frequency \\[Hz\\],
- ``\\varepsilon_0`` is [`ε₀`](@ref), and
- ``\\gamma``, ``\\varepsilon_\\mathrm{high}``, ``a`` and ``b`` are the options of the
  relation.

A computation warns outside 100 Hz to 4 MHz.

# Options

- `exponent`: ``\\gamma``. Default: 0.54.
- `epsilon_high`: ``\\varepsilon_\\mathrm{high}`` \\[dimensionless\\]. Default: 12.
- `scale`: ``a``. Default: 1.26.
- `sigma_exponent`: ``b``. Default: -0.73.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:alipio2014})

function defaults(::Type{Formula{:alipio2014}})
    (exponent = (default = 0.54, range = Interval{:closed, :open}(0.0, 1.0)),
        epsilon_high = 12.0, scale = 1.26, sigma_exponent = -0.73)
end
domain(::Formula{:alipio2014}) = (frequencies = 100.0 .. 4.0e6,)

function (formula::Formula{:alipio2014})(electric::Electric{T}, f::T) where {T <: Real}
    γ = convert(T, formula.options.exponent)
    ε_high = convert(T, formula.options.epsilon_high)
    a = convert(T, formula.options.scale)
    b = convert(T, formula.options.sigma_exponent)
    σ_low = convert(T, 1000) / electric.ρ
    D = a * σ_low^b
    ε_r = ε_high +
          tan(convert(T, π) * γ / convert(T, 2)) *
          convert(T, 1e-3) * σ_low * D * f^(γ - one(T)) /
          (convert(T, 2) * convert(T, π) * convert(T, ε₀) *
           convert(T, 10)^(convert(T, 6) * γ))
    σ = σ_low * (one(T) + D * (f / convert(T, 1e6))^γ)
    ρ = convert(T, 1000) / σ
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
