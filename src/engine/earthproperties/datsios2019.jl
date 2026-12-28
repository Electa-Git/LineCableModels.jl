"""
    Formula(Val(:datsios2019); options...)

Conductivity and relative permittivity of a layer of sandy soil as functions of the
frequency, by the two-limit fit of Datsios and Mikropoulos [Datsios2019](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
p &= 0.537 \\sigma_\\mathrm{low}^{0.16}, \\\\
\\varepsilon_\\mathrm{high} &= 1.24 \\sigma_\\mathrm{low}^{0.415} \\varepsilon_\\mathrm{dry}, \\\\
\\varepsilon_{3k} &= 4 \\sigma_\\mathrm{low}^{0.463} (2.9 \\varepsilon_\\mathrm{dry} - 3.8), \\\\
\\varepsilon_r(f) &= \\varepsilon_\\mathrm{high}
    + \\left(\\frac{3000}{\\max(f, 3000)}\\right)^p (\\varepsilon_{3k} - \\varepsilon_\\mathrm{high}), \\\\
\\sigma_\\mathrm{high} &= \\sigma_\\mathrm{low} (1 + 0.65 \\sigma_\\mathrm{low}^{-0.57}), \\\\
\\sigma(f) &= 10^{-6} \\sigma_\\mathrm{high} f + 42 \\left[1 - 10^{-6} (f - 42)\\right]
    \\left(\\frac{\\sigma_\\mathrm{low}}{42} - 10^{-6} \\sigma_\\mathrm{high}\\right), \\\\
\\rho(f) &= 10^4 / \\sigma(f), \\qquad \\sigma_\\mathrm{low} = 10^4 / \\rho_\\mathrm{low},
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer at 42 Hz \\[μS/cm\\],
- ``\\sigma`` is in \\[μS/cm\\],
- ``\\rho_\\mathrm{low}`` is the resistivity of the layer \\[Ω·m\\],
- ``f`` is the frequency \\[Hz\\], and
- ``\\varepsilon_\\mathrm{dry}`` is the option `epsilon_dry`.

A computation warns outside 42 Hz to 1 MHz.

# Options

- `epsilon_dry`: ``\\varepsilon_\\mathrm{dry}`` \\[dimensionless\\]. Default: 3.5.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:datsios2019})

defaults(::Type{Formula{:datsios2019}}) = (epsilon_dry = 3.5,)
domain(::Formula{:datsios2019}) = (frequencies = 42.0 .. 1.0e6,)

function (formula::Formula{:datsios2019})(electric::Electric{T}, f::T) where {T <: Real}
    ε_dry = convert(T, formula.options.epsilon_dry)
    σ_low = convert(T, 1e4) / electric.ρ
    p = convert(T, 0.537) * σ_low^convert(T, 0.16)
    ε_high = convert(T, 1.24) * σ_low^convert(T, 0.415) * ε_dry
    ε_3k = convert(T, 4) * σ_low^convert(T, 0.463) *
           (convert(T, 2.9) * ε_dry - convert(T, 3.8))
    ε_r = ε_high + (convert(T, 3000) / max(f, convert(T, 3000)))^p * (ε_3k - ε_high)
    σ_high = σ_low * (one(T) + convert(T, 0.65) / σ_low^convert(T, 0.57))
    σ = σ_high * f * convert(T, 1e-6) +
        (convert(T, 42) - convert(T, 42) * (f - convert(T, 42)) * convert(T, 1e-6)) *
        (σ_low / convert(T, 42) - σ_high * convert(T, 1e-6))
    ρ = convert(T, 1e4) / σ
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
