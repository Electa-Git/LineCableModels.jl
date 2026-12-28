"""
    Formula(Val(:cigre2019); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the relations of CIGRE Technical Brochure 781 [CIGRE2019](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\varepsilon_r(f) &= \\varepsilon_\\mathrm{high} + a \\sigma_\\mathrm{low}^{b} f^{c}, \\\\
\\sigma(f) &= \\sigma_\\mathrm{low} + d \\sigma_\\mathrm{low}^{b} f^{e},
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\],
- ``f`` is the frequency \\[Hz\\], and
- ``\\varepsilon_\\mathrm{high}``, ``a``, ``b``, ``c``, ``d`` and ``e`` are the options of
  the relations.

A computation warns outside 100 Hz to 4 MHz.

# Options

- `epsilon_high`: ``\\varepsilon_\\mathrm{high}`` \\[dimensionless\\]. Default: 12.
- `epsilon_scale`: ``a``. Default: 9.5e4.
- `epsilon_sigma_exponent`: ``b``. Default: 0.27.
- `epsilon_frequency_exponent`: ``c``. Default: -0.46.
- `sigma_scale`: ``d``. Default: 4.7e-6.
- `sigma_frequency_exponent`: ``e``. Default: 0.54.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:cigre2019})

function defaults(::Type{Formula{:cigre2019}})
    (epsilon_high = 12.0, epsilon_scale = 9.5e4,
        epsilon_sigma_exponent = 0.27, epsilon_frequency_exponent = -0.46,
        sigma_scale = 4.7e-6, sigma_frequency_exponent = 0.54)
end
domain(::Formula{:cigre2019}) = (frequencies = 100.0 .. 4.0e6,)

function (formula::Formula{:cigre2019})(electric::Electric{T}, f::T) where {T <: Real}
    ε_high = convert(T, formula.options.epsilon_high)
    a = convert(T, formula.options.epsilon_scale)
    b = convert(T, formula.options.epsilon_sigma_exponent)
    c = convert(T, formula.options.epsilon_frequency_exponent)
    d = convert(T, formula.options.sigma_scale)
    e = convert(T, formula.options.sigma_frequency_exponent)
    σ_low = inv(electric.ρ)
    ε_r = ε_high + a * σ_low^b * f^c
    σ = σ_low + d * σ_low^b * f^e
    ρ = inv(σ)
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
