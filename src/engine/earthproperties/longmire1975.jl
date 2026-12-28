"""
    Formula(Val(:longmire1975); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the thirteen-term relaxation expansion of Longmire and Smith [Longmire1975](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\varepsilon_r(f) &= \\varepsilon_\\mathrm{high} + \\sum_{n = 1}^{13} \\frac{a_n}{1 + (f / f_n)^2}, \\\\
\\sigma(f) &= \\sigma_\\mathrm{low} + 2 \\pi f \\varepsilon_0
    \\sum_{n = 1}^{13} \\frac{a_n (f / f_n)}{1 + (f / f_n)^2}, \\\\
f_n &= 10^{n - 1} f_c, \\qquad f_c = (a \\sigma_\\mathrm{low})^{b},
\\end{aligned}
```

where

- ``a_n`` are the coefficients of the report,
- ``f_c`` is the corner frequency \\[Hz\\],
- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\],
- ``\\varepsilon_0`` is [`ε₀`](@ref), and
- ``\\varepsilon_\\mathrm{high}``, ``a`` and ``b`` are the options of the relation.

A computation warns outside 5 Hz to 30 GHz.

# Options

- `epsilon_high`: ``\\varepsilon_\\mathrm{high}`` \\[dimensionless\\]. Default: 5.
- `corner_scale`: ``a``. Default: 125.
- `corner_exponent`: ``b``. Default: 0.8312.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:longmire1975})

function defaults(::Type{Formula{:longmire1975}})
    (epsilon_high = 5.0,
        corner_scale = (default = 125.0, range = OpenInterval(0.0, Inf)),
        corner_exponent = 0.8312)
end
domain(::Formula{:longmire1975}) = (frequencies = 5.0 .. 3.0e10,)

function (formula::Formula{:longmire1975})(electric::Electric{T}, f::T) where {T <: Real}
    ε_high = convert(T, formula.options.epsilon_high)
    a = convert(T, formula.options.corner_scale)
    b = convert(T, formula.options.corner_exponent)
    σ_low = inv(electric.ρ)
    f_c = (a * σ_low)^b
    Σε = zero(T)
    Σσ = zero(T)
    decade = one(T)
    for a_n in (convert(T, 3.4e6), convert(T, 2.74e5), convert(T, 2.58e4),
        convert(T, 3.38e3), convert(T, 5.26e2), convert(T, 1.33e2),
        convert(T, 2.72e1), convert(T, 1.25e1), convert(T, 4.8),
        convert(T, 2.17), convert(T, 0.98), convert(T, 0.392), convert(T, 0.173))
        f_n = f_c * decade
        Σε += a_n / (one(T) + (f / f_n)^convert(T, 2))
        Σσ += a_n * (f / f_n) / (one(T) + (f / f_n)^convert(T, 2))
        decade *= convert(T, 10)
    end
    ε_r = ε_high + Σε
    σ = σ_low + convert(T, 2) * convert(T, π) * f * convert(T, ε₀) * Σσ
    ρ = inv(σ)
    return Electric{T}(ρ, ε_r, electric.μᵣ, electric.T₀, electric.α, electric.tanδ)
end
