"""
    Formula(Val(:visacro2012); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the empirical relations of Visacro and Alipio [Visacro2012](@cite).

The relative permittivity and the conductivity of the layer at the frequency ``f`` are

```math
\\begin{aligned}
\\varepsilon_r(f) &= 1.3 + 7.6 \\cdot 10^3 f_e^{-0.4}, \\\\
\\sigma(f) &= \\sigma_\\mathrm{low} + 1.2 \\cdot 10^{-6} \\sigma_\\mathrm{low}^{0.27} (f_e - f_0)^{0.65}, \\\\
f_e &= \\max(f, f_0),
\\end{aligned}
```

where

- ``\\sigma_\\mathrm{low}`` is the conductivity of the layer \\[S/m\\], and
- ``f_0`` is the option `frequency_boundary` \\[Hz\\].

Below ``f_0``, the properties are those at ``f_0``. A computation warns outside 100 Hz to 4
MHz.

# Options

- `frequency_boundary`: ``f_0`` \\[Hz\\]. Default: 100.

# Callables

`formula(layer, f)` returns the layer described by the relation at `f`.

- `layer`: earth layer.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:visacro2012})

function defaults(::Type{Formula{:visacro2012}})
    (frequency_boundary = (
        default = 100.0, range = OpenInterval(0.0, Inf)),)
end
domain(::Formula{:visacro2012}) = (frequencies = 100.0 .. 4.0e6,)

function (formula::Formula{:visacro2012})(layer::EarthLayer{T}, f::T) where {T <: Real}
    f_0 = convert(T, formula.options.frequency_boundary)
    f_e = max(f, f_0)
    σ_low = inv(layer.rho)
    ε_r = convert(T, 1.3) + convert(T, 7.6e3) * f_e^convert(T, -0.4)
    σ = σ_low + convert(T, 1.2e-6) * σ_low^convert(T, 0.27) *
                (f_e - f_0)^convert(T, 0.65)
    ρ = inv(σ)
    return EarthLayer{T}(ρ, ε_r, layer.mu_r, layer.thickness)
end
