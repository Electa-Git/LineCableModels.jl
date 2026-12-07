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
- ``\\beta`` and ``\\alpha`` are the options of the law.

A computation warns outside 100 Hz to 2 MHz [Portela1999, Pascoalato2022](@cite).

# Options

- `beta`: ``\\beta``. Default: 0.1.
- `exponent`: ``\\alpha``. Default: 0.72.

# Callables

`formula(layer, f)` returns the layer that the law describes at `f`.

- `layer`: earth layer.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:portela1999})

defaults(::Type{Formula{:portela1999}}) = (beta = 0.1, exponent = 0.72)
domain(::Formula{:portela1999}) = (frequencies = 100.0 .. 2.0e6,)

validate(formula::Formula{:portela1999}, ::Type{EarthLayer}) = formula

function (formula::Formula{:portela1999})(layer::EarthLayer{T}, f::T) where {T <: Real}
    β = convert(T, formula.options.beta)
    α = convert(T, formula.options.exponent)
    σ_low = inv(layer.rho)
    ω = convert(T, 2) * convert(T, π) * f
    σ = σ_low + β * convert(T, 1e-6) * ω^α
    ε_r = β * convert(T, 1e-6) * tan(convert(T, π) * α / convert(T, 2)) *
          ω^(α - one(T)) / convert(T, ε₀)
    ρ = inv(σ)
    return EarthLayer{T}(ρ, ε_r, layer.mu_r, layer.thickness)
end

"""
$(TYPEDSIGNATURES)

Check the options of the law.

# Arguments

- `options`: options of `Formula{:portela1999}`.

# Returns

- `options`, unchanged.

# Errors

- Throws `ArgumentError` for an odd integer exponent.
"""
function validate(options::FormulationOptions{Formula{:portela1999}})
    exponent = options.exponent
    isinteger(exponent) && isodd(exponent) &&
        throw(ArgumentError(
            "Portela exponent must not be an odd integer (tangent pole)"))
    return options
end
