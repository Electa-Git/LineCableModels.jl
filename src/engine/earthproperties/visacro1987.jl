"""
    Formula(Val(:visacro1987); options...)

Conductivity and relative permittivity of an earth layer as functions of the frequency, by
the empirical law of Visacro and Portela [Visacro1987](@cite).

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

`formula(layer, f)` returns the layer that the law describes at `f`.

- `layer`: earth layer.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:visacro1987})

defaults(::Type{Formula{:visacro1987}}) = (normalization_frequency = 100.0,)
domain(::Formula{:visacro1987}) = (frequencies = 40.0 .. 2.0e6,)

validate(formula::Formula{:visacro1987}, ::Type{EarthLayer}) = formula

function (formula::Formula{:visacro1987})(layer::EarthLayer{T}, f::T) where {T <: Real}
    f_0 = convert(T, formula.options.normalization_frequency)
    σ_low = inv(layer.rho)
    ε_r = convert(T, 2.34e6) * σ_low^convert(T, 0.535) * f^convert(T, -0.597)
    σ = σ_low * (f / f_0)^convert(T, 0.072)
    ρ = inv(σ)
    return EarthLayer{T}(ρ, ε_r, layer.mu_r, layer.thickness)
end

"""
$(TYPEDSIGNATURES)

Check the options of the law.

# Arguments

- `options`: options of `Formula{:visacro1987}`.

# Returns

- `options`, unchanged.

# Errors

- Throws `ArgumentError` for a nonpositive `normalization_frequency`.
"""
function validate(options::FormulationOptions{Formula{:visacro1987}})
    options.normalization_frequency > 0 || throw(ArgumentError(
        "Visacro–Portela normalization_frequency must be positive [Hz]"))
    return options
end
