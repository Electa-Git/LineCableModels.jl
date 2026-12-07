"""
    Formula(Val(:constant))

Properties of an earth layer independent of the frequency, the static values that the layer
declares, as described in [Earth properties](@ref).

The properties of the layer at the frequency ``f`` are

```math
\\rho(f) = \\rho, \\qquad \\varepsilon_r(f) = \\varepsilon_r, \\qquad \\mu_r(f) = \\mu_r,
```

where

- ``\\rho`` is the resistivity of the layer \\[Ω·m\\],
- ``\\varepsilon_r`` is its relative permittivity \\[dimensionless\\], and
- ``\\mu_r`` is its relative permeability \\[dimensionless\\].

# Callables

`formula(layer, f)` returns `layer`, whose properties hold at every frequency.

- `layer`: earth layer.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:constant})

defaults(::Type{Formula{:constant}}) = (;)

function (::Formula{:constant})(layer::EarthLayer{T}, f::T) where {T <: Real}
    return layer
end
