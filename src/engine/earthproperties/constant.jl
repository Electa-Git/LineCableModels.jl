"""
    Formula(Val(:constant))

Properties of an earth layer independent of the frequency, the static values declared for
the layer, as described in [Earth properties](@ref).

The properties of the layer at the frequency ``f`` are

```math
\\rho(f) = \\rho, \\qquad \\varepsilon_r(f) = \\varepsilon_r, \\qquad \\mu_r(f) = \\mu_r,
```

where

- ``\\rho`` is the resistivity of the layer \\[Ω·m\\],
- ``\\varepsilon_r`` is its relative permittivity \\[dimensionless\\], and
- ``\\mu_r`` is its relative permeability \\[dimensionless\\].

# Callables

`formula(electric, f)` returns `electric`, whose properties hold at every frequency.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:constant})

defaults(::Type{Formula{:constant}}) = (;)

function (::Formula{:constant})(electric::Electric{T}, f::T) where {T <: Real}
    return electric
end
