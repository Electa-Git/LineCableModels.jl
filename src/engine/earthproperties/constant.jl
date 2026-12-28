"""
    Formula(Val(:constant))

Properties of an earth layer independent of the frequency, the static values declared for
the layer, as described in [Earth properties](@ref). The loss tangent of the layer is left
out. It counts under the relation `:lossy`.

The properties of the layer at the frequency ``f`` are

```math
\\rho(f) = \\rho, \\qquad \\varepsilon_r(f) = \\varepsilon_r, \\qquad \\mu_r(f) = \\mu_r,
```

where

- ``\\rho`` is the resistivity of the layer \\[Ω·m\\],
- ``\\varepsilon_r`` is its relative permittivity \\[dimensionless\\], and
- ``\\mu_r`` is its relative permeability \\[dimensionless\\].

# Callables

`formula(electric, f)` returns the electrical properties of the layer without its loss tangent,
equal at every frequency.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:constant})

defaults(::Type{Formula{:constant}}) = (;)

function (::Formula{:constant})(electric::Electric{T}, f::T) where {T <: Real}
    (; ρ, εᵣ, μᵣ, T₀, α) = electric
    return Electric{T}(ρ, εᵣ, μᵣ, T₀, α, zero(T))
end
