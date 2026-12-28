"""
    Formula(Val(:lossy))

Resistivity of an earth layer with conduction and polarization loss, from the static values
declared for the layer, as described in [Earth properties](@ref).

The properties of the layer at the frequency ``f`` are

```math
\\frac{1}{\\rho(f)} = \\frac{1}{\\rho} + 2 \\pi f \\varepsilon_0 \\varepsilon_r \\tan\\delta,
\\qquad \\varepsilon_r(f) = \\varepsilon_r, \\qquad \\mu_r(f) = \\mu_r,
```

where

- ``f`` is the frequency \\[Hz\\],
- ``\\rho`` is the resistivity `ρ` of the layer \\[Ω·m\\],
- ``\\varepsilon_0`` is the permittivity of vacuum, [`ε₀`](@ref) \\[F/m\\],
- ``\\varepsilon_r`` is the relative permittivity `εᵣ` of the layer \\[dimensionless\\],
- ``\\tan\\delta`` is the loss tangent `tanδ` of the layer \\[dimensionless\\], and
- ``\\mu_r`` is its relative permeability \\[dimensionless\\].

The admittivity of the layer is then that of a dielectric under the relation `:lossy` of the
slot `insulation_admittance`.

# Callables

`formula(electric, f)` returns the electrical properties described by the relation at `f`.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:lossy})

defaults(::Type{Formula{:lossy}}) = (;)

function (::Formula{:lossy})(electric::Electric{T}, f::T) where {T <: Real}
    (; ρ, εᵣ, μᵣ, T₀, α, tanδ) = electric
    σ = inv(ρ) + 2T(π) * f * ε₀ * εᵣ * tanδ
    return Electric{T}(inv(σ), εᵣ, μᵣ, T₀, α, zero(T))
end
