"""
    Formula(Val(:lossy))

Admittivity of a dielectric with conduction, polarization loss and displacement current.

As described in [Dielectrics](@ref), the admittivity of the layer at the frequency ``f`` is

```math
\\hat{y} = \\frac{1}{\\rho} + 2 \\pi f \\varepsilon_0 \\varepsilon_r \\tan\\delta
    + \\mathrm{j} 2 \\pi f \\varepsilon_0 \\varepsilon_r,
```

where

- ``\\hat{y}`` is the admittivity \\[S/m\\],
- ``f`` is the frequency \\[Hz\\],
- ``\\rho`` is the resistivity `ρ` of the material \\[Ω·m\\],
- ``\\varepsilon_0`` is the permittivity of vacuum, [`ε₀`](@ref) \\[F/m\\],
- ``\\varepsilon_r`` is the relative permittivity `εᵣ` of the material
  \\[dimensionless\\], and
- ``\\tan\\delta`` is the loss tangent `tanδ` of the material \\[dimensionless\\].

# Callables

`formula(electric, f)` returns ``\\hat{y}`` \\[S/m\\] of an insulator layer.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:lossy})

defaults(::Type{Formula{:lossy}}) = (;)

function (::Formula{:lossy})((; ρ, εᵣ, tanδ)::Electric{T}, f::T) where {T <: Real}
    return complex(inv(ρ) + 2T(π) * f * ε₀ * εᵣ * tanδ, 2T(π) * f * ε₀ * εᵣ)
end
