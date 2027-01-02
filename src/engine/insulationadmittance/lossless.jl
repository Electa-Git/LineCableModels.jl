"""
    Formula(Val(:lossless))

Admittivity of a dielectric without conduction or polarization loss, the frequency-domain
constitutive relation of its displacement current.

As described in [Dielectrics](@ref), the admittivity of the layer at the frequency ``f`` is

```math
\\hat{y} = \\mathrm{j} 2 \\pi f \\varepsilon_0 \\varepsilon_r,
```

where

- ``\\hat{y}`` is the admittivity \\[S/m\\],
- ``f`` is the frequency \\[Hz\\],
- ``\\varepsilon_0`` is the permittivity of vacuum, [`ε₀`](@ref) \\[F/m\\], and
- ``\\varepsilon_r`` is the relative permittivity `εᵣ` of the material
  \\[dimensionless\\].

# Callables

`formula(electric, f)` returns ``\\hat{y}`` \\[S/m\\] of an insulator layer.

- `electric`: electrical properties of the layer, an [`Electric`](@ref).
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:lossless})

defaults(::Type{Formula{:lossless}}) = (;)

function (::Formula{:lossless})((; εᵣ)::Electric{T}, f::T) where {T <: Real}
    return im * 2T(π) * f * ε₀ * εᵣ
end
