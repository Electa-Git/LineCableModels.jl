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
- ``\\rho`` is the resistivity `rho` of the material \\[Ω·m\\],
- ``\\varepsilon_0`` is the permittivity of vacuum, [`ε₀`](@ref) \\[F/m\\],
- ``\\varepsilon_r`` is the relative permittivity `eps_r` of the material
  \\[dimensionless\\], and
- ``\\tan\\delta`` is the loss tangent `tan_delta` of the material \\[dimensionless\\].

# Callables

`formula(material, f)` returns ``\\hat{y}`` \\[S/m\\] of an insulator layer.

- `material`: material of the layer.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:lossy})

defaults(::Type{Formula{:lossy}}) = (;)

function (::Formula{:lossy})(material::Material{T}, f::T) where {T <: Real}
    return complex(
        inv(material.rho) +
        2T(π) * f * ε₀ * material.eps_r * material.tan_delta,
        2T(π) * f * ε₀ * material.eps_r)
end
