"""
    Formula(Val(:bottommost))

Equivalent earth of the layers below the air, taken as the deepest described layer, as
described in [Earth properties](@ref).

The equivalent earth at the frequency ``f`` is the deepest layer ``N`` as the law describes
it,

```math
\\rho_\\mathrm{eq} = \\rho_N(f), \\qquad \\varepsilon_{r,\\mathrm{eq}} = \\varepsilon_{r,N}(f),
\\qquad \\mu_{r,\\mathrm{eq}} = \\mu_{r,N},
```

where

- ``\\rho_N`` is the resistivity of the deepest layer \\[Ω·m\\],
- ``\\varepsilon_{r,N}`` is its relative permittivity \\[dimensionless\\], and
- ``\\mu_{r,N}`` is its relative permeability \\[dimensionless\\].

For one layer, the model is the identity.

# Callables

`formula(layers, f)` returns the last of `layers` as an [`EquivalentEarthLayer`](@ref).

- `layers`: the layers below the air, as the law describes them at `f`.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:bottommost})

defaults(::Type{Formula{:bottommost}}) = (;)

function (::Formula{:bottommost})(layers::Tuple{Vararg{EarthLayer{T}}}, f::T) where {T <:
                                                                                     Real}
    deepest = last(layers)
    return EquivalentEarthLayer{T}(deepest.rho, deepest.eps_r, deepest.mu_r)
end
