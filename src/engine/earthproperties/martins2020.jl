"""
    Formula(Val(:martins2020))

Equivalent conductivity of the layers below the air, by the recursion of Martins-Britto,
Lopes and Rondineau over pairs of layers [MartinsBritto2020](@cite).

The recursion is applied upward, from the deepest layer ``N`` to the layer below the air:

```math
\\begin{aligned}
\\sigma_{\\mathrm{eq},N} &= \\sigma_N, \\\\
\\sigma_{\\mathrm{eq},k} &= \\sigma_k \\left[
    \\frac{\\sqrt{\\sigma_k} + \\sqrt{\\sigma_{\\mathrm{eq},k+1}}
        - \\left(\\sqrt{\\sigma_k} - \\sqrt{\\sigma_{\\mathrm{eq},k+1}}\\right) e^{-2 h_k \\sqrt{\\pi f \\mu_k \\sigma_k}}}
    {\\sqrt{\\sigma_k} + \\sqrt{\\sigma_{\\mathrm{eq},k+1}}
        + \\left(\\sqrt{\\sigma_k} - \\sqrt{\\sigma_{\\mathrm{eq},k+1}}\\right) e^{-2 h_k \\sqrt{\\pi f \\mu_k \\sigma_k}}}
    \\right]^2, \\qquad k = N - 1, \\dots, 1, \\\\
\\sigma_\\mathrm{eq} &= \\sigma_{\\mathrm{eq},1}, \\qquad \\sigma_k = 1 / \\rho_k,
\\qquad \\mu_k = \\mu_0 \\mu_{r,k},
\\end{aligned}
```

where

- ``\\sigma_k`` is the conductivity of layer ``k`` \\[S/m\\],
- ``h_k`` is its thickness \\[m\\],
- ``\\mu_k`` is its permeability \\[H/m\\],
- ``f`` is the frequency \\[Hz\\], and
- ``\\mu_0`` is [`μ₀`](@ref).

The returned medium has the resistivity ``1 / \\sigma_\\mathrm{eq}``, and the relative
permittivity and the relative permeability of the deepest layer. The equivalent is validated
in [MartinsBritto2020](@cite) on overhead conductors from 1 Hz to 2 MHz.

# Callables

`formula(layers, f)` returns an [`EquivalentEarthLayer`](@ref).

- `layers`: the layers below the air, as the law describes them at `f`.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:martins2020})

defaults(::Type{Formula{:martins2020}}) = (;)

validate(formula::Formula{:martins2020}, ::Type{EarthModel}) = formula

function (::Formula{:martins2020})(layers::Tuple{Vararg{EarthLayer{T}}}, f::T) where {T <:
                                                                                      Real}
    σ_eq = inv(last(layers).rho)
    for k in (length(layers) - 1):-1:1
        σ_k = inv(layers[k].rho)
        μ_k = convert(T, μ₀) * layers[k].mu_r
        h_k = layers[k].thickness
        decay = exp(-convert(T, 2) * h_k * sqrt(convert(T, π) * f * μ_k * σ_k))
        σ_eq = σ_k *
               ((sqrt(σ_k) + sqrt(σ_eq) - (sqrt(σ_k) - sqrt(σ_eq)) * decay) /
                (sqrt(σ_k) + sqrt(σ_eq) + (sqrt(σ_k) - sqrt(σ_eq)) * decay))^convert(T, 2)
    end
    return EquivalentEarthLayer{T}(inv(σ_eq), last(layers).eps_r, last(layers).mu_r)
end
