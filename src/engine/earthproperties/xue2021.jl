"""
    Formula(Val(:xue2021))

Equivalent propagation constant of the layers of a nonmagnetic earth, by the recursion of
Xue and coauthors [Xue2021](@cite).

The recursion over the propagation constants of the layers relative to the air is applied
upward, from the deepest layer ``N``:

```math
\\begin{aligned}
\\gamma_k^2 &= s \\mu_0 \\left(\\sigma_k + s \\varepsilon_0 \\varepsilon_{r,k}\\right)
    - s^2 \\mu_0 \\varepsilon_0, \\\\
\\gamma_{\\mathrm{eq},N} &= \\gamma_N, \\\\
\\gamma_{\\mathrm{eq},k} &= \\gamma_k
    \\frac{\\gamma_k + \\gamma_{\\mathrm{eq},k+1}
        - \\left(\\gamma_k - \\gamma_{\\mathrm{eq},k+1}\\right) e^{-2 h_k \\gamma_k}}
    {\\gamma_k + \\gamma_{\\mathrm{eq},k+1}
        + \\left(\\gamma_k - \\gamma_{\\mathrm{eq},k+1}\\right) e^{-2 h_k \\gamma_k}},
    \\qquad k = N - 1, \\dots, 1, \\\\
\\gamma_\\mathrm{eq} &= \\gamma_{\\mathrm{eq},1}, \\qquad s = \\mathrm{j} \\omega,
\\qquad \\omega = 2 \\pi f,
\\end{aligned}
```

where

- ``\\gamma_k`` is the propagation constant of layer ``k`` relative to the air \\[1/m\\],
- ``\\sigma_k`` is the conductivity of layer ``k`` \\[S/m\\],
- ``\\varepsilon_{r,k}`` is its relative permittivity \\[dimensionless\\],
- ``h_k`` is its thickness \\[m\\],
- ``f`` is the frequency \\[Hz\\], and
- ``\\varepsilon_0`` and ``\\mu_0`` are [`ε₀`](@ref) and [`μ₀`](@ref).

In the returned medium, ``\\gamma_\\mathrm{eq}^2`` is represented by its resistivity
``1 / \\sigma_\\mathrm{eq}`` and its relative permittivity:

```math
\\sigma_\\mathrm{eq} = \\frac{\\Im\\left(\\gamma_\\mathrm{eq}^2\\right)}{\\omega \\mu_0}, \\qquad
\\varepsilon_{r,\\mathrm{eq}} = 1 - \\frac{\\Re\\left(\\gamma_\\mathrm{eq}^2\\right)}{\\omega^2 \\mu_0 \\varepsilon_0}.
```

This ``\\varepsilon_{r,\\mathrm{eq}}`` is negative where the layers are inductive. The
relative permeability of the medium is that of the deepest layer. A computation warns for an
earth layer whose relative permeability differs from 1. Xue and coauthors report errors
below 4 % from 1 Hz to 5 MHz on overhead conductors.

# Callables

`formula(layers, f)` returns one semi-infinite layer.

- `layers`: the layers below the air, as described by the law at `f`.
- `f`: frequency \\[Hz\\].
"""
Formula(::Val{:xue2021})

defaults(::Type{Formula{:xue2021}}) = (;)
domain(::Formula{:xue2021}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:xue2021}, ::Type{EarthModel}) = formula

function (::Formula{:xue2021})(layers::Tuple{Vararg{EarthLayer{T}}}, f::T) where {T <: Real}
    μ = convert(T, μ₀)
    ε = convert(T, ε₀)
    ω = convert(T, 2) * convert(T, π) * f
    s = complex(zero(T), ω)
    γ = map(layer -> sqrt(s * μ * admittivity(layer, s) - s * s * μ * ε), layers)
    γ_eq = last(γ)
    for k in (length(layers) - 1):-1:1
        γ_k = γ[k]
        h_k = layers[k].thickness
        decay = exp(-convert(T, 2) * h_k * γ_k)
        γ_eq = γ_k *
               (γ_k + γ_eq - (γ_k - γ_eq) * decay) /
               (γ_k + γ_eq + (γ_k - γ_eq) * decay)
    end
    σ_eq = imag(γ_eq * γ_eq) / (ω * μ)
    ε_eq = one(T) - real(γ_eq * γ_eq) / (ω * ω * μ * ε)
    return EquivalentEarthLayer{T}(inv(σ_eq), ε_eq, last(layers).mu_r)
end
