"""
    Formula(Val(:pettersson1999); options...)

Earth-return impedances and potential coefficients of thin wires in the air above a
homogeneous, nonmagnetic earth, for the wire-to-ground voltage of Pettersson
[Pettersson1999](@cite).

This voltage is defined by equation (2) of [Pettersson1999](@cite), by vertical integration
from the interface to the wire. The formula is built from the voltage pair in (4), the exact
field integrals in (1) and the identity (5). The propagation constant of the paper is the
longitudinal wavenumber ``\\Gamma_x``, `sample.Γ`. With the symbols of
[`Formula(::Val{:martins2026})`](@ref), ``t = u = 1`` and
``\\hat{z}_1 = \\hat{z}_2 = s \\mu_0``, the potential coefficient and its paired impedance
are

```math
\\begin{aligned}
P_{g,ij} &= \\frac{s}{2\\pi\\hat{y}_1}(\\Lambda_{ij}-2\\Theta_{ij}), \\qquad
Z_{g,ij} = \\frac{s\\mu_0}{2\\pi}(\\Lambda_{ij}+2J_{ij})
    -\\frac{\\Gamma_x^2}{\\pi\\hat{y}_1}(M_{ij}+\\Theta_{ij}), \\\\
\\Lambda_{ii} &= K_0(\\kappa_1 r_i)-K_0(2\\kappa_1 h_i), \\\\
\\Lambda_{ij} &= K_0(\\kappa_1 D_{ij})-K_0(\\kappa_1 D'_{ij}),\\quad i\\ne j, \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-a_1(h_i+h_j)}}{a_1+a_2}
    \\cos(\\lambda x_{ij})\\,\\mathrm{d}\\lambda, \\\\
M_{ij} &= \\int_0^\\infty \\frac{\\hat{y}_1}{\\Delta_{\\hat{y}}}
    e^{-a_1(h_i+h_j)}\\cos(\\lambda x_{ij})\\,\\mathrm{d}\\lambda, \\\\
\\Theta_{ij} &= \\int_0^\\infty \\frac{\\hat{y}_1 a_2}{a_1\\Delta_{\\hat{y}}}
    \\left[e^{-a_1h_j}-e^{-a_1(h_i+h_j)}\\right]
    \\cos(\\lambda x_{ij})\\,\\mathrm{d}\\lambda,
\\end{aligned}
```

where

- ``P_{g,ij}`` is the potential coefficient \\[m/F\\],
- ``Z_{g,ij}`` is the impedance \\[Ω/m\\], and
- ``\\Lambda_{ij}``, ``J_{ij}``, ``M_{ij}`` and ``\\Theta_{ij}`` are the filament
  expressions of the direct and image term and of the interface corrections.

The mutual entries follow by moving the observation point in the single-wire field. The
interface endpoint retains the source height ``h_j``. Equal heights give symmetric mutual
entries. At unequal heights the vertical-path coefficients generally differ under exchange
of source and target conductor. The axial-field residual
``Z_{g,ij}-(\\Gamma_x^2/s)P_{g,ij}`` is symmetric.

In the thin-wire geometry, the radius is retained in the direct self term and the center
height is used in the regular fields. With this geometry, the factors ``I_0`` and ``J_0``
and the current transformation of [`Formula(::Val{:martins2026})`](@ref) reduce to their
filamentary limits.

# Evaluation

For ``\\kappa_1=0``, the logarithmic limits of the direct and image differences are used.
The integrals are evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref), and written as the terms of a
[`SommerfeldIntegral`](@ref) with ``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = |x_{ij}|``.
The impedance is one integral of the first three terms of the table, and of the first alone
at ``\\Gamma_x = 0``. The potential coefficient is the integral of the last term. The
difference of the endpoint exponentials is stored under the key `Δh`:

| Term | ``c`` | ``N`` | ``D`` | ``h`` | ``\\Delta h`` |
| --- | --- | --- | --- | --- | --- |
| ``s \\mu_0 J_{ij}`` | ``s \\mu_0`` | 1 | ``a_1 + a_2`` | ``(h_i + h_j, 0)`` |  |
| ``-\\Gamma_x^2 M_{ij} / \\hat{y}_1`` | ``-\\Gamma_x^2`` | 1 | ``\\Delta_{\\hat{y}}`` | ``(h_i + h_j, 0)`` |  |
| ``-\\Gamma_x^2 \\Theta_{ij} / \\hat{y}_1`` | ``-\\Gamma_x^2`` | ``a_2`` | ``a_1 \\Delta_{\\hat{y}}`` | ``(h_j, 0)`` | ``(h_i, 0)`` |
| ``\\Theta_{ij}`` | ``\\hat{y}_1`` | ``a_2`` | ``a_1 \\Delta_{\\hat{y}}`` | ``(h_j, 0)`` | ``(h_i, 0)`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.
- `Γ`: the prescribed longitudinal wavenumber, one value \\[1/m\\] or an
  [`EarthLayer`](@ref LineCableModels.Earth.EarthLayer) whose propagation constant at each
  frequency is the wavenumber. Default: none, `()`.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\] and `formula(Val(:P), i, j, buffers, cables, sample, s)` an entry of
``\\mathbf P_g`` \\[m/F\\], with `i` the target conductor and `j` the source, and `i == j`
the conductor itself.
"""
Formula(::Val{:pettersson1999})

defaults(::Type{Formula{:pettersson1999}}) = (integral = integrate => :quad, Γ = ())
Γx(formula::Formula{:pettersson1999}) = formula.options.Γ
domain(::Formula{:pettersson1999}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:pettersson1999}, ::typeof(impedance!)) = formula
validate(formula::Formula{:pettersson1999}, ::typeof(potential!)) = formula
function validate(formula::Formula{:pettersson1999}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:pettersson1999},
        cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

function Λ(::Formula{:pettersson1999}, κ, r, D, D′)
    iszero(κ) && return complex(log(D′ / D))
    return besselk(0, κ * D) - besselk(0, κ * D′)
end

# The diagonal takes D_ii = r_i and D′_ii = 2h_i.
function (f::Formula{:pettersson1999})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    Γ = sample.Γ
    ŷ = map(medium -> medium.ŷ, sample.media)
    (; κ) = sample
    h_i, h_j = cables[i].y, cables[j].y
    H = h_i + h_j
    y = abs(cables[i].x - cables[j].x)
    D = i == j ? cables[i].radius : hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    Λij = Λ(f, κ[1], cables[i].radius, D, D′)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `s μ₀ / (a₁ + a₂)` and `−Γ² / Δŷ` over the two heights. Then `−Γ² a₂ / (a₁ Δŷ)` at the
    # height of the source, over the vertical from the interface to the target conductor. At
    # Γ = 0 the first term is the integral.
    Z = iszero(Γ) ?
        first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y, (c = s * μ₀, d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers)) :
        first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y,
            (c = s * μ₀, d = ((1, 1),), h = (H, 0)),
            (c = -Γ^2, d = (Δŷ,), h = (H, 0)),
            (c = -Γ^2, n = a₂, d = (a₁, Δŷ), h = (h_j, 0), Δh = (h_i, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2T(π)) * Λij + Z / π
end

# The diagonal takes D_ii = r_i and D′_ii = 2h_i.
function (f::Formula{:pettersson1999})(
        ::Val{:P}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    ŷ = map(medium -> medium.ŷ, sample.media)
    (; κ) = sample
    h_i, h_j = cables[i].y, cables[j].y
    H = h_i + h_j
    y = abs(cables[i].x - cables[j].x)
    D = i == j ? cables[i].radius : hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    Λij = Λ(f, κ[1], cables[i].radius, D, D′)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `ŷ₁ a₂ / (a₁ Δŷ)` at the height of the source, over the vertical from the interface to
    # the target conductor
    Θ = first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y,
            (c = ŷ[1], n = a₂, d = (a₁, Δŷ), h = (h_j, 0), Δh = (h_i, 0))),
        section.method, section, buffers))
    return s / (2T(π) * ŷ[1]) * (Λij - 2Θ)
end
