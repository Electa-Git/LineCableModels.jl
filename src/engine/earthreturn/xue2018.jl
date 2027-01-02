"""
    Formula(Val(:xue2018); options...)

Earth-return impedance and potential coefficients of conductors in a nonmagnetic earth, by
the complete field of Xue and coauthors [XueEtAl2018](@cite).

The entries are equations (25) and (31) of [XueEtAl2018](@cite):

```math
\\begin{aligned}
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} (\\Lambda_{ij} + 2 J_{ij} - 2 \\Gamma_x^2 M_{ij}), \\qquad
P_{g,ij} = \\frac{s}{2 \\pi \\hat{y}_2} (\\Lambda_{ij} + 2 \\tilde P_{ij}), \\\\
\\Lambda_{ij} &= K_0(\\kappa_2 D_{ij}) - K_0(\\kappa_2 D'_{ij}), \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}{a_1 + a_2} \\, \\mathrm{d}\\lambda, \\\\
M_{ij} &= \\int_0^\\infty \\frac{(\\hat{y}_2 - \\hat{y}_1) e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}
    {a_2 (a_1 + a_2) \\Delta} \\, \\mathrm{d}\\lambda, \\\\
\\tilde P_{ij} &= \\int_0^\\infty \\frac{\\hat{y}_2 a_1 e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}{a_2 \\Delta}
    \\, \\mathrm{d}\\lambda, \\\\
\\Delta &= \\hat{y}_2 a_1 + \\hat{y}_1 a_2,
\\end{aligned}
```

with the media of the air, ``t = 1``, and of the earth, ``t = 2``,

```math
\\kappa_t^2 = \\hat{z}_t \\hat{y}_t - \\Gamma_x^2, \\qquad
a_t = \\sqrt{\\lambda^2 + \\kappa_t^2}, \\qquad
\\hat{y}_1 = s \\varepsilon_0 \\varepsilon_{r,1}, \\qquad
\\hat{y}_2 = \\frac{1}{\\rho_2} + s \\varepsilon_0 \\varepsilon_{r,2}, \\qquad
\\hat{z}_t = s \\mu_0 \\mu_{r,t},
```

where

- ``\\Gamma_x`` is the longitudinal wavenumber, `sample.Γ` \\[1/m\\],
- ``\\kappa_t`` and ``a_t`` are in \\[1/m\\],
- ``\\hat{y}_t`` is the admittivity of medium ``t`` \\[S/m\\],
- ``\\hat{z}_t`` is the impedivity of medium ``t`` \\[Ω/m\\],
- ``J_{ij}`` and ``\\tilde P_{ij}`` are in \\[dimensionless\\], and ``M_{ij}`` in \\[m²\\],
  and
- ``h_i`` is the depth of conductor ``i``, and the other lengths are those of
  [`Formula(::Val{:gary1976})`](@ref) \\[m\\].

A diagonal entry is evaluated at ``y_{ii} = r_i``, ``D_{ii} = r_i`` and
``D'_{ii} = \\sqrt{r_i^2 + 4 h_i^2}``. The voltage is referred to infinite depth. The
longitudinal wavenumber ``\\Gamma_x`` replaces the modal constant of Xue and coauthors,
``\\Gamma_x = \\mathrm{j} k_v``. At ``\\Gamma_x = 0`` the formula is the quasi-TEM form of
their equations (33) and (34), and the diagonal entry is the prescription of that form. Xue
and coauthors solve a modal equation for ``k_v``. Here ``\\Gamma_x`` is the value of the
option `Γ`. Without one, it is zero or, with a formula in the slot `modes`, a root of the
modal equation of the line. Each cable is represented by a filament of its exterior radius.
A computation warns for a magnetic earth layer.

# Evaluation

The integrals are evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref). Each integral is written as a
[`SommerfeldIntegral`](@ref) with ``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = y_{ij}``.
Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``J_{ij}`` | 1 | 1 | ``a_1 + a_2`` | ``(0, H_{ij})`` |
| ``M_{ij}`` | ``\\hat{y}_2 - \\hat{y}_1`` | 1 | ``a_2 (a_1 + a_2) \\Delta`` | ``(0, H_{ij})`` |
| ``\\tilde P_{ij}`` | ``\\hat{y}_2`` | ``a_1`` | ``a_2 \\Delta`` | ``(0, H_{ij})`` |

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
Formula(::Val{:xue2018})

defaults(::Type{Formula{:xue2018}}) = (integral = integrate => :quad, Γ = ())
Γx(formula::Formula{:xue2018}) = formula.options.Γ
domain(::Formula{:xue2018}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:xue2018}, ::typeof(impedance!)) = formula
validate(formula::Formula{:xue2018}, ::typeof(potential!)) = formula
function validate(formula::Formula{:xue2018}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:xue2018}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

Λ(::Formula{:xue2018}, κ, r, D, D′) = besselk(0, κ * D) - besselk(0, κ * D′)

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    Γ = sample.Γ
    ŷ = map(medium -> medium.ŷ, sample.media)
    (; κ) = sample
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = i == j ? cables[i].radius : abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    # The forms of the root of the earth and of the electric denominator in the roots.
    a₂, Δŷ = (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the depth in the earth
    J = first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y, (d = ((1, 1),), h = (0, H))),
        section.method, section, buffers))
    # `(ŷ₂ − ŷ₁) / (a₂ (a₁ + a₂) Δŷ)` over the depth in the earth
    M = iszero(Γ) ? zero(J) :
        first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (c = ŷ[2] - ŷ[1], d = (a₂, (1, 1), Δŷ), h = (0, H))),
        section.method, section, buffers))
    return s * μ₀ / (2T(π)) *
           (Λ(f, κ[2], cables[i].radius, D, D′) + 2J - 2Γ^2 * M)
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(
        ::Val{:P}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    ŷ = map(medium -> medium.ŷ, sample.media)
    (; κ) = sample
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = i == j ? cables[i].radius : abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `ŷ₂ a₁ / (a₂ Δŷ)` over the depth in the earth
    P̃ = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (c = ŷ[2], n = a₁, d = (a₂, Δŷ), h = (0, H))),
        section.method, section, buffers))
    return s / (2T(π) * ŷ[2]) * (Λ(f, κ[2], cables[i].radius, D, D′) + 2P̃)
end
