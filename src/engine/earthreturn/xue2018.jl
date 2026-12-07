"""
    Formula(Val(:xue2018); options...)

Impedance and potential coefficients of conductors in a nonmagnetic earth, by the complete field of
Xue and coauthors [XueEtAl2018](@cite). The voltage refers to infinite depth. The longitudinal
wavenumber ``\\Gamma_x``, `buffers.Γx[]`, replaces the modal constant of Xue and coauthors,
``\\Gamma_x = \\mathrm{j} k_v``. The symbols
are ``\\kappa_t^2 = \\hat{z}_t \\hat{y}_t - \\Gamma_x^2`` \\[1/m²\\] and
``a_t = \\sqrt{\\lambda^2 + \\kappa_t^2}`` \\[1/m\\], the air ``t = 1`` and the earth ``t = 2``. Their equations
(25) and (31) give:

```math
\\begin{aligned}
\\Delta &= \\hat{y}_2 a_1 + \\hat{y}_1 a_2, \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}{a_1 + a_2} \\, \\mathrm{d}\\lambda, \\\\
M_{ij} &= \\int_0^\\infty \\frac{(\\hat{y}_2 - \\hat{y}_1) e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}
    {a_2 (a_1 + a_2) \\Delta} \\, \\mathrm{d}\\lambda, \\\\
\\tilde P_{ij} &= \\int_0^\\infty \\frac{\\hat{y}_2 a_1 e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)}{a_2 \\Delta}
    \\, \\mathrm{d}\\lambda, \\\\
\\Lambda_{ij} &= K_0(\\kappa_2 D_{ij}) - K_0(\\kappa_2 D'_{ij}), \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} (\\Lambda_{ij} + 2 J_{ij} - 2 \\Gamma_x^2 M_{ij}), \\qquad
P_{g,ij} = \\frac{s}{2 \\pi \\hat{y}_2} (\\Lambda_{ij} + 2 \\tilde P_{ij}),
\\end{aligned}
```

where ``\\hat{y}_1 = s \\varepsilon_0 \\varepsilon_{r,1}`` and
``\\hat{y}_2 = 1 / \\rho_2 + s \\varepsilon_0 \\varepsilon_{r,2}`` \\[S/m\\], and
``\\hat{z}_t = s \\mu_0 \\mu_{r,t}`` \\[Ω/m\\]. ``J_{ij}`` and ``\\tilde P_{ij}`` are in
\\[dimensionless\\], and ``M_{ij}`` is in \\[m²\\]. The lengths are those of `Formula{:gary1976}`, with ``h_i``
the depth of the conductor. A diagonal entry takes ``y_{ii} = r_i``, ``D_{ii} = r_i`` and
``D'_{ii} = \\sqrt{r_i^2 + 4 h_i^2}``.

At ``\\Gamma_x = 0`` the formula is the quasi-TEM form of their equations (33) and (34), and the diagonal
entry is the prescription of that form. Xue and coauthors solve a modal equation for ``k_v``.
The formula uses ``\\Gamma_x`` instead: the value of its option `Γ`, or, without one, a root of
the modal equation of the line. The integrals are evaluated on the path of
[`SommerfeldIntegral`](@ref), under the options `integral` of [`integrate`](@ref). Each cable is
represented by a filament of its exterior radius. A computation warns for a magnetic earth
layer.

The formula states each integral as a [`SommerfeldIntegral`](@ref) with
``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = y_{ij}``. Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``J_{ij}`` | 1 | 1 | ``a_1 + a_2`` | ``(0, H_{ij})`` |
| ``M_{ij}`` | ``\\hat{y}_2 - \\hat{y}_1`` | 1 | ``a_2 (a_1 + a_2) \\Delta`` | ``(0, H_{ij})`` |
| ``\\tilde P_{ij}`` | ``\\hat{y}_2`` | ``a_1`` | ``a_2 \\Delta`` | ``(0, H_{ij})`` |

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g`` \\[Ω/m\\]
and `formula(Val(:P), i, j, buffers, input, media, s)` an entry of ``\\mathbf P_g`` \\[m/F\\],
with `i` the target and `j` the source, and `i == j` the conductor itself.
"""
Formula(::Val{:xue2018})

defaults(::Type{Formula{:xue2018}}) = (integral = integrate => :quad, Γ = ())
source_wavenumber(formula::Formula{:xue2018}) = formula.options.Γ
domain(::Formula{:xue2018}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:xue2018}, ::typeof(impedance!)) = formula
validate(formula::Formula{:xue2018}, ::typeof(potential!)) = formula
function validate(formula::Formula{:xue2018}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:xue2018}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

Λ(::Formula{:xue2018}, κ, r, D, D′) = besselk(0, κ * D) - besselk(0, κ * D′)

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(::Val{:Z}, i, j, buffers, input, media, s)
    Γ = buffers.Γx[]
    (; ŷ, κ) = buffers.earth
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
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
    return s * μ₀ / (2π) *
           (Λ(f, κ[2], input.radius[i], D, D′) + 2J - 2Γ^2 * M)
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(::Val{:P}, i, j, buffers, input, media, s)
    (; ŷ, κ) = buffers.earth
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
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
    return s / (2π * ŷ[2]) * (Λ(f, κ[2], input.radius[i], D, D′) + 2P̃)
end
