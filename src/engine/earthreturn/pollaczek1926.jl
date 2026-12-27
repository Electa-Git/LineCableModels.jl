"""
    Formula(Val(:pollaczek1926); options...)

Earth-return impedance of conductors in a nonmagnetic earth and of a pair across the
interface, by the Green functions of Pollaczek [Pollaczek1926](@cite).

For conductors in the earth, the impedances are equation (20b) of [Pollaczek1926](@cite):

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[K_0(\\gamma r_i) - K_0(2 \\gamma h_i) + 2 J_{ii}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[K_0(\\gamma D_{ij}) - K_0(\\gamma D'_{ij}) + 2 J_{ij}\\right], \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-a H_{ij}} \\cos(y_{ij} \\lambda)}{\\lambda + a}
    \\, \\mathrm{d}\\lambda, \\\\
a &= \\sqrt{\\lambda^2 + \\gamma^2}, \\qquad \\gamma^2 = s \\mu_0 \\sigma_2, \\qquad
\\sigma_2 = \\frac{1}{\\rho_2}.
\\end{aligned}
```

For a pair across the interface, its equations (19a) and (20a) are one expression, since the
field is symmetric in the two points by (9):

```math
Z_{g,ij} = \\frac{s \\mu_0}{\\pi} \\int_0^\\infty
    \\frac{e^{-h_a \\lambda - h_g a} \\cos(y_{ij} \\lambda)}{\\lambda + a} \\, \\mathrm{d}\\lambda,
```

where

- ``K_0`` is the modified Bessel function of the second kind and order zero,
- ``\\gamma`` is the propagation constant of the earth \\[1/m\\],
- ``a`` is the vertical decay parameter of the earth \\[1/m\\],
- ``\\sigma_2`` is the conductivity of the earth \\[S/m\\],
- ``J_{ij}`` is the correction integral \\[dimensionless\\],
- ``h_i`` is the depth of conductor ``i``, and the other lengths of a pair in the earth are
  those of [`Formula(::Val{:gary1976})`](@ref) \\[m\\], and
- ``h_a`` and ``h_g`` are the lengths of [`Formula(::Val{:lucca1994})`](@ref) \\[m\\].

Each cable is represented by a filament of its exterior radius. The displacement currents of
the air and the earth are neglected. Only the impedance is given. A computation warns for a
magnetic earth layer.

# Evaluation

The integrals are evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref). Each integral is written as a
[`SommerfeldIntegral`](@ref) with ``\\kappa = (0, \\gamma)`` and ``y = y_{ij}``, so that
``a_1 = \\lambda`` and ``a_2 = a``. Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``J_{ij}`` of a pair in the earth | 1 | 1 | ``a_1 + a_2`` | ``(0, H_{ij})`` |
| of ``Z_{g,ij}`` across the interface | 1 | 1 | ``a_1 + a_2`` | ``(h_a, h_g)`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself. It evaluates the first integral for a pair in the earth and the second for a pair
across the interface.
"""
Formula(::Val{:pollaczek1926})

defaults(::Type{Formula{:pollaczek1926}}) = (integral = integrate => :quad,)
domain(::Formula{:pollaczek1926}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:pollaczek1926}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:pollaczek1926}, t::Int, s::Int)
    t > 1 || s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:pollaczek1926}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

Λ(::Formula{:pollaczek1926}, κ, r, D, D′) = besselk(0, κ * D) - besselk(0, κ * D′)

# A pair in the earth takes the Green function of (20b), and the diagonal takes y_ii = 0,
# H_ii = 2h_i and D_ii = r_i. A pair across the interface takes that of (19a) and (20a),
# with H = h_a + h_g.
function (f::Formula{:pollaczek1926})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    γ² = s * μ₀ * inv(sample.media[2].rho)
    section = f.options.integral
    if (cables[i].earth_layer == 1) == (cables[j].earth_layer == 1)
        D = i == j ? cables[i].radius : hypot(y, h_i - h_j)
        D′ = hypot(y, H)
        # `1 / (a₁ + a₂)` over the depth in the earth, with `a₁ = λ`
        J = first(integrate(
            SommerfeldIntegral((zero(s), sqrt(γ²)), y, (d = ((1, 1),), h = (0, H))),
            section.method, section, buffers))
        return s * μ₀ / (2T(π)) * (Λ(f, sqrt(γ²), cables[i].radius, D, D′) + 2J)
    else
        h_a = max(cables[i].y, cables[j].y)
        h_g = -min(cables[i].y, cables[j].y)
        # `1 / (a₁ + a₂)` over the height in the air and the depth in the earth, with `a₁ = λ`
        J = first(integrate(
            SommerfeldIntegral(
                (zero(s), sqrt(γ²)), y, (d = ((1, 1),), h = (h_a, h_g))),
            section.method, section, buffers))
        return s * μ₀ / (2T(π)) * 2J
    end
end
