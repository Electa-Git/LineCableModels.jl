"""
    Formula(Val(:wise1934); options...)

Earth-return impedance of conductors in the air over a nonmagnetic earth, by the correction
integral of Wise [Wise1934](@cite).

The impedances of conductors ``i`` and ``j`` are

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{2 h_i}{r_i} + 2 J_{ii}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{D'_{ij}}{D_{ij}} + 2 J_{ij}\\right], \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-H_{ij} \\lambda} \\cos(y_{ij} \\lambda)}
    {\\lambda + \\sqrt{\\lambda^2 + \\kappa_2^2 - \\kappa_1^2}} \\, \\mathrm{d}\\lambda, \\\\
\\kappa_t^2 &= s \\mu_0 \\hat{y}_t, \\qquad
\\hat{y}_1 = s \\varepsilon_0 \\varepsilon_{r,1}, \\qquad
\\hat{y}_2 = \\frac{1}{\\rho_2} + s \\varepsilon_0 \\varepsilon_{r,2},
\\end{aligned}
```

where

- ``t = 1`` is the air and ``t = 2`` the earth,
- ``\\kappa_t`` is in \\[1/m\\],
- ``\\hat{y}_t`` is the admittivity of medium ``t`` \\[S/m\\],
- ``J_{ij}`` is the correction integral \\[dimensionless\\], and
- the lengths are those of [`Formula(::Val{:gary1976})`](@ref) \\[m\\].

The displacement current of the earth is represented in ``\\kappa_2^2``. Wise sets the
longitudinal constant equal to that of the air, as a first approximation. Where the earth
has the permittivity of the air, ``J_{ij}`` is that of
[`Formula(::Val{:carson1926})`](@ref). Otherwise the series of Carson hold with their
argument multiplied by ``\\sqrt{(\\kappa_2^2 - \\kappa_1^2) \\rho_2 / (s \\mu_0)}``. Only
the impedance is given. A computation warns for a magnetic earth layer.

# Evaluation

The integral is evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref). The integral ``J_{ij}`` is written as a
[`SommerfeldIntegral`](@ref) with ``\\kappa = (0, \\sqrt{\\kappa_2^2 - \\kappa_1^2})`` and
``y = y_{ij}``, so that ``a_1 = \\lambda``. Its term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``J_{ij}`` | 1 | 1 | ``a_1 + a_2`` | ``(H_{ij}, 0)`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:wise1934})

defaults(::Type{Formula{:wise1934}}) = (integral = integrate => :quad,)
domain(::Formula{:wise1934}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:wise1934}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:wise1934}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:wise1934}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, and D_ii = 0 gives Λ_ii.
function (f::Formula{:wise1934})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    r_i = cables[i].radius
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    κ₁² = s^2 * μ₀ * (ε₀ * sample.media[1].eps_r)
    κ₂² = s * μ₀ * sample.media[2].ŷ
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the height in the air, with `a₁ = λ` and `a₂² = λ² + κ₂² − κ₁²`
    J = first(integrate(
        SommerfeldIntegral(
            (zero(s), sqrt(κ₂² - κ₁²)), y, (d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2T(π)) * (Λ(f, zero(s), r_i, D, D′) + 2J)
end
