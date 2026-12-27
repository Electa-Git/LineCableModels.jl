"""
    Formula(Val(:wise1948); options...)

Earth-return potential coefficients of conductors in the air over a nonmagnetic earth, by
equations (7) and (8) of Wise [Wise1948](@cite).

With the symbols of [`Formula(::Val{:wise1934})`](@ref), the potential coefficients of
conductors ``i`` and ``j`` are

```math
\\begin{aligned}
P_{g,ii} &= \\frac{1}{2 \\pi \\varepsilon_1} \\left[\\ln\\frac{2 h_i}{r_i} + 2 (M_{ii} + \\mathrm{j} N_{ii})\\right], \\\\
P_{g,ij} &= \\frac{1}{2 \\pi \\varepsilon_1} \\left[\\ln\\frac{D'_{ij}}{D_{ij}} + 2 (M_{ij} + \\mathrm{j} N_{ij})\\right], \\\\
M_{ij} + \\mathrm{j} N_{ij} &= \\int_0^\\infty \\frac{e^{-H_{ij} \\lambda} \\cos(y_{ij} \\lambda)}
    {(\\hat{y}_2 / \\hat{y}_1) \\lambda + \\sqrt{\\lambda^2 + \\kappa_2^2 - \\kappa_1^2}}
    \\, \\mathrm{d}\\lambda, \\\\
\\varepsilon_1 &= \\varepsilon_0 \\varepsilon_{r,1},
\\end{aligned}
```

where

- ``\\varepsilon_1`` is the permittivity of the air \\[F/m\\], and
- ``M_{ij}`` and ``N_{ij}`` are in \\[dimensionless\\].

Wise sets the longitudinal constant equal to that of the air, as a first approximation. The
same integral is evaluated by the charts and by the closed approximation of Wise. Only the
potential coefficients are given. A computation warns for a magnetic earth layer.

# Evaluation

The integral is evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref). It is written as a [`SommerfeldIntegral`](@ref) with
``\\kappa = (0, \\sqrt{\\kappa_2^2 - \\kappa_1^2})`` and ``y = y_{ij}``, so that
``a_1 = \\lambda``. Its term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``M_{ij} + \\mathrm{j} N_{ij}`` | ``\\hat{y}_1`` | 1 | ``\\hat{y}_2 a_1 + \\hat{y}_1 a_2`` | ``(H_{ij}, 0)`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.

# Callables

`formula(Val(:P), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf P_g``
\\[m/F\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:wise1948})

defaults(::Type{Formula{:wise1948}}) = (integral = integrate => :quad,)
domain(::Formula{:wise1948}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:wise1948}, ::typeof(potential!)) = formula
function validate(formula::Formula{:wise1948}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:wise1948}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, and D_ii = 0 gives Λ_ii.
function (f::Formula{:wise1948})(
        ::Val{:P}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    ε₁ = ε₀ * sample.media[1].eps_r
    ŷ₁ = sample.media[1].ŷ
    ŷ₂ = sample.media[2].ŷ
    κ₁² = s * μ₀ * ŷ₁
    κ₂² = s * μ₀ * ŷ₂
    r_i = cables[i].radius
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    section = f.options.integral
    # `ŷ₁ / (ŷ₂ a₁ + ŷ₁ a₂)` over the height in the air, with `a₁ = λ` and `a₂² = λ² + κ₂² − κ₁²`
    P̃ = first(integrate(
        SommerfeldIntegral(
            (zero(s), sqrt(κ₂² - κ₁²)), y, (c = ŷ₁, d = ((ŷ₂, ŷ₁),), h = (H, 0))),
        section.method, section, buffers))
    return (Λ(f, zero(s), r_i, D, D′) + 2P̃) / (2T(π) * ε₁)
end
