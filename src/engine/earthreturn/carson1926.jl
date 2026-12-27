"""
    Formula(Val(:carson1926); options...)

Earth-return impedance of conductors in the air over a nonmagnetic earth, by the correction
integral of Carson [Carson1926](@cite).

The impedances of conductors ``i`` and ``j`` are

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{2 h_i}{r_i} + 2 J_{ii}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{D'_{ij}}{D_{ij}} + 2 J_{ij}\\right], \\\\
J_{ij} &= \\int_0^\\infty \\frac{e^{-H_{ij} \\lambda} \\cos(y_{ij} \\lambda)}
    {\\lambda + \\sqrt{\\lambda^2 + \\gamma^2}} \\, \\mathrm{d}\\lambda, \\\\
\\gamma^2 &= s \\mu_0 \\sigma_2, \\qquad \\sigma_2 = \\frac{1}{\\rho_2},
\\end{aligned}
```

where

- ``J_{ij}`` is the correction integral \\[dimensionless\\],
- ``\\gamma`` is the propagation constant of the earth \\[1/m\\],
- ``\\sigma_2`` is the conductivity of the earth \\[S/m\\], and
- the lengths are those of [`Formula(::Val{:gary1976})`](@ref) \\[m\\].

The first logarithm of each entry is ``\\Lambda_{ii}`` or ``\\Lambda_{ij}`` at
``\\kappa = 0``. In the notation of Carson,

```math
\\mathrm{j} J_{ij} = P + \\mathrm{j} Q, \\qquad
p = H_{ij} \\sqrt{\\omega \\mu_0 \\sigma_2}, \\qquad q = y_{ij} \\sqrt{\\omega \\mu_0 \\sigma_2},
```

and Carson evaluates the integral by series. The displacement currents of the air and the
earth are neglected. Only the impedance is given. A computation warns for a magnetic earth
layer.

# Evaluation

The integral ``J_{ij}`` is evaluated on the path of [`SommerfeldIntegral`](@ref), under the
options `integral` of [`integrate`](@ref). It is written as a [`SommerfeldIntegral`](@ref)
with ``\\kappa = (0, \\gamma)`` and ``y = y_{ij}``, so that ``a_1 = \\lambda``. Its term has
these coefficients:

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
Formula(::Val{:carson1926})

defaults(::Type{Formula{:carson1926}}) = (integral = integrate => :quad,)
domain(::Formula{:carson1926}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:carson1926}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:carson1926}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:carson1926}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, and D_ii = 0 gives Λ_ii.
function (f::Formula{:carson1926})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    r_i = cables[i].radius
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    γ² = s * μ₀ * inv(sample.media[2].rho)
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the height in the air, with `a₁ = λ`
    J = first(integrate(
        SommerfeldIntegral((zero(s), sqrt(γ²)), y, (d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2T(π)) * (Λ(f, zero(s), r_i, D, D′) + 2J)
end
