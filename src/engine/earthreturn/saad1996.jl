"""
    Formula(Val(:saad1996))

Earth-return impedance of buried conductors in a nonmagnetic earth, by the closed form of
Saad, Gaba and Giroux [Saad1996](@cite).

The impedances of conductors ``i`` and ``j`` are

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[K_0(m r_i) + \\frac{2 e^{-2 m h_i}}{4 + m^2 r_i^2}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[K_0(m D_{ij}) + \\frac{2 e^{-m H_{ij}}}{4 + m^2 y_{ij}^2}\\right], \\\\
m &= \\sqrt{s \\mu_0 / \\rho_2},
\\end{aligned}
```

where

- ``K_0`` is the modified Bessel function of the second kind and order zero,
- ``m`` is the propagation constant of the earth \\[1/m\\],
- ``h_i`` is the depth of conductor ``i`` \\[m\\], and
- ``r_i``, ``y_{ij}``, ``D_{ij}`` and ``H_{ij}`` are the lengths of
  [`Formula(::Val{:gary1976})`](@ref) \\[m\\].

Saad, Gaba and Giroux prove the form for ``y_{ij} / H_{ij} < 1``. The displacement current
of the earth is neglected. Only the impedance is given. A computation warns for a magnetic
earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:saad1996})

defaults(::Type{Formula{:saad1996}}) = (;)
domain(::Formula{:saad1996}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:saad1996}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:saad1996}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and H_ii = 2h_i.
function (f::Formula{:saad1996})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = i == j ? cables[i].radius : abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    m = sqrt(s * μ₀ / sample.media[2].rho)
    return s * μ₀ / (2T(π)) *
           (besselk(0, m * D) + 2exp(-m * H) / (4 + m^2 * y^2))
end
