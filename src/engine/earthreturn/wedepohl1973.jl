"""
    Formula(Val(:wedepohl1973))

Earth-return impedance of buried conductors, by the low-order expansion of Wedepohl and
Wilcox [Wedepohl1973](@cite).

The impedances of conductors ``i`` and ``j`` are

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_2}{2 \\pi} \\left[-\\ln\\frac{e_c m r_i}{2} + \\frac{1}{2} - \\frac{4 m h_i}{3}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_2}{2 \\pi} \\left[-\\ln\\frac{e_c m D_{ij}}{2} + \\frac{1}{2} - \\frac{2 m H_{ij}}{3}\\right], \\\\
m &= \\sqrt{s \\mu_2 / \\rho_2}, \\qquad \\mu_2 = \\mu_0 \\mu_{r,2},
\\end{aligned}
```

where

- ``m`` is the propagation constant of the earth \\[1/m\\],
- ``\\mu_2`` is the permeability of the earth \\[H/m\\],
- ``e_c`` is the exponential of Euler's constant,
- ``h_i`` is the depth of conductor ``i`` \\[m\\], and
- ``r_i``, ``D_{ij}`` and ``H_{ij}`` are the lengths of [`Formula(::Val{:gary1976})`](@ref)
  \\[m\\].

The displacement current of the earth is neglected. Only the impedance is given. Wedepohl
and Wilcox bound the expansion by ``|m r_i| < 0.25`` and ``|m D_{ij}| < 0.25``. A
computation warns when the highest frequency of its scan exceeds that bound, with ``m`` from
the static resistivity and permeability of the deepest layer.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:wedepohl1973})

defaults(::Type{Formula{:wedepohl1973}}) = (;)
domain(::Formula{:wedepohl1973}) = (mD = 0.0 .. 0.25,)

validate(formula::Formula{:wedepohl1973}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:wedepohl1973}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes D_ii = r_i and H_ii = 2h_i.
function (f::Formula{:wedepohl1973})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = i == j ? cables[i].radius : hypot(y, h_i - h_j)
    μ₂ = μ₀ * sample.media[2].mu_r
    m = sqrt(s * μ₂ / sample.media[2].rho)
    return s * μ₂ / (2T(π)) *
           (-log(exp(T(MathConstants.γ)) * m * D / 2) + 1 / 2 - 2m * H / 3)
end
