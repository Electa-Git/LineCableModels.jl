"""
    Formula(Val(:ametani2009))

Mutual earth-return impedance between a conductor in the air and a conductor in a
nonmagnetic earth, by equation (27) of Ametani, Yoneda, Baba and Nagaoka
[Ametani2009](@cite).

The impedance of the mixed pair is

```math
\\begin{aligned}
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} e^{-h_g / p} \\ln\\frac{S}{D}, \\\\
S &= \\sqrt{(h_a + h_g + 2 p)^2 + y_{ij}^2}, \\qquad
D = \\sqrt{(h_a + h_g)^2 + y_{ij}^2}, \\\\
p &= \\frac{1}{m}, \\qquad m = \\sqrt{s \\mu_0 / \\rho_2},
\\end{aligned}
```

where

- ``h_a``, ``h_g`` and ``y_{ij}`` are the lengths of [`Formula(::Val{:lucca1994})`](@ref)
  \\[m\\], with ``h_g`` a positive depth,
- ``m`` is the propagation constant of the earth \\[1/m\\], and
- ``p`` is the complex depth \\[m\\].

The displacement current of the earth is neglected. Only the entries of a mixed pair are
given, and those of the pairs in the air and in the earth are given by other formulas. A
computation warns for a magnetic earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, in either order of a mixed
pair.
"""
Formula(::Val{:ametani2009})

defaults(::Type{Formula{:ametani2009}}) = (;)
domain(::Formula{:ametani2009}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:ametani2009}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:ametani2009}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function (f::Formula{:ametani2009})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    h_a = max(cables[i].y, cables[j].y)
    h_g = -min(cables[i].y, cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    m = sqrt(s * μ₀ / sample.media[2].rho)
    p = inv(m)
    S = sqrt((h_a + h_g + 2p)^2 + y^2)
    D = hypot(h_a + h_g, y)
    return s * μ₀ / (2T(π)) * exp(-h_g / p) * log(S / D)
end
