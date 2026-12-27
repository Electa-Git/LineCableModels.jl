"""
    Formula(Val(:lucca1994))

Mutual earth-return impedance between a conductor in the air and a conductor in a
nonmagnetic earth, by the approximation of Lucca [Lucca1994](@cite).

The impedance of the mixed pair is equation (28) of [Ametani2009](@cite):

```math
\\begin{aligned}
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{S}{D}
    - \\frac{2}{3} \\left(\\frac{p}{S^2}\\right)^3 H_c \\left(H_c^2 - 3 y_{ij}^2\\right)\\right], \\\\
V &= h_a + h_g, \\qquad H_c = V + 2 p, \\qquad
S = \\sqrt{H_c^2 + y_{ij}^2}, \\qquad D = \\sqrt{V^2 + y_{ij}^2}, \\\\
p &= \\frac{1}{\\sqrt{s \\mu_0 \\sigma_2}}, \\qquad \\sigma_2 = \\frac{1}{\\rho_2},
\\end{aligned}
```

where

- ``h_a`` is the height of the conductor in the air \\[m\\],
- ``h_g`` is the depth of the conductor in the earth \\[m\\],
- ``y_{ij}`` is the horizontal distance between the conductors \\[m\\],
- ``p`` is the complex depth \\[m\\], and
- ``\\sigma_2`` is the conductivity of the earth \\[S/m\\].

The displacement current of the earth is neglected. Only the entries of a mixed pair are
given, and those of the pairs in the air and in the earth are given by other formulas. A
computation warns for a magnetic earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, in either order of a mixed
pair.
"""
Formula(::Val{:lucca1994})

defaults(::Type{Formula{:lucca1994}}) = (;)
domain(::Formula{:lucca1994}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:lucca1994}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:lucca1994}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function (f::Formula{:lucca1994})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    h_a = max(cables[i].y, cables[j].y)
    h_g = -min(cables[i].y, cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    V = h_a + h_g
    σ₂ = inv(sample.media[2].rho)
    p = inv(sqrt(s * μ₀ * σ₂))
    Hc = V + 2p
    S² = Hc^2 + y^2
    D = hypot(V, y)
    return s * μ₀ / (2T(π)) *
           (log(sqrt(S²) / D) - (2 // 3) * (p / S²)^3 * Hc * (Hc^2 - 3y^2))
end
