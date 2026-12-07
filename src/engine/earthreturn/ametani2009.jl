"""
    Formula(Val(:ametani2009))

Mutual impedance between a conductor in the air and a conductor in a nonmagnetic earth, by
equation (27) of Ametani, Yoneda, Baba and Nagaoka [Ametani2009](@cite). With
``m = \\sqrt{s \\mu_0 / \\rho_2}`` \\[1/m\\] and the complex depth ``p = 1 / m`` \\[m\\]:

```math
\\begin{aligned}
S &= \\sqrt{(h_a + h_g + 2 p)^2 + y_{ij}^2}, \\qquad
D = \\sqrt{(h_a + h_g)^2 + y_{ij}^2}, \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} e^{-h_g / p} \\ln\\frac{S}{D},
\\end{aligned}
```

where ``h_a``, ``h_g`` and ``y_{ij}`` are the lengths of `Formula{:lucca1994}`. In the
exponential, ``h_g`` is a positive depth. The formula neglects the displacement current of the
earth. It gives the entries of a mixed pair alone, and other formulas give those of the pairs
in the air and in the earth. A computation
warns for a magnetic earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target and `j` the source, in either order of a mixed pair.
"""
Formula(::Val{:ametani2009})

defaults(::Type{Formula{:ametani2009}}) = (;)
domain(::Formula{:ametani2009}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:ametani2009}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:ametani2009}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function (f::Formula{:ametani2009})(::Val{:Z}, i, j, buffers, input, media, s)
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    m = sqrt(s * μ₀ / media[2].rho)
    p = inv(m)
    S = sqrt((h_a + h_g + 2p)^2 + y^2)
    D = hypot(h_a + h_g, y)
    return s * μ₀ / (2π) * exp(-h_g / p) * log(S / D)
end
