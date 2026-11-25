"""
    Formula(Val(:wedepohl1973))

Impedance of buried conductors by the low-order expansion of Wedepohl and Wilcox
[Wedepohl1973](@cite). The earth has the permeability ``\\mu_2 = \\mu_0 \\mu_{r,2}``, with
``m = \\sqrt{s \\mu_2 / \\rho_2}`` \\[1/m\\], and ``e_c`` is the exponential of Euler's constant:

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_2}{2 \\pi} \\left[-\\ln\\frac{e_c m r_i}{2} + \\frac{1}{2} - \\frac{4 m h_i}{3}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_2}{2 \\pi} \\left[-\\ln\\frac{e_c m D_{ij}}{2} + \\frac{1}{2} - \\frac{2 m H_{ij}}{3}\\right],
\\end{aligned}
```

where ``h_i`` is the depth \\[m\\]. The formula leaves out the displacement current of the earth, and it
gives the impedance alone. The source bounds the entries by ``|m r_i| < 0.25`` and
``|m D_{ij}| < 0.25``. A computation warns when the highest frequency of its scan leaves that bound, with
``m`` from the static resistivity and permeability of the deepest layer.

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target and `j` the source, and `i == j` the conductor itself.
"""
Formula(::Val{:wedepohl1973})

defaults(::Type{Formula{:wedepohl1973}}) = (;)
domain(::Formula{:wedepohl1973}) = (Γ = 0.0 .. 0.0, mD = 0.0 .. 0.25)

validate(formula::Formula{:wedepohl1973}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:wedepohl1973}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes D_ii = r_i and H_ii = 2h_i.
function (f::Formula{:wedepohl1973})(::Val{:Z}, i, j, buffers, input, media, s)
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = i == j ? input.radius[i] : hypot(y, h_i - h_j)
    μ₂ = μ₀ * media[2].mu_r
    m = sqrt(s * μ₂ / media[2].rho)
    return s * μ₂ / (2π) *
           (-log(exp(MathConstants.γ) * m * D / 2) + 1 / 2 - 2m * H / 3)
end
