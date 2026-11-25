"""
    Formula(Val(:gary1976))

Impedance of conductors in the air over a nonmagnetic earth, from an image plane at the complex
depth ``p`` \\[m\\] [Gary1976, Deri1981](@cite):

```math
\\begin{aligned}
p &= \\frac{1}{\\sqrt{s \\mu_0 \\sigma_2}}, \\\\
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{2 h_i}{r_i} + \\ln\\frac{h_i + p}{h_i}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{D'_{ij}}{D_{ij}}
    + \\ln\\frac{\\sqrt{y_{ij}^2 + (H_{ij} + 2 p)^2}}{D'_{ij}}\\right],
\\end{aligned}
```

where ``\\sigma_2 = 1 / \\rho_2`` \\[S/m\\] is the conductivity of the earth. The lengths \\[m\\] are the
height ``h_i``, the exterior radius ``r_i``, the horizontal distance ``y_{ij}`` and
``H_{ij} = h_i + h_j``. The first logarithm of each entry is ``\\Lambda_{ii}`` or ``\\Lambda_{ij}`` at ``\\kappa = 0``. The formula
leaves out the displacement current of the earth, and it gives the impedance alone. A computation warns for a
magnetic earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target and `j` the source, and `i == j` the conductor itself.
"""
Formula(::Val{:gary1976})

defaults(::Type{Formula{:gary1976}}) = (;)
domain(::Formula{:gary1976}) = (mu_r_earth = 1.0 .. 1.0, Γ = 0.0 .. 0.0)

validate(formula::Formula{:gary1976}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:gary1976}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, so that D_ii = 0 gives Λ_ii. Its correction
# is ln((h_i + p) / h_i).
function (f::Formula{:gary1976})(::Val{:Z}, i, j, buffers, input, media, s)
    r_i = input.radius[i]
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    σ₂ = inv(media[2].rho)
    p = inv(sqrt(s * μ₀ * σ₂))
    return s * μ₀ / (2π) *
           (Λ(f, zero(s), r_i, D, D′) +
            (i == j ? log((h_i + p) / h_i) : log(sqrt(y^2 + (H + 2p)^2) / D′)))
end
