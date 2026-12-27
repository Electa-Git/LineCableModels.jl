"""
    Formula(Val(:gary1976))

Earth-return impedance of conductors in the air over a nonmagnetic earth, from an image
plane at a complex depth [Gary1976, Deri1981](@cite).

The impedances of conductors ``i`` and ``j`` are

```math
\\begin{aligned}
Z_{g,ii} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{2 h_i}{r_i} + \\ln\\frac{h_i + p}{h_i}\\right], \\\\
Z_{g,ij} &= \\frac{s \\mu_0}{2 \\pi} \\left[\\ln\\frac{D'_{ij}}{D_{ij}}
    + \\ln\\frac{\\sqrt{y_{ij}^2 + (H_{ij} + 2 p)^2}}{D'_{ij}}\\right], \\\\
p &= \\frac{1}{\\sqrt{s \\mu_0 \\sigma_2}}, \\qquad \\sigma_2 = \\frac{1}{\\rho_2}, \\qquad
H_{ij} = h_i + h_j,
\\end{aligned}
```

where

- ``s`` is the complex frequency \\[1/s\\],
- ``p`` is the complex depth of the image plane \\[m\\],
- ``\\sigma_2`` is the conductivity of the earth \\[S/m\\] and ``\\rho_2`` its resistivity
  \\[Ω·m\\],
- ``h_i`` is the height of conductor ``i`` and ``r_i`` its exterior radius \\[m\\],
- ``y_{ij}`` is the horizontal distance between the conductors \\[m\\],
- ``D_{ij}`` is the distance between the conductors \\[m\\], and
- ``D'_{ij}`` is the distance from conductor ``i`` to the image of conductor ``j`` \\[m\\].

The first logarithm of each entry is ``\\Lambda_{ii}`` or ``\\Lambda_{ij}`` at
``\\kappa = 0``. The displacement current of the earth is neglected. Only the impedance is
given. A computation warns for a magnetic earth layer.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:gary1976})

defaults(::Type{Formula{:gary1976}}) = (;)
domain(::Formula{:gary1976}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:gary1976}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:gary1976}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, so that D_ii = 0 gives Λ_ii.
function (f::Formula{:gary1976})(
        ::Val{:Z}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    r_i = cables[i].radius
    h_i = abs(cables[i].y)
    h_j = abs(cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    σ₂ = inv(sample.media[2].rho)
    p = inv(sqrt(s * μ₀ * σ₂))
    return s * μ₀ / (2T(π)) * (Λ(f, zero(s), r_i, D, D′) + log(sqrt(y^2 + (H + 2p)^2) / D′))
end
