"""
    Formula(Val(:ideal))

Earth-return potential coefficients of conductors in the air over an earth of infinite
conductivity, from the images of the sources, as in the direct and image term [`Λ`](@ref).

The potential coefficients of conductors ``i`` and ``j`` in the air are

```math
P_{g,ii} = \\frac{\\ln(2 h_i / r_i)}{2 \\pi \\varepsilon_1}, \\qquad
P_{g,ij} = \\frac{\\ln(D'_{ij} / D_{ij})}{2 \\pi \\varepsilon_1}, \\qquad
\\varepsilon_1 = \\varepsilon_0 \\varepsilon_{r,1},
```

where

- ``\\varepsilon_1`` is the permittivity of the air \\[F/m\\], and
- ``h_i``, ``r_i``, ``D_{ij}`` and ``D'_{ij}`` are the lengths of
  [`Formula(::Val{:gary1976})`](@ref) \\[m\\].

The coefficients are ``\\Lambda_{ii}`` and ``\\Lambda_{ij}`` at ``\\kappa = 0``. The earth
shields a buried conductor, so each coefficient of a buried or mixed pair is zero. Only the
potential coefficients are given.

# Callables

`formula(Val(:P), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf P_g``
\\[m/F\\], with `i` the target conductor and `j` the source, and `i == j` the conductor
itself.
"""
Formula(::Val{:ideal})

defaults(::Type{Formula{:ideal}}) = (;)
domain(::Formula{:ideal}) = (;)

# The formula gives the potential coefficients alone.
validate(formula::Formula{:ideal}, ::typeof(potential!)) = formula
validate(formula::Formula{:ideal}, ::Int, ::Int) = formula

function (f::Formula{:ideal})(
        ::Val{:P}, i, j, buffers, cables, sample, s::Complex{T}) where {T}
    ε₁ = ε₀ * sample.media[1].eps_r
    cables[i].earth_layer == 1 && cables[j].earth_layer == 1 || return zero(complex(ε₁))
    D = hypot(cables[i].x - cables[j].x, cables[i].y - cables[j].y)
    D′ = hypot(cables[i].x - cables[j].x, cables[i].y + cables[j].y)
    return Λ(f, zero(s), cables[i].radius, D, D′) / (2T(π) * ε₁)
end
