"""
    Formula(Val(:ideal))

Potential coefficients of conductors over an earth of infinite conductivity, from the images of
the sources, for conductors in the air:

```math
P_{g,ii} = \\frac{\\ln(2 h_i / r_i)}{2 \\pi \\varepsilon_1}, \\qquad
P_{g,ij} = \\frac{\\ln(D'_{ij} / D_{ij})}{2 \\pi \\varepsilon_1},
```

where ``\\varepsilon_1 = \\varepsilon_0 \\varepsilon_{r,1}`` is the permittivity of the air
\\[F/m\\]. These are ``\\Lambda_{ii}`` and ``\\Lambda_{ij}`` at ``\\kappa = 0``. The earth shields
a buried conductor, so each coefficient of a buried or mixed pair is zero. The formula gives
the potential coefficients alone.

# Callables

`formula(Val(:P), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf P_g``
\\[m/F\\], with `i` the target and `j` the source, and `i == j` the conductor itself.
"""
Formula(::Val{:ideal})

defaults(::Type{Formula{:ideal}}) = (;)
domain(::Formula{:ideal}) = (Γ = 0.0 .. 0.0,)

# The formula gives the potential coefficients alone.
validate(formula::Formula{:ideal}, ::typeof(potential!)) = formula
validate(formula::Formula{:ideal}, ::Int, ::Int) = formula

function (f::Formula{:ideal})(::Val{:P}, i, j, buffers, input, media, s)
    ε₁ = ε₀ * media[1].eps_r
    input.earth_layer[i] == 1 && input.earth_layer[j] == 1 || return zero(complex(ε₁))
    D = hypot(input.x[i] - input.x[j], input.y[i] - input.y[j])
    D′ = hypot(input.x[i] - input.x[j], input.y[i] + input.y[j])
    return Λ(f, zero(s), input.radius[i], D, D′) / (2π * ε₁)
end
