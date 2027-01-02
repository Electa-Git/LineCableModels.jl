"""
$(TYPEDEF)

Study at the nominal values of the inputs with limits, each with the standard deviation that
[`deviation`](@ref) returns from its limits. Measurements propagates the standard deviations to
the result by the derivatives at the nominal values. The method of [`points`](@ref) is in the
extension loaded by `using Measurements`.
"""
struct LinearError <: AbstractStudy end

"""
$(TYPEDSIGNATURES)

Return the standard deviation of a quantity from its limits. The quantity is uniform between
them on its scale, as in clauses 4.3.7 and 4.3.8 of [JCGM100](@cite). With ``x_0`` the nominal
value, ``x_1`` the lower limit and ``x_2`` the upper limit, the standard deviation is

```math
\\sigma = \\frac{x_2 - x_1}{2 \\sqrt{3}}, \\qquad
\\sigma = x_0 \\frac{\\ln(x_2 / x_1)}{2 \\sqrt{3}},
```

on a `:linear` scale and, to first order, on a `:log` scale.
"""
function deviation(quantity::Bounded)
    (; nominal, lower, upper, scale) = quantity
    return (scale === :linear ? upper - lower : nominal * log(upper / lower)) / (2sqrt(3))
end
