defaults(::Type{Formula{:saad1996}}) = (;)
domain(::Formula{:saad1996}) = (mu_r_earth = 1.0 .. 1.0, Γ = 0.0 .. 0.0)

validate(formula::Formula{:saad1996}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:saad1996}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and H_ii = 2h_i.
function (f::Formula{:saad1996})(::Val{:Z}, i, j, buffers, input, media, s)
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    m = sqrt(s * μ₀ / media[2].rho)
    return s * μ₀ / (2π) *
           (besselk(0, m * D) + 2exp(-m * H) / (4 + m^2 * y^2))
end
