defaults(::Type{Formula{:wise1934}}) = (integral = integrate => :quad,)
domain(::Formula{:wise1934}) = (mu_r_earth = 1.0 .. 1.0, Γ = 0.0 .. 0.0)

validate(formula::Formula{:wise1934}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:wise1934}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:wise1934}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, and D_ii = 0 gives Λ_ii.
function (f::Formula{:wise1934})(::Val{:Z}, i, j, buffers, input, media, s)
    r_i = input.radius[i]
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    κ₁² = s^2 * μ₀ * (ε₀ * media[1].eps_r)
    κ₂² = s * μ₀ * buffers.earth.ŷ[2]
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the height in the air, with `a₁ = λ` and `a₂² = λ² + κ₂² − κ₁²`
    J = first(integrate(
        SommerfeldIntegral(
            (zero(s), sqrt(κ₂² - κ₁²)), y, (d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2π) * (Λ(f, zero(s), r_i, D, D′) + 2J)
end
