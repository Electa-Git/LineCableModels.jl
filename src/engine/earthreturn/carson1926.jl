defaults(::Type{Formula{:carson1926}}) = (integral = integrate => :quad,)
domain(::Formula{:carson1926}) = (mu_r_earth = 1.0 .. 1.0, Γ = 0.0 .. 0.0)

validate(formula::Formula{:carson1926}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:carson1926}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:carson1926}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

# The diagonal takes y_ii = 0 and H_ii = 2h_i, and D_ii = 0 gives Λ_ii.
function (f::Formula{:carson1926})(::Val{:Z}, i, j, buffers, input, media, s)
    r_i = input.radius[i]
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    γ² = s * μ₀ * inv(media[2].rho)
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the height in the air, with `a₁ = λ`
    J = first(integrate(
        SommerfeldIntegral((zero(s), sqrt(γ²)), y, (d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2π) * (Λ(f, zero(s), r_i, D, D′) + 2J)
end
