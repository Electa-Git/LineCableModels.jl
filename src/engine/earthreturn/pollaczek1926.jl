defaults(::Type{Formula{:pollaczek1926}}) = (integral = integrate => :quad,)
domain(::Formula{:pollaczek1926}) = (mu_r_earth = 1.0 .. 1.0, Γ = 0.0 .. 0.0)

validate(formula::Formula{:pollaczek1926}, ::typeof(impedance!)) = formula
function validate(formula::Formula{:pollaczek1926}, t::Int, s::Int)
    t > 1 || s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:pollaczek1926}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SpectralIntegral, f.options.integral.method, T, buffers)
end

Λ(::Formula{:pollaczek1926}, κ, r, D, D′) = besselk(0, κ * D) - besselk(0, κ * D′)

function (::Formula{:pollaczek1926})(::Val{:J}, ::Val{:earth}, λ, γ², H, y)
    a = sqrt(λ^2 + γ²)
    return (exp(-(H + im * y) * λ) + exp(-(H - im * y) * λ)) * exp(-H * γ² / (a + λ)) /
           (2 * (λ + a))
end

function (::Formula{:pollaczek1926})(::Val{:J}, ::Val{:mixed}, λ, γ², h_g, H, y)
    a = sqrt(λ^2 + γ²)
    return (exp(-(H + im * y) * λ) + exp(-(H - im * y) * λ)) * exp(-h_g * γ² / (a + λ)) /
           (2 * (λ + a))
end

# A pair in the earth takes the Green function of (20b), and the diagonal takes y_ii = 0,
# H_ii = 2h_i and D_ii = r_i. A pair across the interface takes that of (19a) and (20a),
# with H = h_a + h_g.
function (f::Formula{:pollaczek1926})(::Val{:Z}, i, j, buffers, input, media, s)
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = abs(input.x[i] - input.x[j])
    H = h_i + h_j
    γ² = s * μ₀ * inv(media[2].rho)
    section = f.options.integral
    if (input.earth_layer[i] == 1) == (input.earth_layer[j] == 1)
        D = i == j ? input.radius[i] : hypot(y, h_i - h_j)
        D′ = hypot(y, H)
        J = first(integrate(
            SpectralIntegral(
                λ -> f(Val(:J), Val(:earth), λ, γ², H, y), buffers,
                (zero(s), sqrt(γ²)), (), (), H, y),
            section.method, section, buffers))
        return s * μ₀ / (2π) * (Λ(f, sqrt(γ²), input.radius[i], D, D′) + 2J)
    else
        h_g = -min(input.y[i], input.y[j])
        J = first(integrate(
            SpectralIntegral(
                λ -> f(Val(:J), Val(:mixed), λ, γ², h_g, H, y), buffers,
                (zero(s), sqrt(γ²)), (), (), H, y),
            section.method, section, buffers))
        return s * μ₀ / (2π) * 2J
    end
end
