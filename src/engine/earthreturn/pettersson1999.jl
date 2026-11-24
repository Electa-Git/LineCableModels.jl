defaults(::Type{Formula{:pettersson1999}}) = (integral = integrate => :quad,)
domain(::Formula{:pettersson1999}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:pettersson1999}, ::typeof(impedance!)) = formula
validate(formula::Formula{:pettersson1999}, ::typeof(potential!)) = formula
function validate(formula::Formula{:pettersson1999}, t::Int, s::Int)
    t == 1 && s == 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:pettersson1999}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SpectralIntegral, f.options.integral.method, T, buffers)
end

function Λ(::Formula{:pettersson1999}, ::Val{:self}, κ, r, h)
    iszero(κ) && return complex(log(2h / r))
    return besselk(0, κ * r) - besselk(0, 2κ * h)
end

function Λ(::Formula{:pettersson1999}, ::Val{:mutual}, κ, r, D, D′)
    iszero(κ) && return complex(log(D′ / D))
    return besselk(0, κ * D) - besselk(0, κ * D′)
end

function (f::Formula{:pettersson1999})(
        quantity::Union{Val{:Z}, Val{:P}}, ::Val{:self}, i, buffers, input, media, s, k)
    return f(quantity, Val(:mutual), i, i, buffers, input, media, s, k)
end

function (f::Formula{:pettersson1999})(
        ::Val{:Z}, ::Val{:mutual}, i, j, buffers, input, media, s, k)
    Γ = buffers.gamma[k]
    σ̃₁, σ̃₂ = buffers.σ̃
    κ₁² = s * μ₀ * σ̃₁ - Γ^2
    κ₂² = s * μ₀ * σ̃₂ - Γ^2
    κ = (sqrt(κ₁²), sqrt(κ₂²))
    h_i, h_j = input.y[i], input.y[j]
    H = h_i + h_j
    y = abs(input.x[i] - input.x[j])
    D, D′ = hypot(y, h_i - h_j), hypot(y, H)
    Λij = i == j ? Λ(f, Val(:self), κ[1], input.radius[i], h_i) :
          Λ(f, Val(:mutual), κ[1], input.radius[i], D, D′)
    # Keep the roots of the squared electric denominator that also annul Δ_σ.
    R = eltype(buffers.integral.points)
    σ̃n = (nominal(σ̃₁), nominal(σ̃₂))
    κ²n = (nominal(κ₁²), nominal(κ₂²))
    denominator = σ̃n[2]^2 - σ̃n[1]^2
    candidates = iszero(denominator) ? (zero(s), zero(s)) :
                 (1, -1) .* sqrt((σ̃n[1]^2 * κ²n[2] - σ̃n[2]^2 * κ²n[1]) / denominator)
    poles = map(candidates) do candidate
        a = σ̃n[2] * sqrt(candidate^2 + κ²n[1])
        b = σ̃n[1] * sqrt(candidate^2 + κ²n[2])
        return abs(a + b) <= sqrt(eps(R)) * (abs(a) + abs(b)) ? candidate : zero(candidate)
    end
    scales = (abs(nominal(κ[2] * σ̃₁ / σ̃₂)), abs(nominal(κ[1] * σ̃₂ / σ̃₁)))
    section = f.options.integral
    Z = first(integrate(
        SpectralIntegral(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                E = (exp(-a₁ * H + im * y * λ) + exp(-a₁ * H - im * y * λ)) / 2
                J = s * μ₀ * E / (a₁ + a₂)
                iszero(Γ) && return J
                Δσ = σ̃₂ * a₁ + σ̃₁ * a₂
                Θ = (exp(-a₁ * h_j + im * y * λ) + exp(-a₁ * h_j - im * y * λ)) *
                    (-expm1(-a₁ * h_i)) * a₂ / (2a₁ * Δσ)
                return J - Γ^2 * (E / Δσ + Θ)
            end,
            buffers, κ, poles, scales, h_j, y),
        section.method, section, buffers))
    return s * μ₀ / (2π) * Λij + Z / π
end

function (f::Formula{:pettersson1999})(
        ::Val{:P}, ::Val{:mutual}, i, j, buffers, input, media, s, k)
    Γ = buffers.gamma[k]
    σ̃₁, σ̃₂ = buffers.σ̃
    κ₁² = s * μ₀ * σ̃₁ - Γ^2
    κ₂² = s * μ₀ * σ̃₂ - Γ^2
    κ = (sqrt(κ₁²), sqrt(κ₂²))
    h_i, h_j = input.y[i], input.y[j]
    H = h_i + h_j
    y = abs(input.x[i] - input.x[j])
    D, D′ = hypot(y, h_i - h_j), hypot(y, H)
    Λij = i == j ? Λ(f, Val(:self), κ[1], input.radius[i], h_i) :
          Λ(f, Val(:mutual), κ[1], input.radius[i], D, D′)
    # Keep the roots of the squared electric denominator that also annul Δ_σ.
    R = eltype(buffers.integral.points)
    σ̃n = (nominal(σ̃₁), nominal(σ̃₂))
    κ²n = (nominal(κ₁²), nominal(κ₂²))
    denominator = σ̃n[2]^2 - σ̃n[1]^2
    candidates = iszero(denominator) ? (zero(s), zero(s)) :
                 (1, -1) .* sqrt((σ̃n[1]^2 * κ²n[2] - σ̃n[2]^2 * κ²n[1]) / denominator)
    poles = map(candidates) do candidate
        a = σ̃n[2] * sqrt(candidate^2 + κ²n[1])
        b = σ̃n[1] * sqrt(candidate^2 + κ²n[2])
        return abs(a + b) <= sqrt(eps(R)) * (abs(a) + abs(b)) ? candidate : zero(candidate)
    end
    scales = (abs(nominal(κ[2] * σ̃₁ / σ̃₂)), abs(nominal(κ[1] * σ̃₂ / σ̃₁)))
    section = f.options.integral
    Θ = first(integrate(
        SpectralIntegral(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                return σ̃₁ * a₂ / (a₁ * (σ̃₂ * a₁ + σ̃₁ * a₂)) *
                       (exp(-a₁ * h_j + im * y * λ) + exp(-a₁ * h_j - im * y * λ)) *
                       (-expm1(-a₁ * h_i)) / 2
            end,
            buffers, κ, poles, scales, h_j, y),
        section.method, section, buffers))
    return s / (2π * σ̃₁) * (Λij - 2Θ)
end
