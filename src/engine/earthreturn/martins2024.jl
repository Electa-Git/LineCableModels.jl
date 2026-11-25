defaults(::Type{Formula{:martins2024}}) = (integral = integrate => :quad,)
domain(::Formula{:martins2024}) = (;)

validate(formula::Formula{:martins2024}, ::typeof(impedance!)) = formula
validate(formula::Formula{:martins2024}, ::typeof(potential!)) = formula
function validate(formula::Formula{:martins2024}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:martins2024}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SpectralIntegral, f.options.integral.method, T, buffers)
end

function (f::Formula{:martins2024})(
        ::Val{:Z}, ::Val{:mutual}, i, j, buffers, input, media, s)
    Γ = buffers.Γx[]
    ŷ₁, ŷ₂ = buffers.earth.ŷ
    ẑ₁, ẑ₂ = buffers.earth.ẑ
    κ₁² = ẑ₁ * ŷ₁ - Γ^2
    κ₂² = ẑ₂ * ŷ₂ - Γ^2
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    section = f.options.integral
    J = first(integrate(
        SpectralIntegral(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                exponent = -a₁ * h_a - a₂ * h_g
                return (exp(exponent + im * y * λ) + exp(exponent - im * y * λ)) /
                       (2 * (ẑ₂ * a₁ + ẑ₁ * a₂))
            end,
            buffers,
            (sqrt(κ₁²), sqrt(κ₂²)),
            (),
            (),
            h_a + h_g,
            y),
        section.method, section, buffers))
    return ẑ₁ * ẑ₂ / π * J
end

function (f::Formula{:martins2024})(
        ::Val{:P}, ::Val{:mutual}, i, j, buffers, input, media, s)
    Γ = buffers.Γx[]
    ŷ₁, ŷ₂ = buffers.earth.ŷ
    ẑ₁, ẑ₂ = buffers.earth.ẑ
    κ₁² = ẑ₁ * ŷ₁ - Γ^2
    κ₂² = ẑ₂ * ŷ₂ - Γ^2
    κ = (sqrt(κ₁²), sqrt(κ₂²))
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    # Keep the roots of the squared electric denominator that also annul Δ_σ.
    R = eltype(buffers.integral.points)
    ŷn = (nominal(ŷ₁), nominal(ŷ₂))
    κ²n = (nominal(κ₁²), nominal(κ₂²))
    denominator = ŷn[2]^2 - ŷn[1]^2
    candidates = iszero(denominator) ? (zero(s), zero(s)) :
                 (1, -1) .* sqrt((ŷn[1]^2 * κ²n[2] - ŷn[2]^2 * κ²n[1]) / denominator)
    poles = map(candidates) do candidate
        a = ŷn[2] * sqrt(candidate^2 + κ²n[1])
        b = ŷn[1] * sqrt(candidate^2 + κ²n[2])
        return abs(a + b) <= sqrt(eps(R)) * (abs(a) + abs(b)) ? candidate : zero(candidate)
    end
    scales = (abs(nominal(κ[2] * ŷ₁ / ŷ₂)), abs(nominal(κ[1] * ŷ₂ / ŷ₁)))
    section = f.options.integral
    P = first(integrate(
        SpectralIntegral(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                exponent = -a₁ * h_a - a₂ * h_g
                return (ẑ₁ * a₁ + ẑ₂ * a₂) *
                       (exp(exponent + im * y * λ) + exp(exponent - im * y * λ)) /
                       (2 * (ẑ₂ * a₁ + ẑ₁ * a₂) * (ŷ₂ * a₁ + ŷ₁ * a₂))
            end,
            buffers,
            κ,
            poles,
            scales,
            h_a + h_g,
            y),
        section.method, section, buffers))
    return s / π * P
end
