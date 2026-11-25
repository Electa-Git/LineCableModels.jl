defaults(::Type{Formula{:xue2018}}) = (integral = integrate => :quad,)
domain(::Formula{:xue2018}) = (mu_r_earth = 1.0 .. 1.0,)

validate(formula::Formula{:xue2018}, ::typeof(impedance!)) = formula
validate(formula::Formula{:xue2018}, ::typeof(potential!)) = formula
function validate(formula::Formula{:xue2018}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:xue2018}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

Λ(::Formula{:xue2018}, κ, r, D, D′) = besselk(0, κ * D) - besselk(0, κ * D′)

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(::Val{:Z}, i, j, buffers, input, media, s)
    Γ = buffers.Γx[]
    (; ŷ, κ) = buffers.earth
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    # The forms of the root of the earth and of the electric denominator in the roots.
    a₂, Δŷ = (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `1 / (a₁ + a₂)` over the depth in the earth
    J = first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y, (d = ((1, 1),), h = (0, H))),
        section.method, section, buffers))
    # `(ŷ₂ − ŷ₁) / (a₂ (a₁ + a₂) Δŷ)` over the depth in the earth
    M = iszero(Γ) ? zero(J) :
        first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (c = ŷ[2] - ŷ[1], d = (a₂, (1, 1), Δŷ), h = (0, H))),
        section.method, section, buffers))
    return s * μ₀ / (2π) *
           (Λ(f, κ[2], input.radius[i], D, D′) + 2J - 2Γ^2 * M)
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:xue2018})(::Val{:P}, i, j, buffers, input, media, s)
    (; ŷ, κ) = buffers.earth
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `ŷ₂ a₁ / (a₂ Δŷ)` over the depth in the earth
    P̃ = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (c = ŷ[2], n = a₁, d = (a₂, Δŷ), h = (0, H))),
        section.method, section, buffers))
    return s / (2π * ŷ[2]) * (Λ(f, κ[2], input.radius[i], D, D′) + 2P̃)
end
