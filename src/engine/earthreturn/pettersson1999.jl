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
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

function Λ(::Formula{:pettersson1999}, κ, r, D, D′)
    iszero(κ) && return complex(log(D′ / D))
    return besselk(0, κ * D) - besselk(0, κ * D′)
end

# The diagonal takes D_ii = r_i and D′_ii = 2h_i.
function (f::Formula{:pettersson1999})(::Val{:Z}, i, j, buffers, input, media, s)
    Γ = buffers.Γx[]
    (; ŷ, κ) = buffers.earth
    h_i, h_j = input.y[i], input.y[j]
    H = h_i + h_j
    y = abs(input.x[i] - input.x[j])
    D = i == j ? input.radius[i] : hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    Λij = Λ(f, κ[1], input.radius[i], D, D′)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `s μ₀ / (a₁ + a₂)` and `−Γ² / Δŷ` over the two heights. Then `−Γ² a₂ / (a₁ Δŷ)` at the
    # height of the source, over the vertical from the interface to the target. At Γ = 0 the
    # first term is the integral.
    Z = iszero(Γ) ?
        first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y, (c = s * μ₀, d = ((1, 1),), h = (H, 0))),
        section.method, section, buffers)) :
        first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y,
            (c = s * μ₀, d = ((1, 1),), h = (H, 0)),
            (c = -Γ^2, d = (Δŷ,), h = (H, 0)),
            (c = -Γ^2, n = a₂, d = (a₁, Δŷ), h = (h_j, 0), Δh = (h_i, 0))),
        section.method, section, buffers))
    return s * μ₀ / (2π) * Λij + Z / π
end

# The diagonal takes D_ii = r_i and D′_ii = 2h_i.
function (f::Formula{:pettersson1999})(::Val{:P}, i, j, buffers, input, media, s)
    (; ŷ, κ) = buffers.earth
    h_i, h_j = input.y[i], input.y[j]
    H = h_i + h_j
    y = abs(input.x[i] - input.x[j])
    D = i == j ? input.radius[i] : hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    Λij = Λ(f, κ[1], input.radius[i], D, D′)
    # The forms of the two roots and of the electric denominator in the roots.
    a₁, a₂, Δŷ = (1, 0), (0, 1), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `ŷ₁ a₂ / (a₁ Δŷ)` at the height of the source, over the vertical from the interface to
    # the target
    Θ = first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y,
            (c = ŷ[1], n = a₂, d = (a₁, Δŷ), h = (h_j, 0), Δh = (h_i, 0))),
        section.method, section, buffers))
    return s / (2π * ŷ[1]) * (Λij - 2Θ)
end
