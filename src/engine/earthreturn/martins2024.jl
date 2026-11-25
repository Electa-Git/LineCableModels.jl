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
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

function (f::Formula{:martins2024})(::Val{:Z}, i, j, buffers, input, media, s)
    (; ẑ, κ) = buffers.earth
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    section = f.options.integral
    # `1 / (ẑ₂ a₁ + ẑ₁ a₂)` over the height in the air and the depth in the earth
    J = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (d = ((ẑ[2], ẑ[1]),), h = (h_a, h_g))),
        section.method, section, buffers))
    return ẑ[1] * ẑ[2] / π * J
end

function (f::Formula{:martins2024})(::Val{:P}, i, j, buffers, input, media, s)
    (; ŷ, ẑ, κ) = buffers.earth
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    # The forms of the magnetic and of the electric denominator in the roots.
    Δẑ, Δŷ = (ẑ[2], ẑ[1]), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `(ẑ₁ a₁ + ẑ₂ a₂) / (Δẑ Δŷ)` over the height in the air and the depth in the earth
    P = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (n = (ẑ[1], ẑ[2]), d = (Δẑ, Δŷ), h = (h_a, h_g))),
        section.method, section, buffers))
    return s / π * P
end
