defaults(::Type{Formula{:schelkunoff1934}}) = (order = 0,)

# The highest order is a nonnegative integer.
function validate(options::FormulationOptions{<:Formula{:schelkunoff1934}})
    options.order >= 0 || throw(DomainError(options.order,
        "the option order must be a nonnegative integer: the highest harmonic order of the field around a member that the recipes keep"))
    return options
end

# The internal and the insulation impedance have one order.
function validate(internal::Formula{:schelkunoff1934}, insulation::AbstractInsulationImpedance)
    internal.options.order == insulation.options.order || throw(ArgumentError(
        "the internal-impedance formula :$(nameof(internal)) has order $(internal.options.order) and the insulation-impedance formula :$(nameof(insulation)) has order $(insulation.options.order); the impedances of an interior take the surfaces and the layers at one order"))
    return internal
end

function (::Formula{:schelkunoff1934})(
        r_in::T, r_ex::T, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    m = sqrt(ẑ * ŷ)
    w_ex = m * r_ex
    if iszero(nominal(r_in))
        numerator = besselix(0, w_ex)
        denominator = besselix(1, w_ex)
        outer = (ẑ / 2π) * (1 / w_ex) * (numerator / denominator)
        return (inner = zero(outer), outer, transfer = zero(outer))
    end

    w_in = m * r_in
    sc_in = exp(abs(real(w_in)) - w_ex)
    sc_ex = exp(abs(real(w_ex)) - w_in)
    sc = sc_in / sc_ex
    i0_in = besselix(0, w_in)
    i1_in = besselix(1, w_in)
    k0_in = besselkx(0, w_in)
    k1_in = besselkx(1, w_in)
    i0_ex = besselix(0, w_ex)
    i1_ex = besselix(1, w_ex)
    k0_ex = besselkx(0, w_ex)
    k1_ex = besselkx(1, w_ex)
    numerator = k0_in * i1_ex + sc * i0_in * k1_ex
    denominator = k1_in * i1_ex - sc * i1_in * k1_ex
    inner = (ẑ / 2π) * (1 / w_in) * (numerator / denominator)
    numerator = i0_ex * k1_in + sc * k0_ex * i1_in
    denominator = i1_ex * k1_in - sc * k1_ex * i1_in
    outer = (ẑ / 2π) * (1 / w_ex) * (numerator / denominator)
    numerator = one(sc_ex) / sc_ex
    denominator = i1_ex * k1_in - sc * i1_in * k1_ex
    transfer = (1 / (2π * r_in * r_ex * ŷ)) * (numerator / denominator)
    return (; inner, outer, transfer)
end

function (f::Formula{:schelkunoff1934})(
        n::Int, r_in::T, r_ex::T, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    iszero(n) && return f(r_in, r_ex, ŷ, ẑ)
    m = sqrt(ẑ * ŷ)
    w_in = m * r_in
    w_ex = m * r_ex
    N = n + ceil(Int, nominal(abs(w_ex))) + 80
    α_in = α_ex = complex(T(2N))
    for k in (N - 1):-1:n
        α_in = 2k + w_in^2 / α_in
        α_ex = 2k + w_ex^2 / α_ex
    end
    if iszero(nominal(r_in))
        outer = (ẑ / 2π) / (α_ex - n)
        return (inner = zero(outer), outer, transfer = zero(outer))
    end
    λ = besselix(0, w_in) * besselkx(0, w_ex) / (besselix(0, w_ex) * besselkx(0, w_in)) *
        exp(abs(real(w_in)) - abs(real(w_ex)) + w_in - w_ex)
    Π = besselix(0, w_ex) * besselkx(0, w_in)
    β_in = w_in * besselkx(0, w_in) / besselkx(1, w_in)
    β_ex = w_ex * besselkx(0, w_ex) / besselkx(1, w_ex)
    λ *= α_ex * β_in / (α_in * β_ex)
    Π *= w_ex * w_in / (α_ex * β_in)
    αk_in, αk_ex = α_in, α_ex
    for k in (n - 1):-1:1
        αk_in = 2k + w_in^2 / αk_in
        αk_ex = 2k + w_ex^2 / αk_ex
        β_in = w_in^2 / (β_in + 2(n - k))
        β_ex = w_ex^2 / (β_ex + 2(n - k))
        λ *= αk_ex * β_in / (αk_in * β_ex)
        Π *= w_ex * w_in / (αk_ex * β_in)
    end
    den = (β_in + n) * (α_ex - n) - λ * (α_in - n) * (β_ex + n)
    inner = (ẑ / 2π) * ((α_ex - n) + λ * (β_ex + n)) / den
    outer = (ẑ / 2π) * ((β_in + n) + λ * (α_in - n)) / den
    transfer = (ẑ / 2π) * exp(w_in - abs(real(w_ex))) / (Π * den)
    return (; inner, outer, transfer)
end
