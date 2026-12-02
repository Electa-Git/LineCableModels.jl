defaults(::Type{Formula{:ametani1980}}) = (order = 0,)

function (::Formula{:ametani1980})(r_in::T, r_ex::T, ẑ::Complex{T}) where {T <: Real}
    factor = ẑ / 2π
    iszero(r_in) && return zero(factor)
    return factor * log(r_ex / r_in)
end
