defaults(::Type{Formula{:ametani1980}}) = (order = 0,)

# The highest order is a nonnegative integer.
function validate(options::FormulationOptions{<:Formula{:ametani1980}})
    options.order >= 0 || throw(DomainError(options.order,
        "the option order must be a nonnegative integer: the highest harmonic order of the field around a member that the recipes keep"))
    return options
end

function (::Formula{:ametani1980})(r_in::T, r_ex::T, ẑ::Complex{T}) where {T <: Real}
    factor = ẑ / 2π
    iszero(r_in) && return zero(factor)
    return factor * log(r_ex / r_in)
end
