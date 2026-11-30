returned() = nothing
located(xs, x) = findfirst(==(x), xs) === nothing
function bound(xs, x)
    i = findfirst(==(x), xs)
    i === nothing && throw(ArgumentError("absent"))
    return i
end
function walked(itr)
    next = iterate(itr)
    while next !== nothing
        (value, state) = next
        next = iterate(itr, state)
    end
end
looped(itr) =
    while (next = iterate(itr)) !== nothing
    end
parsed(text) = something(tryparse(Int, text), 0)
matched(text) = isnothing(match(r"a", text))
compared(x) = x !== Some(1)
annotated()::Nothing = nothing
text = "x === nothing, isnothing(x), ::Nothing, Union{Nothing, Int}" # isnothing(x)
function sought(xs, x::T)::Union{Nothing, T} where {T}
    k = findfirst(==(x), xs)
    k === nothing && return nothing
    return xs[k]
end
function read(xs, x)
    value = sought(xs, x)
    value === nothing && return zero(x)
    return value
end
direct(xs, x) = sought(xs, x) === nothing
least(xs)::Union{Nothing, Int} = isempty(xs) ? nothing : minimum(xs)
tested(xs) = isnothing(least(xs))
greatest(xs::Vector{T})::Union{Nothing, T} where {T} = isempty(xs) ? nothing : maximum(xs)
bounded(xs) = something(greatest(xs), 0)
