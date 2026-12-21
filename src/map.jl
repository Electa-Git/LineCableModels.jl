# `map(f, x)` maps the numbers of `x` by `f`, field by field, into the storing constructor of
# its type at the number type that `f` gives promoted with `Float64`, `X{S}(fields...)`, as the
# declaring constructors promote. `f` is defined at zero and returns one type. A count, a name
# or `nothing` stays. A number maps by `f`, a thing of the package by `map`, a complex point by
# its coordinates, a pair by its two halves, a vector or a tuple by its elements.
function Base.map(f::F,
        x::X) where {F,
        X <: Union{BaseGeometry.Placement, BaseGeometry.Segment, BaseGeometry.Arc,
            BaseGeometry.EllipticArc, Earth.EarthLayer, Earth.EarthModel,
            DataModel.AbstractShape, DataModel.AbstractLayoutPattern,
            DataModel.AbstractCablePart, DataModel.Offset, DataModel.LayRatio,
            DataModel.Pitch, DataModel.LayAngle, DataModel.Helix,
            Engine.LineParametersProblem}}
    S = promote_type(Float64, typeof(f(zero(eltype(x)))))
    point = value -> value isa Real ? convert(S, f(value)) :
                     value isa Complex ?
                     complex(convert(S, f(real(value))), convert(S, f(imag(value)))) :
                     value isa Pair ? map(f, value.first) => map(f, value.second) :
                     map(f, value)
    fields = map(ntuple(i -> getfield(x, i), Val(fieldcount(X)))) do value
        return value isa Union{Integer, Symbol, AbstractString, Nothing} ? value :
               value isa Union{AbstractArray, Tuple} ? map(point, value) : point(value)
    end
    return getfield(parentmodule(X), nameof(X)){S}(fields...)
end
