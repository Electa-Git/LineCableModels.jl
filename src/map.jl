# What `map(f, x)` below stores for one value, at the number type `S`. Each kind of value has its
# method, because Julia did not infer an anonymous function that tests the kind with `isa` where
# a field is a number or `nothing`. The compiled code that called it was discarded in a session
# with IntervalArithmetic or Makie loaded first.
stored(f::F, ::Type{S}, value::Real) where {F, S} = convert(S, f(value))
function stored(f::F, ::Type{S}, value::Complex) where {F, S}
    return complex(convert(S, f(real(value))), convert(S, f(imag(value))))
end
stored(f, ::Type, value::Union{Integer, Symbol, AbstractString, Nothing}) = value
stored(f::F, ::Type, value) where {F} = map(f, value)

# `map(f, x)` maps the numbers of `x` by `f`, field by field, into the storing constructor of
# its type at the number type that `f` gives promoted with `Float64`, `X{S}(fields...)`, as the
# declaring constructors promote. `f` is defined at zero and returns one type. A number, a
# count, a name, `nothing` or a thing of the package maps by the method of `stored` for it. A
# vector or a tuple maps by its elements, and an element that is a pair or a named tuple
# by its own, among them the vectors of numbers or of pairs in a named tuple.
let U = Union{BaseGeometry.Placement, BaseGeometry.Segment, BaseGeometry.Arc,
        BaseGeometry.EllipticArc, Materials.Electric, Materials.Thermal, Earth.EarthLayer,
        Earth.EarthModel, DataModel.AbstractShape, DataModel.AbstractLayoutPattern,
        DataModel.AbstractCablePart, DataModel.LayRatio, DataModel.Pitch,
        DataModel.LayAngle, DataModel.CableDesign, DataModel.CableSystem,
        DataModel.CableData, Engine.LineParametersProblem},
    V = Union{U, BaseGeometry.Contour, Materials.Material}

    function Base.map(f::F, x::X) where {F, X <: U}
        S = promote_type(Float64, typeof(f(zero(eltype(x)))))
        point = value -> stored(f, S, value)
        # A function that calls itself here is boxed, and Julia infers none of its calls.
        pair = value -> value isa Pair ? point(value.first) => point(value.second) :
                        point(value)
        entries = value -> value isa Union{AbstractArray, Tuple} ? map(pair, value) :
                           point(value)
        row = value -> value isa NamedTuple ? map(entries, value) : pair(value)
        fields = map(ntuple(i -> getfield(x, i), Val(fieldcount(X)))) do value
            return value isa Union{AbstractArray, Tuple} ? map(row, value) : point(value)
        end
        return getfield(parentmodule(X), nameof(X)){S}(fields...)
    end

    # `==` and `isequal` compare two things of one type field by field, as two tuples, and
    # `isequal` things have one hash. Without these methods Julia compares the fields by
    # `===`, for which two equal `BigFloat`s or two equal vectors differ. The equality of two
    # numbers is that of their type: equal `Measurement`s can be independent, so a method that
    # needs one and the same material or shape tests `===`.
    function Base.:(==)(a::X, b::X) where {X <: V}
        return ntuple(i -> getfield(a, i), Val(fieldcount(X))) ==
               ntuple(i -> getfield(b, i), Val(fieldcount(X)))
    end
    function Base.isequal(a::X, b::X) where {X <: V}
        return isequal(ntuple(i -> getfield(a, i), Val(fieldcount(X))),
            ntuple(i -> getfield(b, i), Val(fieldcount(X))))
    end
    function Base.hash(x::X, h::UInt) where {X <: V}
        return hash(ntuple(i -> getfield(x, i), Val(fieldcount(X))), hash(nameof(X), h))
    end
end
