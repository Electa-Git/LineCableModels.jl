"""
$(TYPEDEF)

Store the declared options of a formula or formulation owner `O` as a typed record. Read
option values through properties of the record. Its keys are flat. A selectable sub-method
is one section under its selector: the option `integral = (method = :quad, rtol = 1e-8)`
sets the controls of the method `:quad`, which is stored in the record as the tag
`Val(:quad)`. Records of one owner are equal when their values are equal, and equal records
have one type.

$(TYPEDFIELDS)
"""
struct FormulationOptions{O, NT <: NamedTuple}
    "Options, each in the type of its default."
    values::NT
    function FormulationOptions{O}(values::NT) where {O, NT <: NamedTuple}
        return new{O, NT}(values)
    end
end

"""
$(TYPEDSIGNATURES)

Build the options of `O` from [`defaults`](@ref) and the supplied keywords.
[`select`](@ref) converts each value to the type of its default and checks that it lies in
the range declared with it. An option whose default is none, `()`, has the type of the value
that the caller gives.

# Arguments

- `O`: formula or formulation type whose options are declared.

# Keywords

- `kw...`: option values that replace the defaults.

# Returns

- A `FormulationOptions` record with the declared keys in their declared order.

# Errors

- Throws `ArgumentError` for a keyword that is not an option of `O`.
- Throws `DomainError` for a value outside the range of its option.
"""
function FormulationOptions(::Type{O}; kw...) where {O}
    return FormulationOptions{O}(select(defaults(O), NamedTuple(kw)))
end

"""
$(TYPEDEF)

Store the declared options of a backend owner `B` for one computation.
Read option values through properties of the record. Records of one owner are equal when
their values are equal.

$(TYPEDFIELDS)
"""
struct ComputationOptions{B, NT <: NamedTuple}
    "Options, each in the type of its default."
    values::NT
    function ComputationOptions{B}(values::NT) where {B, NT <: NamedTuple}
        return new{B, NT}(values)
    end
end

"""
$(TYPEDSIGNATURES)

Build the options of `B` for a computation by a formulation of type `F` from
[`defaults`](@ref) and the supplied keywords. [`select`](@ref) converts each value to its
declared type and checks that it lies in its declared range.

# Arguments

- `B`: backend type whose options are declared.
- `F`: formulation type of the computation.

# Keywords

- `kw...`: option values that replace the defaults.

# Returns

- A `ComputationOptions` record with the declared keys in their declared order.

# Errors

- Throws `ArgumentError` for a keyword that is not an option of `B`.
- Throws `DomainError` for a value outside the range of its option.
"""
function ComputationOptions(::Type{B}, ::Type{F}; kw...) where {B, F}
    return ComputationOptions{B}(select(defaults(B, F), NamedTuple(kw)))
end

# A backend declares options for the formulations that it computes.
function defaults(::Type{B}, ::Type{F}) where {
        B <: AbstractBackend, F <: AbstractFormulation}
    throw(ArgumentError("$(nameof(B)) does not implement $(nameof(F))"))
end

function Base.getproperty(
        options::Union{FormulationOptions, ComputationOptions}, name::Symbol)
    return getproperty(getfield(options, :values), name)
end
function Base.propertynames(options::Union{FormulationOptions, ComputationOptions})
    return propertynames(getfield(options, :values))
end
function Base.:(==)(a::FormulationOptions{O}, b::FormulationOptions{O}) where {O}
    return getfield(a, :values) == getfield(b, :values)
end
function Base.:(==)(a::ComputationOptions{B}, b::ComputationOptions{B}) where {B}
    return getfield(a, :values) == getfield(b, :values)
end

# A scalar option takes the type of its default.
select(default, value) = convert(typeof(default), value)

# An option declared with its range takes its default unless the caller supplies a value.
select(option::O, ::O) where {O <: NamedTuple{(:default, :range)}} = option.default
function select(option::NamedTuple{(:default, :range)}, value::Number)
    select(option.default, value)
end

# An option without a default and with a range takes a value of the type of that range, or none.
function select(option::NamedTuple{(:default, :range), <:Tuple{Tuple{}, Any}}, value::Number)
    return convert(eltype(option.range), value)
end
function select(option::NamedTuple{(:default, :range), <:Tuple{Tuple{}, Any}}, ::Tuple{})
    option.default
end

# An option whose default is none takes one finite value as a complex number.
function select(::Tuple{}, value::Number)
    isfinite(value) || throw(DomainError(value, "the option must be finite"))
    return ComplexF64(value)
end

"""
$(TYPEDSIGNATURES)

Merge supplied options into their defaults, then convert each value through
[`select`](@ref). An option is declared by its default, or by its default and the range that
contains its values, `(default = 0, range = 0:typemax(Int))`. The default is none, `()`, where the
computation determines the value that the caller does not give.

# Arguments

- `declared`: option keys and default values, with their ranges.
- `supplied`: option values that replace defaults.

# Returns

- A `NamedTuple` with the declared keys in their order. Each value has the type of its
  default, or the type of the value that the caller gives where the default is none, `()`.

# Errors

- Throws `ArgumentError` for a supplied key that `declared` lacks.
- Throws `DomainError` for a value outside the range of its option.
"""
function select(declared::NamedTuple, supplied::NamedTuple)
    unknown = setdiff(keys(supplied), keys(declared))
    isempty(unknown) || throw(ArgumentError(
        "unknown options $(Tuple(unknown)); the options are $(keys(declared))"))
    merged = merge(declared, supplied)
    values = map(select, Tuple(declared), Tuple(merged))
    map(keys(declared), Tuple(declared), values) do key, option, value
        option isa NamedTuple{(:default, :range)} && value !== option.default &&
            !(value in option.range) &&
            throw(DomainError(value, "the option $key must be in $(option.range)"))
    end
    return NamedTuple{keys(declared)}(values)
end
