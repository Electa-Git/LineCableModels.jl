"""
$(TYPEDEF)

Store the limits of a quantity, in the unit of the quantity.

$(TYPEDFIELDS)
"""
struct Limits{T <: Real}
    "Lower limit, in the unit of the quantity."
    lower::T
    "Upper limit, in the unit of the quantity."
    upper::T
    "Scale on which the values between the limits are spaced, `:linear` or `:log`."
    scale::Symbol
end

"""
$(TYPEDEF)

Store the limits of a quantity as deviations from its nominal value.

$(TYPEDFIELDS)
"""
struct Percent{T <: Real}
    "Lower deviation \\[%\\]."
    lower::T
    "Upper deviation \\[%\\]."
    upper::T
    "Scale on which the values between the limits are spaced, `:linear` or `:log`."
    scale::Symbol
end

"""
$(TYPEDSIGNATURES)

Return the limits of an input, for a line `name = value in limits(lower, upper)` of a block of
[`@parametric`](@ref LineCableModels.Engine.@parametric).

# Arguments

- `lower`: lower limit, in the unit of the input.
- `upper`: upper limit, in the unit of the input.

# Keywords

- `scale`: `:linear`, or `:log` for an input whose limits differ by orders of magnitude, such as
  the resistivity of the earth. Default: `:linear`.
"""
function limits(lower::Real, upper::Real; scale::Symbol = :linear)
    return Limits(promote(lower, upper)..., scale)
end

"""
$(TYPEDSIGNATURES)

Return the limits of an input as deviations from its nominal value, for a line
`name = value in percent(lower, upper)` of a block of
[`@parametric`](@ref LineCableModels.Engine.@parametric). A deviation is a percentage of the magnitude
of the nominal value: with `percent(-5, 10)`, the limits of `-1.0` are `-1.05` and `-0.9`.

# Arguments

- `lower`: lower deviation \\[%\\], negative for a limit below the nominal value.
- `upper`: upper deviation \\[%\\].

# Keywords

- `scale`: `:linear` or `:log`, as in [`limits`](@ref). Default: `:linear`.
"""
function percent(lower::Real, upper::Real; scale::Symbol = :linear)
    return Percent(promote(lower, upper)..., scale)
end

"""
$(TYPEDSIGNATURES)

Throw an error. The limits of an input are given in a block of
[`@parametric`](@ref LineCableModels.Engine.@parametric), after the name and the nominal value of the
input.

# Errors

- Throws `DomainError` when `value` does not lie between the limits.
- Throws `ArgumentError` when it does, because an input has a name.
"""
function Base.in(value::Real, range::Union{Limits, Percent})
    Bounded(value, range)
    throw(ArgumentError("limits are given in a block of @parametric, to an input with a name: " *
                        "`name = $value in limits(lower, upper)`"))
end

"""
$(TYPEDEF)

Represent a quantity with a nominal value and its limits. Each value between the limits can
occur.

$(TYPEDFIELDS)
"""
struct Bounded{T <: Real}
    "Nominal value, in the unit of the quantity."
    nominal::T
    "Lower limit, in the unit of the quantity."
    lower::T
    "Upper limit, in the unit of the quantity."
    upper::T
    "Scale on which the values between the limits are spaced, `:linear` or `:log`."
    scale::Symbol
end

"""
$(TYPEDSIGNATURES)

Build the quantity with the nominal value `nominal` and the limits `range`.

# Errors

- Throws `DomainError` when `nominal` does not lie between the limits.
- Throws `DomainError` for a `:log` scale with a lower limit that is not positive.
- Throws `ArgumentError` for a scale other than `:linear` and `:log`.
"""
function Bounded(nominal::Real, range::Limits)
    (; lower, upper, scale) = range
    lower <= nominal <= upper || throw(DomainError(nominal,
        "the nominal value must lie between its limits, $lower and $upper"))
    scale in (:linear, :log) || throw(ArgumentError(
        "the scale of the limits must be :linear or :log; got :$scale"))
    scale === :log && lower <= 0 &&
        throw(DomainError(lower,
            "the lower limit must be positive on a :log scale"))
    return Bounded(promote(nominal, lower, upper)..., scale)
end
function Bounded(nominal::Real, range::Percent)
    lower, upper = nominal .+ abs(nominal) .* (range.lower, range.upper) ./ 100
    return Bounded(nominal, Limits(lower, upper, range.scale))
end

"""
$(TYPEDEF)

Represent one axis of a study by the values that its inputs take. Several inputs on one axis
change together.

$(TYPEDFIELDS)
"""
struct Grid{N, V <: Union{Vector, Bounded}}
    "Names of the inputs."
    names::NTuple{N, Symbol}
    "Values, as a list of named tuples or as a quantity with its limits."
    values::V

    @doc """
    $(TYPEDSIGNATURES)

    Build the axis on which the inputs `names` take each value of `list`, a tuple, a range, a
    vector or an iterator such as `zip(a, b)`. For several names, each value is a tuple with one
    entry per name.

    # Errors

    - Throws `ArgumentError` when a value for several names is not a tuple with one entry per
      name.
    """
    function Grid(names::NTuple{N, Symbol}, list) where {N}
        values = map([list...]) do value
            N == 1 && return NamedTuple{names}((value,))
            value isa NTuple{N, Any} && return NamedTuple{names}(value)
            throw(ArgumentError("the inputs $(join(names, ", ")) take one tuple of $N values at " *
                                "each point, as in `[(a1, b1), (a2, b2)]` or `zip(a, b)`; got $value"))
        end
        return new{N, typeof(values)}(names, values)
    end

    @doc """
    $(TYPEDSIGNATURES)

    Build the axis of the input `name` with the nominal value `nominal` and the limits `range`,
    from [`limits`](@ref) or [`percent`](@ref).

    # Errors

    - Throws `ArgumentError` when `range` is a list. The values of a list have no nominal one.
    """
    function Grid(name::Tuple{Symbol}, nominal::Real, range::Union{Limits, Percent})
        values = Bounded(nominal, range)
        return new{1, typeof(values)}(name, values)
    end
end

function Grid(::Tuple{Vararg{Symbol}}, range::Union{Limits, Percent})
    throw(ArgumentError("an input with limits needs its nominal value: write " *
                        "`name = value in limits(lower, upper)`"))
end

function Grid(::Tuple{Symbol}, nominal, range)
    throw(ArgumentError("the value $nominal takes limits after `in`, from " *
                        "limits(lower, upper) or percent(lower, upper); each value of a " *
                        "list is taken with `name in [...]`, and a test of membership is " *
                        "written before the block"))
end

"""
$(TYPEDEF)

Represent the inputs of a study.

$(TYPEDFIELDS)
"""
struct Gridspace{G <: Tuple{Vararg{Grid}}}
    "Axes of the study, in their order."
    grids::G
end

"""
$(TYPEDSIGNATURES)

Build the inputs of a study from its axes.
"""
Gridspace(grids::Grid...) = Gridspace(grids)

"""
$(TYPEDSIGNATURES)

Return the names of the inputs, in the order of the axes.
"""
function Base.keys(space::Gridspace)
    return foldl((names, grid) -> (names..., grid.names...), space.grids; init = ())
end

"""
$(TYPEDSIGNATURES)

Return the value of an input with limits at the position `ξ` between them:

```math
x(\\xi) = \\frac{(1 - \\xi) x_1 + (1 + \\xi) x_2}{2}, \\qquad
\\ln x(\\xi) = \\frac{(1 - \\xi) \\ln x_1 + (1 + \\xi) \\ln x_2}{2},
```

on a `:linear` and on a `:log` scale, where ``x_1`` is the lower limit and ``x_2`` the upper
limit.

# Arguments

- `grid`: input with limits.
- `ξ`: position, from -1 at the lower limit to 1 at the upper limit \\[dimensionless\\].
"""
function point(grid::Grid{1, <:Bounded}, ξ::Real)
    (; lower, upper, scale) = grid.values
    scale === :linear && return ((1 - ξ) * lower + (1 + ξ) * upper) / 2
    return exp(((1 - ξ) * log(lower) + (1 + ξ) * log(upper)) / 2)
end

"""
$(TYPEDSIGNATURES)

Return the point of a study at one position per input, as a named tuple. The number type of
the values is that of the positions, such as a dual number for a derivative. Each input of
`space` has limits.

# Arguments

- `space`: inputs of the study.
- `ξ`: positions of the inputs in their order, each from -1 to 1 \\[dimensionless\\].
"""
function point(space::Gridspace, ξ)
    return NamedTuple{keys(space)}(map(point, space.grids, Tuple(ξ)))
end

"""
$(TYPEDEF)

Supertype of the studies. A study gives the values of the inputs with limits by its method of
[`points`](@ref). Each value of a list is taken in every study.
"""
abstract type AbstractStudy end

"""
    points(space, study)

Return the points of a study as an array of named tuples, with one value per input.

# Arguments

- `space`: inputs of the study.
- `study`: [`Combinatorial`](@ref), [`MonteCarlo`](@ref) or [`LinearError`](@ref).

# Errors

- Throws `ArgumentError` for a study without a method, such as `LinearError` before
  `using Measurements`.
"""
function points(space::Gridspace, study::AbstractStudy)
    throw(ArgumentError("the study $(nameof(typeof(study))) has no method of `points`; that " *
                        "of LinearError is in the extension loaded by `using Measurements`"))
end

"""
$(TYPEDSIGNATURES)

Return the points of a study that takes the values `draws` of the inputs with limits, for each
combination of the lists. The axes of the array are those of the lists, in their order, and
then those of `draws`.

# Arguments

- `draws`: function from the grids of the inputs with limits, a named tuple, to an array of
  named tuples with their values.
- `space`: inputs of the study.
"""
function points(draws, space::Gridspace)
    lists = [grid.values for grid in space.grids if grid.values isa Vector]
    return [NamedTuple{keys(space)}(merge(draw, list...))
            for list in Iterators.product(lists...), draw in draws(bounded(space))]
end

"""
$(TYPEDSIGNATURES)

Return the axes of the inputs with limits, a named tuple with one [`Grid`](@ref) per input.
"""
function bounded(space::Gridspace)
    grids = filter(grid -> grid.values isa Bounded, space.grids)
    return NamedTuple{map(grid -> only(grid.names), grids)}(grids)
end
