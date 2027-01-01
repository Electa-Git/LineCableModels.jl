"""
$(TYPEDEF)

Study of each combination of the values of the inputs. An input with limits takes its nominal
value, or evenly spaced values from its lower to its upper limit on its scale.

$(TYPEDFIELDS)
"""
struct Combinatorial{S <: Union{Integer, NamedTuple}} <: AbstractStudy
    "Number of values of every input with limits, or of each one named."
    steps::S
    "Whether the nominal value is added where it is none of the evenly spaced values."
    nominal::Bool
end

"""
$(TYPEDSIGNATURES)

Build the study with `steps` values of every input with limits.

# Keywords

- `nominal`: add the nominal value of an input where it is none of its evenly spaced values.
  Default: `true`.
"""
Combinatorial(steps::Integer; nominal::Bool = true) = Combinatorial(steps, nominal)

"""
$(TYPEDSIGNATURES)

Build the study with one keyword per input that takes evenly spaced values, such as
`Combinatorial(t = 5, rho = 9)`. The other inputs with limits keep their nominal value.

# Keywords

- `nominal`: add the nominal value of an input where it is none of its evenly spaced values.
  Default: `true`.
"""
function Combinatorial(; nominal::Bool = true, steps...)
    return Combinatorial(values(steps), nominal)
end

"""
$(TYPEDSIGNATURES)

Return each combination of the values of the inputs. The array has one axis per list and per
input with evenly spaced values, in the order of the inputs.

# Errors

- Throws `ArgumentError` when the study gives a number of values to a list, or to a name that
  is not in `space`.
"""
function points(space::Gridspace, study::Combinatorial)
    quantities = keys(bounded(space))
    steps = study.steps isa Integer ?
            NamedTuple{quantities}(map(_ -> study.steps, quantities)) : study.steps
    for name in keys(steps)
        name in quantities && continue
        throw(ArgumentError("the study gives a number of values to `$name`, which is not one " *
                            "of the inputs with limits: $quantities"))
    end
    axes = map(space.grids) do (; names, values)
        values isa Vector && return values
        # An array without dimensions has no axis in the product.
        haskey(steps, only(names)) || return fill(NamedTuple{names}((values.nominal,)))
        spaced = levels(values, steps[only(names)], study.nominal)
        return map(value -> NamedTuple{names}((value,)), spaced)
    end
    return [merge((;), point...) for point in Iterators.product(axes...)]
end

# The evenly spaced values of a quantity between its limits. The nominal value replaces the one
# that differs from it by rounding, because the results at the nominal value are those of the
# problem without limits.
function levels(quantity::Bounded, n::Integer, nominal::Bool)
    (; lower, upper, scale) = quantity
    spaced = collect(scale === :linear ? range(lower, upper; length = n) :
                     logrange(lower, upper; length = n))
    k = findfirst(≈(quantity.nominal), spaced)
    isnothing(k) || (spaced[k] = quantity.nominal)
    return nominal && isnothing(k) ? sort!(push!(spaced, quantity.nominal)) : spaced
end
