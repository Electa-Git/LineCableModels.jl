"""
    LineCableModels.Engine.InsulationImpedance

Compute the magnetic series-impedance term across an annular dielectric.

# Formulas

## `Formula{:ametani1980}`

Magnetic term of the series impedance across an annular dielectric layer, from the field
between its radii [Ametani1980, Ametani2015b](@cite):

```math
z = \\frac{\\hat{z}}{2 \\pi} \\ln \\frac{r_\\mathrm{ex}}{r_\\mathrm{in}},
```

where ``\\hat{z}`` is the impedivity of the layer \\[Ω/m\\], and ``r_\\mathrm{in}`` and
``r_\\mathrm{ex}`` are its inner and outer radii \\[m\\]. The calculation returns zero at
``r_\\mathrm{in} = 0`` and evaluates the expression otherwise. At ``r_\\mathrm{in} = r_\\mathrm{ex}``, the expression has value zero.

### Callable

`formula(r_in, r_ex, ẑ)` returns ``z`` \\[Ω/m\\].

- `r_in`: inner radius \\[m\\].
- `r_ex`: outer radius, in \\[m\\].
- `ẑ`: impedivity of the layer \\[Ω/m\\].

Above order 0, the layer is a loaded line at each order `n`, the form that every formula of the
family takes from `AbstractInsulationImpedance`. The option `order`, default 0, is the
highest harmonic order of the field around each member of an interior for the impedances.
"""
module InsulationImpedance

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions
using ..Engine: AbstractInsulationImpedance

export Formula, FORMULAS

"Identifiers of the insulation-impedance formulas."
const FORMULAS = (:ametani1980,)

"""
$(TYPEDEF)

Represent a magnetic series-impedance formula for an annular dielectric.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractInsulationImpedance
    "Options of the formula."
    options::O
    function Formula{ID}(options::O) where {ID, O <: FormulationOptions{Formula{ID}}}
        return new{ID, O}(options)
    end
end

"""
$(TYPEDSIGNATURES)

Build the formula named by `ID` with its declared defaults and supplied options.

# Arguments

- `Val{ID}`: formula identifier from [`FORMULAS`](@ref).

# Keywords

- `kw...`: options declared by [`defaults`](@ref) for `Formula{ID}`.

# Returns

- A [`Formula`](@ref) with a typed option record.

# Errors

- Throws `ArgumentError` for an unknown identifier or option.
"""
Formula(::Val{ID}; kw...) where {ID} = Formula{ID}(FormulationOptions(Formula{ID}; kw...))

# An identifier without a formula has no defaults.
function defaults(::Type{Formula{ID}}) where {ID}
    throw(ArgumentError(
        "unknown insulation-impedance formula :$ID; the formulas are $FORMULAS"))
end

include("ametani1980.jl")

end
