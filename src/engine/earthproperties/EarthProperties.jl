"""
    LineCableModels.Engine.EarthProperties

Compute the resistivity, relative permittivity and relative permeability of the earth
layers.

A constitutive relation of the soil, in the slot `earth_properties`, expresses the
resistivity ``\\rho(f)`` \\[Ω·m\\] and the relative permittivity ``\\varepsilon_r(f)``
\\[dimensionless\\] of one earth layer at the frequency ``f`` \\[Hz\\]. They depend on the
resistivity ``\\rho_\\mathrm{low}`` \\[Ω·m\\] of the layer and its conductivity
``\\sigma_\\mathrm{low} = 1 / \\rho_\\mathrm{low}`` \\[S/m\\], and
``\\rho(f) = 1 / \\sigma(f)`` unless the relation defines it otherwise. A relation takes the
electrical properties of the layer, an [`Electric`](@ref), and returns them with this
resistivity and this relative permittivity. The returned loss tangent is zero, because
``\\sigma(f)`` contains the polarization loss. The relation `:constant` leaves that loss out.
The constant ``\\varepsilon_0`` is [`ε₀`](@ref).
The layers that a relation describes are reduced to one medium by a model of
[`EquivalentEarth`](@ref LineCableModels.Engine.EquivalentEarth).

The equations of the formula `:id` and its callables are documented in the docstring of
`Formula(Val(:id))`.
"""
module EarthProperties

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults
using ...Commons: FormulationOptions
using ..Engine: AbstractFormula, ε₀
import ..Engine: domain
using ...Materials: Electric
using IntervalSets: (..), Interval, OpenInterval

export Formula, FORMULAS

"Identifiers of the earth-properties formulas."
const FORMULAS = (
    :constant, :lossy, :alipio2014, :cigre2019, :datsios2019, :longmire1975,
    :messier1985, :portela1999, :scott1967, :visacro1987, :visacro2012)

"""
$(TYPEDEF)

Represent a relation for the frequency-dependent properties of an earth layer. Its options
form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula identifier.
Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractFormula{ID}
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

include("constant.jl")
include("lossy.jl")
include("alipio2014.jl")
include("cigre2019.jl")
include("datsios2019.jl")
include("longmire1975.jl")
include("messier1985.jl")
include("portela1999.jl")
include("scott1967.jl")
include("visacro1987.jl")
include("visacro2012.jl")

end
