"""
    LineCableModels.Engine.Modes

Continue the modes of a line from one frequency to the next. A formula takes the matrix
``\\mathbf A = \\mathbf Y \\mathbf Z`` of a frequency and the eigenpairs that the modal solve
predicts there. It returns the eigenpairs of ``\\mathbf A`` in the order of the predicted
ones, so that the index of each mode is the same through the scan. The call is
`formula(A, predicted, s)`, with `predicted` a `LinearAlgebra.Eigen` and `s` the complex
frequency \\[1/s\\]. The docstring of `Formula(::Val{:id})` gives the equations of the
formula `:id`.

Where the earth formulas prescribe no ``\\Gamma``, the loop of the modes solves the
``\\Gamma`` of each mode. A search then passes the modal matrix and the predicted vectors to
the formula, with zeros for the predicted eigenvalues. `:fan2009` matches eigenpairs by their
vectors and applies in both cases. The other formulas continue eigenvalues, and `validate`
refuses them where the earth formulas prescribe no ``\\Gamma``.
"""
module Modes

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: AbstractFormulation, FormulationOptions
using ..Engine: ε₀, μ₀
using LinearAlgebra: Diagonal, Eigen, I, diag, eigen, issuccess, lu, norm, opnorm, pinv, svd

export Formula, FORMULAS

"Identifiers of the formulas of the modes."
const FORMULAS = (:chrysochos2014, :fan2009, :vieira2026, :wedepohl1996)

"""
$(TYPEDEF)

A formula of the modes, its identifier the type parameter `ID`.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractFormulation
    "Options of the formula."
    options::O
    function Formula{ID}(options::O) where {ID, O <: FormulationOptions{Formula{ID}}}
        return new{ID, O}(options)
    end
end

"""
$(TYPEDSIGNATURES)

Build the formula of the modes named by `ID` with its declared defaults and supplied
options.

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
    throw(ArgumentError("unknown formula of the modes :$ID; the formulas are $FORMULAS"))
end

# Where the earth formulas prescribe no Γ, a search of the loop gives the formula zeros for
# the predicted eigenvalues. A formula that continues eigenvalues starts from them.
function validate(formula::Formula{ID}, ::Tuple{}) where {ID}
    throw(DomainError(formula,
        "the formula :$ID continues eigenvalues of Y Z; " *
        "with no Γ prescribed, the modes take :fan2009"))
end

include("chrysochos2014.jl")
include("fan2009.jl")
include("vieira2026.jl")
include("wedepohl1996.jl")

end
