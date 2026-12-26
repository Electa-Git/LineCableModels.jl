"""
    LineCableModels.Engine.Modes

Continue the modes of a line from one frequency to the next. The call
`formula(A, predicted, s)` of a formula returns the eigenpairs of the matrix
``\\mathbf A = \\mathbf Y \\mathbf Z`` of a frequency in the order of the eigenpairs
`predicted`, those of the last accepted point of each mode, so that the index of each mode is
the same through the scan. At the first frequency, `formula(A, basis)` returns the
eigenpairs from which the modes are continued. They are those on the columns of `basis`, or,
where it has no column, those of `A` in the order of the modulus of their eigenvalue. The
eigenpairs `predicted` are a `LinearAlgebra.Eigen`, and `s` is the complex frequency \\[1/s\\]. The
equations of the formula `:id` and its callables are documented in the docstring of
`Formula(Val(:id))`.

Where the earth formulas depend on ``\\Gamma`` and none is prescribed, the loop of the modes
solves the modal equation for the ``\\Gamma`` of each mode. The formula then orders the
eigenpairs of ``\\mathbf Y \\mathbf Z`` at ``\\Gamma_x = 0``, from which the search of each mode
starts. With `:fan2009`, eigenpairs are matched by their vectors, and the formula applies in both cases.
With the other formulas, eigenvalues are continued, and `validate` throws for them where the
modal equation is solved. Where no earth formula depends on ``\\Gamma``, the modes are the
eigenpairs of ``\\mathbf Y \\mathbf Z``, and the four formulas apply.
"""
module Modes

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions
using ..Engine: AbstractFormula, ε₀, μ₀
using LinearAlgebra: Diagonal, Eigen, I, diag, eigen, issuccess, lu, norm, opnorm, pinv, svd

export Formula, FORMULAS

"Identifiers of the formulas of the modes."
const FORMULAS = (:chrysochos2014, :fan2009, :vieira2026, :wedepohl1996)

"""
$(TYPEDEF)

A formula of the modes, its identifier the type parameter `ID`.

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

# Where the earth formulas depend on Γ and prescribe none, each mode's step! takes its eigenpair of Y Z at
# Γx = 0 from this formula. Across a sparse step, a formula that continues eigenvalues can give
# two modes parallel vectors. The formula :fan2009 matches the vectors.
function validate(formula::Formula{ID}, ::Tuple{}) where {ID}
    throw(DomainError(formula,
        "the formula :$ID continues eigenvalues of Y Z; " *
        "with no Γ prescribed, the modes take :fan2009"))
end

# At the first frequency none is predicted. The eigenpairs are those on the columns of
# `basis`, the vectors of a transposed line. Where it has none, they are those of `eigen`, in
# the order of the modulus of their eigenvalue.
function (::Formula)(A, basis::AbstractMatrix)
    isempty(basis) || return Eigen(diag(transpose(basis) * A * basis), complex(basis))
    E = eigen(A)
    order = sortperm(E.values; by = abs)
    return Eigen(E.values[order], E.vectors[:, order])
end

include("chrysochos2014.jl")
include("fan2009.jl")
include("vieira2026.jl")
include("wedepohl1996.jl")

end
