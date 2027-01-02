"""
$(TYPEDSIGNATURES)

Factor the square matrix `A` in place into ``P A = L U``. ``L`` is unit lower triangular and
``U`` upper triangular. ``P`` holds the row interchanges that move the largest entry of each
column to the diagonal. For a BLAS element type, LAPACK's `getrf!` writes the interchanges
into the first `size(A, 1)` entries of `pivots`, and the factorization does not allocate.
For any other element type, the factorization is Julia's generic LU of `lu!`, which allocates
its own interchanges.

# Arguments

- `A`: square matrix, overwritten by its factors.
- `pivots`: destination of the row interchanges, an integer vector of at least `size(A, 1)`
  entries.

# Returns

- The `LU` factorization, its factors in `A`.

# Errors

- Throws `SingularException` for an exactly singular matrix, as `lu!` does.
"""
function factorize!(
        A::StridedMatrix{T}, pivots::AbstractVector{BlasInt}) where {T <: BlasFloat}
    ipiv = view(pivots, 1:checksquare(A))
    _, _, info = LAPACK.getrf!(A, ipiv)
    info > 0 && throw(SingularException(info))
    return LU{T, typeof(A), typeof(ipiv)}(A, ipiv, info)
end

factorize!(A::AbstractMatrix, ::AbstractVector{BlasInt}) = lu!(A)

"""
$(TYPEDEF)

The Kron reduction of a matrix of impedances or potential coefficients: the rows that it
keeps, the rows that it eliminates, and the arrays in which [`evaluate!`](@ref) computes it.
The voltage of an eliminated row is zero. A [`BundleReduction`](@ref) eliminates by it the
rows of a bundle but the first.

`KronReduction{T}(kept, eliminated)` allocates the arrays.

$(TYPEDFIELDS)
"""
struct KronReduction{T <: Real}
    "Rows to keep, in result order."
    kept::Vector{Int}
    "Rows to eliminate."
    eliminated::Vector{Int}
    """
    The matrix with its kept rows and columns first and the eliminated ones after them. An
    evaluation writes its result over the kept block \\[Ω/m or m/F\\].
    """
    matrix::Matrix{Complex{T}}
    "Row interchanges of the LU decomposition of the eliminated block."
    pivots::Vector{BlasInt}
end

function KronReduction{T}(kept::Vector{Int}, eliminated::Vector{Int}) where {T <: Real}
    n = length(kept) + length(eliminated)
    return KronReduction{T}(kept, eliminated, Matrix{Complex{T}}(undef, n, n),
        Vector{BlasInt}(undef, length(eliminated)))
end

"""
$(TYPEDEF)

The reduction of the conductors of each bundle to one. The conductors of a bundle are at one
voltage, and the current of the bundle is the sum of their currents. The row of the first
conductor of a bundle becomes the row of the bundle. The voltages of the others less that of
the first are zero, and a [`KronReduction`](@ref) eliminates their rows.

`BundleReduction{T}(connection, label)` bundles the conductors of each connection index. The
bundles are in the order in which `connection` first has their indices.

$(TYPEDFIELDS)
"""
struct BundleReduction{T <: Real}
    "Rows of each bundle. A conductor that shares its voltage with no other is a bundle of one."
    bundles::Vector{Vector{Int}}
    "Label of each bundle: those of its conductors, joined by `+`."
    terminals::Vector{String}
    "Elimination of every row of a bundle but the first."
    kron::KronReduction{T}
end

function BundleReduction{T}(
        connection::Vector{Int}, label::Vector{String}) where {T <: Real}
    bundles = [findall(==(k), connection) for k in unique(connection)]
    return BundleReduction{T}(bundles, [join(label[rows], "+") for rows in bundles],
        KronReduction{T}(first.(bundles), Int[i for rows in bundles for i in rows[2:end]]))
end

"""
$(TYPEDSIGNATURES)

Write the Kron reduction of `M` into the matrix of the `reduction`, the Schur complement of
the block of the eliminated rows and columns:

```math
M_{\\mathrm{r}} = M_{kk} - M_{ke} M_{ee}^{-1} M_{ek},
```

where ``k`` indexes the kept rows and columns and ``e`` the eliminated ones, each in the
order of the reduction. The product ``M_{ee}^{-1} M_{ek}`` is computed from the LU
decomposition of ``M_{ee}`` by [`factorize!`](@ref). Without an eliminated row,
``M_{\\mathrm{r}} = M_{kk}``.

# Arguments

- `reduction`: the rows and the arrays of the reduction.
- `M`: square matrix of impedances \\[Ω/m\\] or potential coefficients \\[m/F\\], one row
  per conductor.

# Returns

- ``M_{\\mathrm{r}}``, in the unit of `M`. It is a view of the matrix of the `reduction`,
  which the next evaluation overwrites.
"""
function evaluate!(reduction::KronReduction, M::AbstractMatrix)
    (; kept, eliminated, matrix, pivots) = reduction
    rows = Iterators.flatten((kept, eliminated))
    for (j, column) in enumerate(rows), (i, row) in enumerate(rows)

        matrix[i, j] = M[row, column]
    end
    k = eachindex(kept)
    e = length(kept) .+ eachindex(eliminated)
    M_kk, M_ke = view(matrix, k, k), view(matrix, k, e)
    M_ek, M_ee = view(matrix, e, k), view(matrix, e, e)
    isempty(eliminated) && return M_kk
    ldiv!(factorize!(M_ee, pivots), M_ek)
    return mul!(M_kk, M_ke, M_ek, -true, true)
end

"""
$(TYPEDSIGNATURES)

Reduce the conductors of each bundle of `M` to one. For each row ``j`` of a bundle after its
first row ``i``, the change of basis is

```math
M' = T M T^{\\mathsf{T}}, \\qquad T = I - \\sum_{(i, j)} e_j e_i^{\\mathsf{T}},
```

where ``e_i`` is the unit vector of row ``i``. Column ``i`` is subtracted from column ``j``,
then row ``i`` from row ``j``. Row ``j`` then holds the voltage of ``j`` less that of ``i``,
which is zero, and the [`KronReduction`](@ref) of the `reduction` eliminates it.

# Arguments

- `reduction`: the rows of the bundles and the elimination of the merged ones.
- `M`: square matrix of impedances \\[Ω/m\\] or potential coefficients \\[m/F\\], one row
  per conductor. It holds ``M'`` on return.

# Returns

- The matrix with one row per bundle, in the unit of `M`. It is a view of the matrix of the
  elimination, which the next evaluation overwrites.
"""
function evaluate!(reduction::BundleReduction, M::AbstractMatrix)
    (; bundles, kron) = reduction
    for rows in bundles, j in Iterators.drop(rows, 1)

        view(M, :, j) .-= view(M, :, first(rows))
    end
    for rows in bundles, j in Iterators.drop(rows, 1)

        view(M, j, :) .-= view(M, first(rows), :)
    end
    return evaluate!(kron, M)
end

"""
$(TYPEDSIGNATURES)

Allocate the bundle reduction of a computation and the arrays of the inversions after it. With
`m` the number of bundles, `M_r` has `m` rows and columns, `identity` is the identity matrix
of order `m`, each of `Complex{T}`, and the integer vector `pivots` has `m` entries.

# Arguments

- `T`: real number type of the computation.
- `system`: cable system, whose terminals have the conductor index and the label of each
  conductor.

# Returns

- A named tuple of `bundle`, a [`BundleReduction`](@ref), `M_r`, `identity` and `pivots`.
"""
function initialize_buffers(::Type{T}, system::CableSystem) where {T <: Real}
    bundle = BundleReduction{T}([row.connection for row in system.terminals],
        [row.label for row in system.terminals])
    m = length(bundle.bundles)
    return (; bundle, M_r = Matrix{Complex{T}}(undef, m, m),
        identity = Matrix{Complex{T}}(I, m, m), pivots = Vector{BlasInt}(undef, m))
end
