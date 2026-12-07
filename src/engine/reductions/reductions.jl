"""
$(TYPEDSIGNATURES)

Return the plan of the bundle and Kron reductions of a system under the formulation's
options. The plan contains the conductor indices of the reductions and the labels of the
conductors and of the kept rows. The rows of the reduced matrices start with the first
conductor of each conductor index `k ≥ 1`, in the order of the system. The other conductors
of each index follow, and the conductors of index zero come last. With `bundle`, the
reductions merge each of the other conductors into the first of its index and remove its
row. With `kron`, they remove the rows of index zero.

# Arguments

- `system`: cable designs, placements, and conductor connections.
- `options`: formulation options that select the bundle and Kron reductions.

# Returns

- `label`: label of each conductor, `cable:<i>:<terminal>`.
- `bundles`: conductor pairs `(first, other)` to merge, empty when `bundle` is false.
- `kept`: conductor indices to keep, in result order.
- `eliminated`: conductor indices to remove.
- `terminals`: labels of the kept rows, with a bundle's conductor labels joined by `+`.
"""
function reductions(system::CableSystem, options::FormulationOptions)
    connection = [row.connection for row in system.terminals]
    label = ["cable:$(row.cable):$(system.designs[row.cable].terminals[row.terminal].name)"
             for row in system.terminals]
    firsts = [i
              for i in eachindex(connection)
              if connection[i] > 0 && connection[i] ∉ view(connection, 1:(i - 1))]
    others = [i
              for j in firsts
              for i in eachindex(connection)
              if i > j && connection[i] == connection[j]]
    grounded = [i for i in eachindex(connection) if iszero(connection[i])]
    permutation = [firsts; others; grounded]
    merged = length(firsts) .+ eachindex(others)
    zeroed = (length(firsts) + length(others)) .+ eachindex(grounded)
    bundles = [(k, row)
               for (row, i) in zip(merged, others)
               for k in eachindex(firsts) if connection[firsts[k]] == connection[i]]
    eliminated = [options.bundle ? merged : Int[]; options.kron ? zeroed : Int[]]
    kept = setdiff(eachindex(permutation), eliminated)
    terminals = [options.bundle && connection[i] > 0 ?
                 join(label[connection .== connection[i]], "+") : label[i]
                 for i in permutation[kept]]
    bundles = [(permutation[first], permutation[other]) for (first, other) in bundles]
    kept = permutation[kept]
    eliminated = permutation[eliminated]
    return (; label, bundles = options.bundle ? bundles : Tuple{Int, Int}[], kept,
        eliminated, terminals)
end

"""
$(TYPEDSIGNATURES)

Merge each other conductor of a bundle into the first conductor of its index, in the rows
and columns of `matrix`. The conductors of a bundle are at one voltage, and the current of
the bundle is the sum of their currents. For the pairs ``(i, j)`` of `pairs`, with ``i`` the
first conductor of a bundle and ``j`` another one, the change of basis is

```math
M' = T M T^{\\mathsf{T}}, \\qquad T = I - \\sum_{(i, j)} e_j e_i^{\\mathsf{T}},
```

where ``e_i`` is the unit vector of row ``i``. Column ``i`` is subtracted from column ``j``,
then row ``i`` from row ``j``. Row ``j`` then holds the voltage of ``j`` less that of ``i``,
zero inside a bundle. The merge is completed by the Kron elimination of ``j`` by
[`eliminate!`](@ref).

# Arguments

- `matrix`: square matrix of impedances \\[Ω/m\\] or potential coefficients \\[m/F\\], one
  row per conductor.
- `pairs`: the rows `(first, other)` of each conductor merged in a bundle into the first
  conductor of its index.

# Returns

- `matrix`, with transformed columns and rows, in its original unit \\[Ω/m or m/F\\].
"""
function bundle!(matrix::AbstractMatrix, pairs::AbstractVector{Tuple{Int, Int}})
    for (first, other) in pairs
        for row in axes(matrix, 1)
            matrix[row, other] -= matrix[row, first]
        end
    end
    for (first, other) in pairs
        for column in axes(matrix, 2)
            matrix[other, column] -= matrix[first, column]
        end
    end
    return matrix
end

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
$(TYPEDSIGNATURES)

Write into `M_r` the Kron elimination of `M`, the Schur complement of the block of
eliminated rows and columns, retained on the kept rows and columns:

```math
M_{\\mathrm{r}} = M_{kk} - M_{ke} M_{ee}^{-1} M_{ek},
```

where ``k`` indexes the kept rows and columns in the order of `kept`, and ``e`` the
eliminated ones in the order of `eliminated`. An eliminated conductor is at zero voltage:
grounded, or merged into a bundle by [`bundle!`](@ref). The product ``M_{ee}^{-1} M_{ek}``
is computed from the LU decomposition of ``M_{ee}`` by [`factorize!`](@ref). Without an
eliminated row, ``M_{\\mathrm{r}} = M_{kk}``.

# Arguments

- `M_r`: destination of ``M_{kk}``, with `length(kept)` rows and columns. It holds
  ``M_{\\mathrm{r}}`` on return \\[Ω/m or m/F\\].
- `M`: square matrix of impedances \\[Ω/m\\] or potential coefficients \\[m/F\\], one row
  per conductor.
- `kept`: rows of `M` that the elimination keeps.
- `eliminated`: rows of `M` that the elimination removes.
- `M_ee`: destination of ``M_{ee}`` \\[Ω/m or m/F\\], a square matrix with
  `length(eliminated)` rows. It holds its LU factors on return.
- `M_ke`: destination of ``M_{ke}`` \\[Ω/m or m/F\\], with `length(kept)` rows and
  `length(eliminated)` columns.
- `M_ek`: destination of ``M_{ek}`` \\[Ω/m or m/F\\], with `length(eliminated)` rows and
  `length(kept)` columns. It holds ``M_{ee}^{-1} M_{ek}`` \\[dimensionless\\] on return.
- `pivots`: destination of the row interchanges of the LU decomposition, an integer vector
  of at least `length(eliminated)` entries.

# Returns

- `M_r`, in the unit of `M` \\[Ω/m or m/F\\].
"""
function eliminate!(
        M_r::AbstractMatrix{Complex{T}}, M::AbstractMatrix{Complex{T}},
        kept::AbstractVector{Int}, eliminated::AbstractVector{Int},
        M_ee::AbstractMatrix{Complex{T}}, M_ke::AbstractMatrix{Complex{T}},
        M_ek::AbstractMatrix{Complex{T}}, pivots::AbstractVector{BlasInt}) where {T <: Real}
    for column in eachindex(kept), row in eachindex(kept)

        M_r[row, column] = M[kept[row], kept[column]]
    end
    isempty(eliminated) && return M_r
    for column in eachindex(eliminated), row in eachindex(eliminated)

        M_ee[row, column] = M[eliminated[row], eliminated[column]]
    end
    for column in eachindex(eliminated), row in eachindex(kept)

        M_ke[row, column] = M[kept[row], eliminated[column]]
    end
    for column in eachindex(kept), row in eachindex(eliminated)

        M_ek[row, column] = M[eliminated[row], kept[column]]
    end
    ldiv!(factorize!(M_ee, pivots), M_ek)
    return mul!(M_r, M_ke, M_ek, -one(Complex{T}), one(Complex{T}))
end

"""
$(TYPEDSIGNATURES)

Allocate the arrays of the reductions of a computation: the Kron elimination by
[`eliminate!`](@ref) and the inversion of the reduced potential coefficients after it. With
`m = length(kept)` and `e = length(eliminated)`, `M_r` has `m` rows and columns, `M_ee`
`e`, `M_ke` `m` rows and `e` columns, `M_ek` `e` rows and `m` columns, and
`identity` is the identity matrix of order `m`, each of `Complex{T}`. The integer vector
`pivots` of `max(m, e)` entries is used by the LU decompositions of a frequency, one after
the other.

# Arguments

- `eliminate!`: the reduction whose arrays these are.
- `T`: real number type of the computation.
- `kept`: conductors that the reductions keep.
- `eliminated`: conductors that the Kron elimination removes.

# Returns

- A named tuple of `M_r`, `M_ee`, `M_ke`, `M_ek`, `identity` and `pivots`.
"""
function initialize_buffers(::typeof(eliminate!), ::Type{T}, kept::AbstractVector{Int},
        eliminated::AbstractVector{Int}) where {T <: Real}
    m = length(kept)
    e = length(eliminated)
    return (M_r = Matrix{Complex{T}}(undef, m, m),
        M_ee = Matrix{Complex{T}}(undef, e, e),
        M_ke = Matrix{Complex{T}}(undef, m, e),
        M_ek = Matrix{Complex{T}}(undef, e, m),
        identity = Matrix{Complex{T}}(I, m, m),
        pivots = Vector{BlasInt}(undef, max(m, e)))
end

"""
$(TYPEDSIGNATURES)

Replace `matrix` by its ideal transposition, the mean over the ``n`` cyclic permutations of
its rows and columns:

```math
\\bar{M}_{ij} = \\frac{1}{n} \\sum_{k = 0}^{n - 1} M_{i + k, j + k},
```

with the indices taken cyclically, modulo ``n``. The entries of each cyclic diagonal, the
entries ``(i, j)`` of one value of ``j - i`` modulo ``n``, are replaced by their mean, so the
result is a circulant matrix.

# Arguments

- `matrix`: square matrix of impedances \\[Ω/m\\] or admittances \\[S/m\\], one row per
  conductor.

# Returns

- `matrix`, with circulant entries in its original unit \\[Ω/m or S/m\\].

# Errors

- Throws `DimensionMismatch` when `matrix` is not square.
"""
function transposition!(matrix::AbstractMatrix)
    n = checksquare(matrix)
    for offset in 0:(n - 1)
        total = zero(eltype(matrix))
        for row in 1:n
            total += matrix[row, 1 + mod(row - 1 + offset, n)]
        end
        for row in 1:n
            matrix[row, 1 + mod(row - 1 + offset, n)] = total / n
        end
    end
    return matrix
end
