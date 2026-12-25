"""
    Formula(Val(:fan2009))

Eigenpairs of ``\\mathbf A``, matched to the predicted ones by their vectors and their
eigenvalues [Fan2009](@cite).

The matrix ``\\mathbf A`` is ``\\mathbf Y \\mathbf Z``. The eigenpairs are those of
`eigen(A)`, each vector of unit norm.
The pairs are matched by the Hungarian algorithm, which minimizes the sum over the pairs of

```math
1 - \\left| \\hat{\\mathbf p}^\\mathsf{H} \\hat{\\mathbf v} \\right|
    + 0.3 \\, \\frac{|\\lambda - \\lambda_p|}{\\max(|\\lambda_p|, |\\lambda|)},
```

where

- ``\\hat{\\mathbf p}`` and ``\\hat{\\mathbf v}`` are the predicted and the computed vectors
  of unit norm,
- ``\\lambda`` is the computed eigenvalue, and
- ``\\lambda_p`` is the predicted eigenvalue.

The trend of the eigenvalues is given by the predictor of the modal solve.

# Evaluation

Eigenvalues closer than ``10^{-10}`` of the largest modulus are grouped. The vectors
``\\mathbf V`` of a group are rotated by the unitary Procrustes rotation

```math
\\mathbf R = \\mathbf U \\mathbf W^\\mathsf{H}, \\qquad
\\mathbf V^\\mathsf{H} \\mathbf P = \\mathbf U \\boldsymbol\\Sigma \\mathbf W^\\mathsf{H},
```

where ``\\mathbf P`` are the predicted vectors of the group and the second equation is the
singular-value decomposition. The rotation is applied where every rotated pair satisfies

```math
\\lVert \\mathbf A \\mathbf v - \\lambda \\mathbf v \\rVert_\\infty \\le 10^{-6}
    \\lVert \\mathbf A \\rVert_\\infty \\lVert \\mathbf v \\rVert_\\infty.
```

# Callables

`formula(A, predicted, s)` returns the eigenpairs of `A` as a `LinearAlgebra.Eigen`, in the
order of the eigenpairs `predicted`, with `s` the complex frequency \\[1/s\\].
"""
Formula(::Val{:fan2009})

defaults(::Type{Formula{:fan2009}}) = (;)

# `:fan2009` is accepted where the earth formulas prescribe no Γ, because it matches the
# eigenvectors. The other formulas continue eigenvalues, which can give two modes parallel
# vectors, and `validate` throws for them.
validate(formula::Formula{:fan2009}, ::Tuple{}) = formula

function (::Formula{:fan2009})(A, predicted::Eigen, s)
    n = size(A, 1)
    R = real(eltype(A))
    E = eigen(A)
    V = E.vectors ./ transpose(norm.(eachcol(E.vectors)))
    P = predicted.vectors ./ transpose(norm.(eachcol(predicted.vectors)))
    λp = predicted.values
    cost = [1 - abs(P[:, p]' * V[:, c]) +
            R(0.3) * abs(E.values[c] - λp[p]) / max(abs(λp[p]), abs(E.values[c]), eps(R))
            for p in 1:n, c in 1:n]
    # The Hungarian algorithm, in O(n³): `matching[c + 1]` is the row of the column c.
    u, v = zeros(R, n + 1), zeros(R, n + 1)
    matching, way = zeros(Int, n + 1), zeros(Int, n + 1)
    for row in 1:n
        matching[1] = row
        minimums = fill(R(Inf), n + 1)
        used = falses(n + 1)
        column = 1
        while true
            used[column] = true
            matched = matching[column]
            Δ, next = R(Inf), 0
            for c in 2:(n + 1)
                used[c] && continue
                reduced = cost[matched, c - 1] - u[matched + 1] - v[c]
                reduced < minimums[c] && (minimums[c] = reduced; way[c] = column)
                minimums[c] < Δ && (Δ = minimums[c]; next = c)
            end
            for c in 1:(n + 1)
                if used[c]
                    u[matching[c] + 1] += Δ
                    v[c] -= Δ
                elseif c > 1
                    minimums[c] -= Δ
                end
            end
            column = next
            iszero(matching[column]) && break
        end
        while column != 1
            previous = way[column]
            matching[column] = matching[previous]
            column = previous
        end
    end
    match = zeros(Int, n)
    for c in 1:n
        match[matching[c + 1]] = c
    end
    # The eigenvalues of a Hermitian `A` come real from `eigen`, and the pairs are complex.
    values = complex(E.values[match])
    vectors = V[:, match]
    # The groups of coalescent eigenvalues, as connected components.
    rotated = copy(vectors)
    scale = max(maximum(abs, values), eps(R))
    seen = falses(n)
    for seed in 1:n
        seen[seed] && continue
        group = [seed]
        seen[seed] = true
        for a in group, b in 1:n

            !seen[b] && abs(values[a] - values[b]) <= 1e-10 * scale &&
                (seen[b] = true; push!(group, b))
        end
        length(group) > 1 || continue
        F = svd(rotated[:, group]' * P[:, group])
        rotated[:, group] = rotated[:, group] * (F.U * F.Vt)
    end
    limit = max(1e-6, sqrt(eps(R))) * opnorm(A, Inf)
    valid = all(
        j -> norm(A * rotated[:, j] .- values[j] .* rotated[:, j], Inf) <=
             limit * norm(rotated[:, j], Inf),
        1:n)
    return Eigen(values, valid ? rotated : vectors)
end
