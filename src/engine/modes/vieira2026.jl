"""
    Formula(Val(:vieira2026))

Continuation of each eigenpair of ``\\mathbf A = \\mathbf Y \\mathbf Z`` by complex
Levenberg–Marquardt steps, on the condition of Chrysochos and coauthors
[Chrysochos2014](@cite).

The steps are those of the function `eig_levenberg_marquardt` of P. H. N. Vieira,
*Parametric Eigenvalues and Vectors of Transmission Lines*,
<https://github.com/pedrohnv/Parametric-Eigenvalues-and-Vectors-of-Transmission-Lines>. Each
pair ``(\\mathbf t, \\lambda)`` is a zero of the residual ``\\mathbf r``, with the Jacobian
``\\mathbf J``:

```math
\\mathbf r(\\mathbf t, \\lambda) =
\\begin{bmatrix} (\\mathbf S - \\lambda \\mathbf I) \\, \\mathbf t \\\\
\\mathbf t^\\mathsf{T} \\mathbf t - 1 \\end{bmatrix}, \\qquad
\\mathbf J =
\\begin{bmatrix} \\mathbf S - \\lambda \\mathbf I & -\\mathbf t \\\\
2 \\mathbf t^\\mathsf{T} & 0 \\end{bmatrix}, \\qquad
\\mathbf S = \\mathbf A / \\gamma_0^2 - \\mathbf I, \\qquad
\\gamma_0^2 = s^2 \\mu_0 \\varepsilon_0,
```

where

- ``\\mathbf t`` is the eigenvector,
- ``\\lambda`` is the eigenvalue of ``\\mathbf S`` \\[dimensionless\\], and
- ``s`` is the complex frequency \\[1/s\\].

The eigenvalue of ``\\mathbf A`` is ``\\gamma_0^2 (1 + \\lambda)``.

# Evaluation

From the predicted pair, each step ``\\boldsymbol\\delta`` is the minimum-norm least-squares
solution of

```math
\\begin{bmatrix} \\mathbf J \\\\ \\sqrt{\\mu} \\, \\mathbf D \\end{bmatrix}
    \\boldsymbol\\delta
    = \\begin{bmatrix} -\\mathbf r \\\\ 0 \\end{bmatrix}
```

by the singular-value decomposition, where ``\\mathbf D`` contains the column norms of
``\\mathbf J`` and ``\\mu`` is the damping. The damping, 0 at first, rises to ``10^{-6}``
and then tenfold while a step does not lower ``\\lVert \\mathbf r \\rVert^2``. After a step
that lowers it, it falls tenfold, to 0 below ``10^{-6}``. At most 100 steps are taken, until
``\\lVert \\mathbf r \\rVert < 10^{-13}``.

Each pair is then assigned its nearest eigenvalue of ``\\mathbf S``, the nearest first,
where every pair lies within ``10^{-5} \\max(1, \\max |\\lambda(\\mathbf S)|)`` of its
eigenvalue. The eigenvalues of ``\\mathbf S`` closer than
``10^{-3} \\max(|1 + \\lambda|, 10^{-3})`` are grouped in clusters. The eigenvectors of a
cluster are assigned to its pairs by the largest coefficients of those eigenvectors on the
predicted vectors of the pairs.

# Callables

`formula(A, predicted, s)` returns the eigenpairs of `A` as a `LinearAlgebra.Eigen`, in the
order of the eigenpairs `predicted`, with `s` the complex frequency \\[1/s\\].
"""
Formula(::Val{:vieira2026})

defaults(::Type{Formula{:vieira2026}}) = (;)

function (::Formula{:vieira2026})(A, predicted::Eigen, s)
    n = size(A, 1)
    R = real(eltype(A))
    γ₀² = s^2 * μ₀ * ε₀
    S = A ./ γ₀² - I
    values = predicted.values ./ γ₀² .- 1
    vectors = similar(predicted.vectors)
    for j in 1:n
        t = predicted.vectors[:, j] ./
            sqrt(transpose(predicted.vectors[:, j]) * predicted.vectors[:, j])
        λ = values[j]
        # The residual of the pair, carried with it.
        rt = [S * t .- λ .* t; transpose(t) * t - 1]
        cost = sum(abs2, rt)
        μ = zero(R)
        for _ in 1:100
            sqrt(cost) < 1e-13 && break
            J = [S - λ * I -t; 2 * transpose(t) 0]
            D = Diagonal([norm(view(J, :, c)) for c in axes(J, 2)])
            t2, λ2, r2, cost2 = t, λ, rt, cost
            while true
                M,
                b = iszero(μ) ? (J, -rt) :
                    ([J; sqrt(μ) * D], [-rt; zeros(eltype(rt), n + 1)])
                δ = pinv(M; rtol = eps(R) * maximum(size(M))) * b
                t2, λ2 = t .+ δ[1:n], λ + δ[end]
                r2 = [S * t2 .- λ2 .* t2; transpose(t2) * t2 - 1]
                cost2 = sum(abs2, r2)
                (cost2 < cost || μ > 1e8) && break
                μ = iszero(μ) ? R(1e-6) : 10μ
            end
            cost2 < cost || break
            t, λ, rt, cost = t2, λ2, r2, cost2
            μ = μ <= 1e-6 ? zero(R) : μ / 10
        end
        values[j], vectors[:, j] = λ, t
    end
    E = eigen(S)
    w = E.values
    V = E.vectors ./ transpose(sqrt.(vec(sum(E.vectors .* E.vectors; dims = 1))))
    # Each pair its nearest eigenvalue of S, the nearest first.
    match = zeros(Int, n)
    cost = abs.(values .- transpose(w))
    for _ in 1:n
        i, c = Tuple(argmin(cost))
        match[i] = c
        cost[i, :] .= Inf
        cost[:, c] .= Inf
    end
    all(i -> abs(values[i] - w[match[i]]) <= 1e-5 * max(one(R), maximum(abs, w)), 1:n) ||
        return Eigen(γ₀² .* (1 .+ values), vectors)
    values .= w[match]
    # The clusters of the eigenvalues of S, as connected components.
    label = zeros(Int, n)
    for seed in 1:n
        label[seed] == 0 || continue
        label[seed] = seed
        stack = [seed]
        while !isempty(stack)
            a = pop!(stack)
            for b in 1:n
                label[b] == 0 &&
                    abs(w[a] - w[b]) < 1e-3 * max(abs(1 + w[a]), abs(1 + w[b]), 1e-3) &&
                    (label[b] = seed; push!(stack, b))
            end
        end
    end
    for cluster in unique(label)
        columns = findall(==(cluster), label)
        length(columns) > 1 || continue
        tracks = findall(in(columns), match)
        P = predicted.vectors[:, tracks]
        coefficients = abs.(pinv(P; rtol = eps(R) * maximum(size(P))) * V[:, columns])
        for _ in eachindex(columns)
            a, b = Tuple(argmax(coefficients))
            vectors[:, tracks[a]] = V[:, columns[b]]
            values[tracks[a]] = w[columns[b]]
            coefficients[a, :] .= -1
            coefficients[:, b] .= -1
        end
    end
    return Eigen(γ₀² .* (1 .+ values), vectors)
end
