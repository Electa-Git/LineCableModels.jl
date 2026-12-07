"""
    Formula(Val(:wedepohl1996))

Newton–Raphson continuation of each eigenpair of ``\\mathbf A = \\mathbf Y \\mathbf Z``
[Wedepohl1996](@cite). From the predicted pair, with ``c = \\lVert \\mathbf A \\rVert_2``, the
formula takes Newton steps on

```math
\\mathbf r(\\mathbf t, \\lambda) =
\\begin{bmatrix} (\\mathbf A / c - \\lambda \\mathbf I) \\, \\mathbf t \\\\
\\mathbf t^\\mathsf{T} \\mathbf t - 1 \\end{bmatrix}, \\qquad
\\mathbf J =
\\begin{bmatrix} \\mathbf A / c - \\lambda \\mathbf I & -\\mathbf t \\\\
2 \\mathbf t^\\mathsf{T} & 0 \\end{bmatrix},
```

at most 60, until the largest entry of a step is within ``10^{-9}``. The eigenvalue of
``\\mathbf A`` is ``c \\lambda``. For a pair whose Newton matrix is singular, the formula returns
the result of its last step.

# Callables

`formula(A, predicted, s)` returns the eigenpairs of `A` as a `LinearAlgebra.Eigen`, in the
order of the eigenpairs `predicted`, with `s` the complex frequency \\[1/s\\].
"""
Formula(::Val{:wedepohl1996})

defaults(::Type{Formula{:wedepohl1996}}) = (;)

function (::Formula{:wedepohl1996})(A, predicted::Eigen, s)
    c = opnorm(A)
    values = predicted.values ./ c
    vectors = similar(predicted.vectors)
    for j in eachindex(values)
        t = predicted.vectors[:, j] ./
            sqrt(transpose(predicted.vectors[:, j]) * predicted.vectors[:, j])
        λ = values[j]
        for _ in 1:60
            J = lu([A ./ c - λ * I -t; 2 * transpose(t) 0]; check = false)
            issuccess(J) || break
            δ = J \ [A * t ./ c .- λ .* t; transpose(t) * t - 1]
            t, λ = t .- δ[1:(end - 1)], λ - δ[end]
            maximum(abs, δ) <= 1e-9 && break
        end
        values[j], vectors[:, j] = λ, t
    end
    return Eigen(values .* c, vectors)
end
