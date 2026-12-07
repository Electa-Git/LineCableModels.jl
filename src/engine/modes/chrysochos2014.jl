"""
    Formula(Val(:chrysochos2014))

Continuation of each eigenpair of ``\\mathbf A = \\mathbf Y \\mathbf Z`` by
Levenberg–Marquardt steps [Chrysochos2014](@cite).

Each pair ``(\\mathbf t, \\lambda)`` satisfies

```math
(\\mathbf S - \\lambda \\mathbf I) \\, \\mathbf t = 0, \\qquad
\\mathbf t^\\mathsf{T} \\mathbf t = 1, \\qquad
\\mathbf S = \\mathbf A / \\gamma_0^2 - \\mathbf I, \\qquad
\\gamma_0^2 = s^2 \\mu_0 \\varepsilon_0,
```

where

- ``\\mathbf t`` is the eigenvector,
- ``\\lambda`` is the eigenvalue of ``\\mathbf S`` \\[dimensionless\\], and
- ``s`` is the complex frequency \\[1/s\\].

The eigenvalue of ``\\mathbf A`` is ``\\gamma_0^2 (1 + \\lambda)``.

# Evaluation

Levenberg–Marquardt steps are taken from the predicted pair on the real system of ``2n + 2``
equations in the real and imaginary parts of ``\\mathbf t`` and ``\\lambda``. Each step
``\\boldsymbol\\delta`` is the solution of

```math
\\left(\\mathbf J^\\mathsf{T} \\mathbf J
    + \\mu \\operatorname{diag}(\\mathbf J^\\mathsf{T} \\mathbf J)\\right)
    \\boldsymbol\\delta
    = -\\mathbf J^\\mathsf{T} \\mathbf r,
```

where ``\\mathbf r`` is the residual of the system, ``\\mathbf J`` its Jacobian and ``\\mu``
the damping. The damping starts at ``10^{-3}``. It is divided by 3 after a step that lowers
``\\lVert \\mathbf r \\rVert^2``, and multiplied by 10 after a step that does not. At most
100 steps are taken, until the residual, the gradient or the step is within
``100 \\epsilon``.

# Callables

`formula(A, predicted, s)` returns the eigenpairs of `A` as a `LinearAlgebra.Eigen`, in the
order of the eigenpairs `predicted`, with `s` the complex frequency \\[1/s\\].
"""
Formula(::Val{:chrysochos2014})

defaults(::Type{Formula{:chrysochos2014}}) = (;)

function (::Formula{:chrysochos2014})(A, predicted::Eigen, s)
    n = size(A, 1)
    R = real(eltype(A))
    γ₀² = s^2 * μ₀ * ε₀
    S = A ./ γ₀² - I
    Sr, Si = real(S), imag(S)
    tolerance = 100 * eps(R)
    values = similar(predicted.values)
    vectors = similar(predicted.vectors)
    for j in 1:n
        t = predicted.vectors[:, j] ./
            sqrt(transpose(predicted.vectors[:, j]) * predicted.vectors[:, j])
        λ = predicted.values[j] / γ₀² - 1
        x = [real(t); imag(t); real(λ); imag(λ)]
        # The residual of the real system at `x = [Re t; Im t; Re λ; Im λ]`, carried with x.
        e = S * t .- λ .* t
        b = transpose(t) * t - 1
        rx = [real(e); imag(e); real(b); imag(b)]
        μ = R(1e-3)
        for _ in 1:100
            norm(rx, Inf) <= tolerance && break
            tr, ti, λr, λi = x[1:n], x[(n + 1):(2n)], x[2n + 1], x[2n + 2]
            J = [Sr-λr * I -Si+λi * I -tr ti
                 Si-λi * I Sr-λr * I -ti -tr
                 2 * transpose(tr) -2 * transpose(ti) 0 0
                 2 * transpose(ti) 2 * transpose(tr) 0 0]
            g = transpose(J) * rx
            norm(g, Inf) <= tolerance && break
            H = transpose(J) * J
            h = diag(H)
            F = lu(H + μ * Diagonal(max.(h, eps(R) * max(one(R), maximum(abs, h))));
                check = false)
            issuccess(F) || break
            δ = -(F \ g)
            all(isfinite, δ) || break
            y = x .+ δ
            ty = complex.(y[1:n], y[(n + 1):(2n)])
            ey = S * ty .- complex(y[2n + 1], y[2n + 2]) .* ty
            by = transpose(ty) * ty - 1
            ry = [real(ey); imag(ey); real(by); imag(by)]
            if sum(abs2, ry) < sum(abs2, rx)
                x, rx = y, ry
                μ = max(μ / 3, eps(R))
                norm(δ, Inf) <= tolerance * (tolerance + norm(x, Inf)) && break
            else
                μ *= 10
                μ <= inv(eps(R)) || break
            end
        end
        vectors[:, j] = complex.(x[1:n], x[(n + 1):(2n)])
        values[j] = γ₀² * (1 + complex(x[2n + 1], x[2n + 2]))
    end
    return Eigen(values, vectors)
end
