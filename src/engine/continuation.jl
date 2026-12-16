# The continuation of the modes across frequency. Each mode is continued on its own, and its
# root is found by one search on one eigenvalue of the modal matrix.

"""
$(TYPEDSIGNATURES)

Return the transverse wavenumbers of the air and of the earth at the end of a path, on the
sheet continued along the path from `near` at its start. On each piece of the path, the
quadratic through ``\\kappa^2 = \\gamma^2 - \\Gamma_x^2`` at its two ends and its middle,
with its bound, keeps ``\\kappa^2`` of each medium away from zero, so that the root of
``\\kappa`` nearer to its value at the start of the piece is the continued one. A piece
where the bound does not clear zero is halved, to a depth of 40.

# Arguments

- `curve`: the path, `t ↦ (; bulk, w)` for `t` from `a` to `b`, with `bulk` the
  ``\\gamma^2`` of the two media \\[1/m²\\] and `w` the point ``\\Gamma_x^2`` \\[1/m²\\].
- `near`: the transverse wavenumbers of the two media at the start of the path \\[1/m\\].
- `a`, `b`: the ends of the piece.
- `depth`: the number of halvings above the piece.

# Returns

- The transverse wavenumbers of the two media at the end \\[1/m\\], or `nothing` where the
  path passes too near a branch point.
"""
function atsheet(curve::Function, near::NTuple{2, Complex}, a::Real = 0.0, b::Real = 1.0,
        depth::Integer = 0)
    middle = (a + b) / 2
    L, C, R = curve(a), curve(middle), curve(b)
    clear = all(1:2) do i
        x, y, z = L.bulk[i] - L.w, C.bulk[i] - C.w, R.bulk[i] - R.w
        radius = abs(z - x) / 2 + abs((x + z) / 2 - y)
        return abs(y) - radius -
               128 * eps(typeof(radius)) * (abs(C.w) + abs(C.bulk[i]) + radius) > 0
    end
    clear && return ntuple(2) do i
        root = sqrt(R.bulk[i] - R.w)
        return real(conj(near[i]) * root) > 0 ? root : -root
    end
    depth >= 40 && return nothing
    κ = atsheet(curve, near, a, middle, depth + 1)
    κ === nothing && return nothing
    return atsheet(curve, κ, middle, b, depth + 1)
end

"""
$(TYPEDSIGNATURES)

Return the eigenvalue ``\\mu`` of the modal matrix `M` whose right vector is nearest in
direction to `search.direction`, the value whose zero the search of a mode seeks. The
eigendecomposition stays in `search.eigen`, the index of that eigenvalue in `search.index`,
and its right vector, of unit norm, in `search.direction`.

# Arguments

- `M`: the modal matrix \\[Ω/m\\].
- `search`: the arrays of the search, with `A`, the copy of `M` that LAPACK overwrites.

# Returns

- ``\\mu`` \\[Ω/m\\].
"""
function objective(M::AbstractMatrix, search::NamedTuple)
    (; A, eigen, direction, index) = search
    copyto!(A, M)
    LAPACK.geevx!(eigen, 'B', 'V', 'V', 'N', A)
    index[] = 1
    largest = abs(dot(view(eigen.VR, :, 1), direction))
    for j in 2:size(eigen.VR, 2)
        overlap = abs(dot(view(eigen.VR, :, j), direction))
        overlap > largest && ((index[], largest) = (j, overlap))
    end
    direction .= view(eigen.VR, :, index[])
    return eigen.W[index[]]
end

"""
$(TYPEDSIGNATURES)

Return the value whose zero the search of a mode seeks at `sample`: the eigenvalue ``\\mu``
of the modal matrix whose right vector is nearest to that of the evaluation before (see
[`objective(::AbstractMatrix, ::NamedTuple)`](@ref)). The coaxial formulation returns the
value alone, for the [`secant`](@ref) method. The run of the finite-element formulation also
returns the derivative of the modal matrix, and the method returns the value with its
derivative, for [`newton`](@ref):

```math
\\frac{\\mathrm d \\mu}{\\mathrm d \\Gamma_x} = \\frac{\\boldsymbol\\ell^{\\mathsf T}
\\mathbf M' \\mathbf q}{\\boldsymbol\\ell^{\\mathsf T} \\mathbf q},
```

with ``\\mathbf q`` and ``\\boldsymbol\\ell`` the right and left vectors of ``\\mu``,
``\\boldsymbol\\ell^{\\mathsf T} \\mathbf M = \\mu \\boldsymbol\\ell^{\\mathsf T}``.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation. The modal matrix
  and its derivative go to `M` and `∂M` of its buffers, and the eigendecomposition to the
  arrays of the search, `search` there.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.

# Returns

- ``\\mu`` \\[Ω/m\\], or ``\\mu`` and its derivative \\[Ω\\]. Where the modal matrix is not
  available, `nothing`.
"""
function objective(state::Computation{<:CoaxialFormulation}, sample::NamedTuple)
    (; M, search) = state.buffers
    modal!(state, M, sample) === nothing && return nothing
    return objective(M, search)
end

function objective(state::Computation{<:FEM}, sample::NamedTuple)
    (; M, ∂M, search) = state.buffers
    (; eigen, index) = search
    modal!(state, M, ∂M, sample) === nothing && return nothing
    μ = objective(M, search)
    # LAPACK's left vector u has uᴴ M = μ uᴴ, so that ℓ = conj(u).
    q, u = view(eigen.VR, :, index[]), view(eigen.VL, :, index[])
    slope = overlap = zero(μ)
    for j in axes(M, 2)
        overlap += conj(u[j]) * q[j]
        for i in axes(M, 1)
            slope += conj(u[i]) * ∂M[i, j] * q[j]
        end
    end
    return (μ, slope / overlap)
end

"""
$(TYPEDSIGNATURES)

Return the root of the modal equation for one mode at one frequency, sought from `start` by
[`roots`](@ref) on the [`objective`](@ref) of the eigenvalue followed by its vector. Each
step of the search goes in ``\\Gamma_x^2`` where ``|\\kappa|`` of both media exceeds
``|\\Gamma_x|``. Otherwise it goes in the signed ``\\kappa`` of the medium nearer to its
branch point, by at most half of its modulus. The transverse wavenumbers of each point are
continued along the path of its step by [`atsheet`](@ref), and a step whose path passes too
near a branch point is halved. The second start of the secant is the start times
``1 + 10^{-3} \\min(1, |\\kappa|^2 / |\\Gamma_x|^2)``, with ``\\kappa`` of the medium nearer
to its branch point: its step in ``\\Gamma_x^2`` is at most two thousandths of the distance of
``\\Gamma_x^2`` from zero and from the ``\\gamma^2`` of that medium.

The root is accepted where the relative step of the search is at most `rtol`, and where the
residual of the modal equation on its vector is at most `rtol`:

```math
\\frac{\\lVert \\mathbf M \\mathbf q \\rVert}{\\lVert \\mathbf Z_0 \\mathbf q \\rVert +
|\\Gamma_x|^2 \\lVert \\mathbf P_0 \\mathbf q \\rVert} \\le \\mathrm{rtol},
```

with ``\\mathbf Z_0`` and ``\\mathbf P_0 = \\mathbf Y_0^{-1}`` the pair of the frequency at
``\\Gamma_x = 0``. A search whose relative step reaches `rtol` before its residual continues
from its point, to the relative step at which the residual, in proportion to the step,
reaches `rtol`, within `max_evals` evaluations in all. The modal matrix and its
eigendecomposition at the root are those of the last evaluation, which stay in the buffers of
`state` (see [`objective`](@ref)).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation at the frequency of
  `start`, with `Z₀` and `P₀` of that frequency in a slot of the arrays of the search,
  `search` in its buffers.
- `start`: the point of the [`predictor`](@ref), the start of the search: the frequency `f`
  \\[Hz\\], the `media`, `Γ` \\[1/m\\], its transverse wavenumbers `κ` \\[1/m\\], the current
  vector `q`, and the eigenvalue `λ` of `Y Z` of the mode \\[1/m²\\].
- `rtol`: the largest relative step and residual at the root.
- `max_evals`: the largest number of evaluations of the modal matrix.

# Returns

- A named tuple of the search, with these entries.
  - `converged`: whether the root is accepted.
  - `point`: the last point evaluated, the root where it converged: `start` with its `Γ`
    \\[1/m\\], its transverse wavenumbers `κ` \\[1/m\\] and its current vector `q`.
  - `null`: the right vectors of the eigenvalues of the modal matrix at the point that are
    roots within ``\\sqrt{\\mathrm{rtol}}``, by the residual above.
  - `miss`: the relative step of the search at the point.
  - `evaluations`: the number of evaluations of the modal matrix.
"""
function root(state::Computation{<:Any, T}, start::NamedTuple; rtol,
        max_evals) where {T <: Real}
    C = Complex{T}
    (; f, media) = start
    (; M, search, earth) = state.buffers
    (; eigen, direction, index) = search
    j = search.f[1] == f ? 1 : 2
    Z₀, P₀ = view(search.Z₀,:,:,j), view(search.P₀,:,:,j)
    bulk = (earth.γ²[1], earth.γ²[2])
    direction .= start.q ./ norm(start.q)
    # The last point evaluated, and the iterate of the last step with its wavenumbers.
    point = Ref((Γ = C(start.Γ), κ = (C(start.κ[1]), C(start.κ[2]))))
    pending = Ref(point[])
    value = function (x)
        last = point[]
        κ = x == pending[].Γ ? pending[].κ :
            atsheet(t -> (; bulk, w = (1 - t) * last.Γ^2 + t * x^2), last.κ)
        (κ === nothing || any(i -> real(conj(last.κ[i]) * κ[i]) <= 0, 1:2)) &&
            return nothing
        point[] = (Γ = C(x), κ)
        return objective(state, (; f, media, Γ = C(x), κ))
    end
    iterate = function (_, y)
        (; Γ, κ) = point[]
        t = argmin(abs2.(κ))
        for halving in 0:40
            factor = T(2)^(-halving)
            if abs2(κ[t]) < abs2(Γ)
                increment = -Γ * (y - Γ) / κ[t]
                dκ = min(1, abs(κ[t]) / (2 * abs(increment))) * factor * increment
                g = sqrt(Γ^2 - dκ * (2 * κ[t] + dκ))
                near = atsheet(u -> (; bulk, w = bulk[t] - (κ[t] + u * dκ)^2), κ)
            else
                g = sqrt(Γ^2 + 2 * factor * Γ * (y - Γ))
                near = let g = g
                    atsheet(u -> (; bulk, w = (1 - u) * Γ^2 + u * g^2), κ)
                end
            end
            (near === nothing || any(<=(0), real.(conj.(κ) .* near))) && continue
            pending[] = (Γ = g, κ = near)
            return g
        end
        return nothing
    end
    scale(v, Γ) = norm(Z₀ * v) + abs2(Γ) * norm(P₀ * v)
    evaluations = 0
    tolerance = rtol
    while true
        # The second start of the secant moves Γx² by at most two thousandths of its distance
        # from zero and from the γ² of the medium nearer to its branch point.
        Γ₀, κ₀ = point[].Γ, point[].κ
        t = argmin(abs2.(κ₀))
        found = roots(value, (Γ₀, Γ₀ + Γ₀ * min(1, abs2(κ₀[t]) / abs2(Γ₀)) / 1000),
            iterate, state.formulation; rtol = tolerance, max_evals = max_evals -
                                                                      evaluations)
        evaluations += found.evaluations
        (; Γ, κ) = point[]
        q = eigen.VR[:, index[]]
        stepped = found.miss <= tolerance && found.x == Γ
        residual = norm(M * q) / scale(q, Γ)
        converged = stepped && residual <= rtol
        if converged || !stepped || evaluations >= max_evals
            null = eigen.VR[:, [n
                                            for n in axes(eigen.VR, 2)
                                            if abs(eigen.W[n]) <=
                                               sqrt(rtol) * scale(view(eigen.VR, :, n), Γ)]]
            return (;
                converged, point = (; start..., Γ, κ, q), null, found.miss, evaluations)
        end
        # The step converged before the residual: the search continues from its point
        # to the step at which the residual, in proportion to it, reaches rtol.
        tolerance = found.miss * rtol / residual
        pending[] = point[]
    end
end

"""
$(TYPEDSIGNATURES)

Continue one mode of `state` to the frequency `f` from its accepted points in
`state.eigentracking.previous`, and add its root there to them on acceptance. The
[`root`](@ref) is sought from the point of the [`predictor`](@ref) of the mode.

The vector of a root is the projection of the predicted vector on the vectors of the modal
matrix at the root whose eigenvalues are roots within ``\\sqrt{\\mathrm{rtol}}``. A root that
converged is accepted where its vector is independent of those of the modes accepted at `f`
whose roots lie within ``\\sqrt{\\mathrm{rtol}}`` of it: the largest entry of its difference
from its projection on their vectors exceeds ``\\sqrt{\\mathrm{rtol}}`` of its own largest
entry. For a mode with an accepted point, these also hold.

- ``\\Gamma^2`` lies within `step_rtol` of the predicted value, relative to the distance of
  the latter from the ``\\gamma^2`` of the medium nearer to it. Near the branch point of a
  medium that distance is the predicted ``\\kappa^2`` of the medium, which the predictor
  extrapolates, and the window is relative to it.
- The predicted vector lies within `step_rtol` of the span of the vectors of the modal matrix
  at the root whose eigenvalues are roots within ``\\sqrt{\\mathrm{rtol}}``: the largest entry
  of its difference from its projection on them, relative to its own largest entry. The root
  of another mode can lie within the distance above, and its vectors span another space.

Where the root is not accepted, the mode takes the frequency ``\\sqrt{f_2 f}`` first, from
its last accepted point at ``f_2``, at most `max_halvings` times, with the air and the
equivalent earth of that frequency as its media. At a frequency whose pair they do not hold,
the method writes the pair at ``\\Gamma_x = 0`` into `Z₀` and `Y₀` of the arrays of the
search, `search` in the buffers, and the inverse of `Y₀` into `P₀`: in their first slot at
the frequency of index `state.k` of the problem, in their second at a halving. The pair of
that frequency serves the returns to it after each halving, where the state takes the
frequency again by `stepfrequency!`. The eigenpairs of `Y Z` there are continued by the
formula of the slot `modes` from `state.eigentracking.eigenpairs`, which holds the eigenpair
of each mode at its last accepted point, and on acceptance the mode's own replaces its
column there.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula of
  [`Modes`](@ref) in its slot `modes`, at the frequency of index `state.k` of its problem.
  The method reads its options `max_evals`, `rtol`, `step_rtol` and `max_halvings`. Under the
  option `trace`, it adds the evaluations of the mode to `evaluations` of the trace at the
  frequency of index `state.k`, writes its deepest halving there into `halvings`, and the
  relative step of its accepted root at that frequency into `relative_step`.
- `mode`: index of the mode.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at `f`.
- `depth`: the number of halvings above this frequency.

# Returns

- Whether the mode has an accepted point at `f`.
"""
function step!(state::Computation{<:Any, T}, mode::Integer, f::Real, media,
        depth::Integer) where {T <: Real}
    (; problem, formulation, buffers, options, trace, eigentracking) = state
    (; previous) = eigentracking
    (; search, earth) = buffers
    (; rtol, step_rtol, max_evals, max_halvings) = options
    C = Complex{T}
    k = state.k
    j = f == problem.frequencies[k] ? 1 : 2
    Z₀, Y₀ = view(search.Z₀,:,:,j), view(search.Y₀,:,:,j)
    if search.f[j] != f
        state(Z₀, Y₀, (; f, media, Γ = zero(C), κ = ()))
        copyto!(buffers.M_r, Y₀)
        ldiv!(view(search.P₀,:,:,j), factorize!(buffers.M_r, buffers.pivots),
            buffers.identity)
        search.f[j] = f
    elseif state.f != f
        # The pair is held, but a halving left the state at its own frequency.
        stepfrequency!(state, f, media)
    end
    eigenpairs = formulation.modes(Y₀ * Z₀, eigentracking.eigenpairs[],
        C(im * (2 * π * f)))
    start = predictor(state, previous[mode], eigenpairs, mode)
    found = start === nothing ? nothing : root(state, start; rtol, max_evals)
    if options.trace
        found === nothing || (trace.evaluations[mode, k] += found.evaluations)
        trace.halvings[mode, k] = max(trace.halvings[mode, k], depth)
    end
    if found !== nothing && found.converged
        # The vector of the mode is the projection of its predicted vector on the null space at
        # the root. The columns of V are the vectors of the modes accepted at f on the same
        # root, within √rtol.
        Γ² = found.point.Γ^2
        q = found.null * (found.null \ start.q)
        V = reduce(hcat,
            (last(p).q
            for (other, p) in pairs(previous)
            if other != mode && !isempty(p) && last(p).f == f &&
               isapprox(last(p).Γ^2, Γ²; rtol = sqrt(rtol)));
            init = zeros(C, length(q), 0))
        if (isempty(previous[mode]) ||
            abs(Γ² - start.Γ^2) <=
            step_rtol * min(abs(start.Γ^2 - earth.γ²[1]), abs(start.Γ^2 - earth.γ²[2])) &&
            norm(q - start.q, Inf) <= step_rtol * norm(start.q, Inf)) &&
           norm(q - V * (V \ q), Inf) > sqrt(rtol) * norm(q, Inf)
            point = merge(found.point, (; q))
            # A point at the frequency of the last one, to rounding, replaces it: the law of
            # the predictor divides by the logarithm of the ratio of their frequencies.
            previous[mode] = isempty(previous[mode]) ? (point,) :
                             isapprox(last(previous[mode]).f, point.f) ?
                             (Base.front(previous[mode])..., point) :
                             (last(previous[mode]), point)
            eigentracking.eigenpairs[].values[mode] = eigenpairs.values[mode]
            eigentracking.eigenpairs[].vectors[:, mode] .= view(eigenpairs.vectors, :, mode)
            options.trace && f == problem.frequencies[k] &&
                (trace.relative_step[mode, k] = found.miss)
            return true
        end
    end
    (isempty(previous[mode]) || depth >= max_halvings) && return false
    middle = sqrt(last(previous[mode]).f * f)
    layers = problem.earth.layers
    step!(state, mode, middle,
        (first(layers),
            formulation.equivalent_earth(
                map(layer -> formulation.earth_properties(layer, middle), Base.tail(layers)),
                middle)), depth + 1) || return false
    return step!(state, mode, f, media, depth + 1)
end

"""
$(TYPEDSIGNATURES)

Compute the next frequency of the problem by the modes of the line. The method writes the
roots of the modal equation at the frequency into the roots of `state`, and its `Z` and `Y`
where the modes form the pair, by [`phase!`](@ref). At the first frequency, the eigenpairs of
`Y Z` from which the modes are continued are taken in the order of the modulus of their
eigenvalue. Under the ideal transposition they are taken on the real basis of the discrete
Fourier transform, the current vectors of the modes of a transposed line.

Under a ``\\Gamma_x`` prescribed to the earth formulas, `Z` and `Y` are the pair of the
state there, and the modes are the eigenpairs of `Y Z`, continued from those of the
frequency before by the formula of the slot `modes`. Each eigenpair is a mode, accepted, and
the pair does not depend on the labels of the modes.

Where none is prescribed, the pair at ``\\Gamma_x = 0`` is written into the first slot of the
arrays of the search, `search` in the buffers, and each mode is continued on its own from its
accepted points by [`step!`](@ref). A mode that the loop did not accept has NaN in the roots.
Roots that lie within ``\\sqrt{\\mathrm{rtol}}`` of each other form a cluster, whose vectors
are the projections of the predicted ones. With the residues in blocks on the cluster, the
pair does not depend on that basis.

In both cases each current vector takes a largest entry of one. Where entries share the
largest modulus, as on a symmetric line, the first of them is the one.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula of
  [`Modes`](@ref) in its slot `modes`. The loop reads its options `max_evals`, `rtol`,
  `step_rtol` and `max_halvings`. Under the option `trace`, its trace records the steps of
  the loop by mode and frequency: `relative_step`, the relative step of the search at the
  accepted root of each mode, `evaluations`, the number of evaluations of the modal matrix
  for it, `halvings`, the number of its halvings, and `accepted`, true where the loop
  accepted it.

# Returns

- `state`, with `k` the index of the frequency, and `valid[k]` true where the modes form the
  pair.
"""
function step!(state::Computation{
        <:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <:
                                                                                       Real}
    (; problem, formulation, buffers, options, trace, valid, roots, eigentracking) = state
    (; previous) = eigentracking
    C = Complex{T}
    m = size(buffers.M, 1)
    k = state.k += 1
    f = problem.frequencies[k]
    media = (first(problem.earth.layers), buffers.earth.equivalent[k])
    s = C(im * (2 * π * f))
    solved = Γx(formulation) === ()
    Γ, Ti = view(roots.Γ, :, k), view(roots.Ti,:,:,k)
    Z₀,
    Y₀ = solved ? (view(buffers.search.Z₀,:,:,1), view(buffers.search.Y₀,:,:,1)) :
         (view(state.Z,:,:,k), view(state.Y,:,:,k))
    state(Z₀, Y₀, (; f, media, Γ = C(Γx(Γx(formulation), s)), κ = ()))
    if solved
        copyto!(buffers.M_r, Y₀)
        ldiv!(view(buffers.search.P₀,:,:,1), factorize!(buffers.M_r, buffers.pivots),
            buffers.identity)
        buffers.search.f[1] = f
    end
    if k == 1
        # The real basis of the discrete Fourier transform, the cosines and the sines: the
        # current vectors of the modes of a transposed line. Each order j has its cosine, and
        # its sine where that is not zero.
        basis = zeros(T, m, m)
        column = 0
        for j in 0:div(m, 2)
            column += 1
            basis[:, column] .= cos.(2π * j .* (0:(m - 1)) ./ m)
            basis[:, column] ./= norm(view(basis, :, column))
            if 0 < j && 2j != m
                column += 1
                basis[:, column] .= sin.(2π * j .* (0:(m - 1)) ./ m)
                basis[:, column] ./= norm(view(basis, :, column))
            end
        end
        A = Y₀ * Z₀
        E = formulation.options.transposition ?
            Eigen(diag(transpose(basis) * A * basis), C.(basis)) : eigen(A)
        order = formulation.options.transposition ? (1:m) : sortperm(E.values; by = abs)
        eigentracking.eigenpairs[] = Eigen(E.values[order], E.vectors[:, order])
    end
    if options.trace
        trace.relative_step[:, k] .= solved ? T(Inf) : zero(T)
        trace.evaluations[:, k] .= 0
        trace.halvings[:, k] .= 0
    end
    accepted = trues(m)
    if solved
        for mode in 1:m
            accepted[mode] = step!(state, mode, f, media, 0)
        end
        Γ .= C(NaN, NaN)
        Ti .= C(NaN, NaN)
        for mode in 1:m
            accepted[mode] || continue
            p = last(previous[mode])
            Γ[mode] = p.Γ
            Ti[:, mode] .= p.q
        end
    else
        modes = formulation.modes(Y₀ * Z₀, eigentracking.eigenpairs[], s)
        eigentracking.eigenpairs[] = modes
        Γ .= sqrt.(modes.values)
        Ti .= modes.vectors
    end
    options.trace && (trace.accepted[:, k] .= accepted)
    for mode in 1:m
        accepted[mode] || continue
        q = view(Ti, :, mode)
        largest = maximum(abs, q)
        q ./= q[findfirst(x -> abs(x) >= (1 - 1e-10) * largest, q)]
    end
    valid[k] = !solved || phase!(state) !== nothing
    return state
end
