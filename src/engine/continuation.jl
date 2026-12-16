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
direction to `workspace.direction`, the value whose zero the search of a mode seeks. The
eigendecomposition stays in `workspace.eigen`, the index of that eigenvalue in
`workspace.index`, and its right vector, of unit norm, in `workspace.direction`.

# Arguments

- `M`: the modal matrix \\[Ω/m\\].
- `workspace`: the arrays of the search, with `A`, the copy of `M` that LAPACK overwrites.

# Returns

- ``\\mu`` \\[Ω/m\\].
"""
function objective(M::AbstractMatrix, workspace::NamedTuple)
    (; A, eigen, direction, index) = workspace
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

- `state`: computation of the coaxial or the finite-element formulation.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.
- `workspace`: the arrays of the search, with `M` and `∂M`, the destinations of the modal
  matrix and its derivative.

# Returns

- ``\\mu`` \\[Ω/m\\], or ``\\mu`` and its derivative \\[Ω\\]. Where the modal matrix is not
  available, `nothing`.
"""
function objective(state::Computation{<:CoaxialFormulation}, sample::NamedTuple,
        workspace::NamedTuple)
    modal!(state, workspace.M, sample) === nothing && return nothing
    return objective(workspace.M, workspace)
end

function objective(state::Computation{<:FEM}, sample::NamedTuple, workspace::NamedTuple)
    (; M, ∂M, eigen, index) = workspace
    modal!(state, M, ∂M, sample) === nothing && return nothing
    μ = objective(M, workspace)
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
eigendecomposition at the root are those of the last evaluation, which stay in `workspace`.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation.
- `start`: the frequency `f` \\[Hz\\], the `media`, their ``\\gamma^2`` as `bulk`
  \\[1/m²\\], and the start of the search: `Γ` \\[1/m\\], its transverse wavenumbers `κ`
  \\[1/m\\] and the current vector `q`.
- `workspace`: the arrays of the search, with `Z₀` and `P₀` of the frequency.
- `rtol`: the largest relative step and residual at the root.
- `max_evals`: the largest number of evaluations of the modal matrix.

# Returns

- A named tuple of the search, with these entries.
  - `converged`: whether the root is accepted.
  - `Γ`: the last point evaluated, the root where it converged \\[1/m\\].
  - `κ`: its transverse wavenumbers \\[1/m\\].
  - `q`: its current vector.
  - `null`: the right vectors of the eigenvalues of the modal matrix at the point that are
    roots within ``\\sqrt{\\mathrm{rtol}}``, by the residual above.
  - `miss`: the relative step of the search at the point.
  - `evaluations`: the number of evaluations of the modal matrix.
"""
function root(state::Computation{<:Any, T}, start::NamedTuple, workspace::NamedTuple; rtol,
        max_evals) where {T <: Real}
    C = Complex{T}
    (; f, media, bulk) = start
    (; M, eigen, direction, index, Z₀, P₀) = workspace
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
        return objective(state, (; f, media, Γ = C(x), κ), workspace)
    end
    iterate = function (_, y)
        (; Γ, κ) = point[]
        t = abs2(κ[1]) < abs2(κ[2]) ? 1 : 2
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
        t = abs2(κ₀[1]) < abs2(κ₀[2]) ? 1 : 2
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
            return (; converged, Γ, κ, q, null, found.miss, evaluations)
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
[`root`](@ref) is sought from the [`predictor`](@ref) of the mode, with the transverse
wavenumbers continued to it by [`atsheet`](@ref):

- across the frequency from the last accepted point of the mode, with the ``\\gamma^2`` of
  each medium scaled from that at `f` as the ``\\gamma^2`` of a medium of constant
  properties, its real part by the square and its imaginary part by the ratio of the
  frequencies;
- for a mode without an accepted point, from ``\\Gamma_x = 0`` around the branch point of
  the air, the sheet of a bound mode. The path leaves that branch point at the scale ``d``
  of its loop, with stops at ``2^n d`` along its last leg.

A root that converged is accepted for a mode without an accepted point. For a mode with one,
it is accepted where these hold.

- ``\\Gamma^2`` lies within `step_rtol` of the predicted value, relative to the distance of
  the latter from the ``\\gamma^2`` of the medium nearer to it. Near the branch point of a
  medium that distance is the predicted ``\\kappa^2`` of the medium, which the predictor
  extrapolates, and the window is relative to it.
- The predicted vector lies within `step_rtol` of the span of the vectors of the modal matrix
  at the root whose eigenvalues are roots within ``\\sqrt{\\mathrm{rtol}}``: the largest entry
  of its difference from its projection on them, relative to its own largest entry. The root
  of another mode can lie within the distance above, and its vectors span another space.

Where the root is not accepted, the mode takes the frequency ``\\sqrt{f_2 f}`` first, from
its last accepted point at ``f_2``, at most `max_halvings` times. At each frequency the
method writes the pair at ``\\Gamma_x = 0`` into `workspace.Z₀` and `workspace.Y₀`. The
eigenpairs of `Y Z` there are continued by the formula of the slot `modes` from
`state.eigentracking.eigenpairs`, which holds the eigenpair of each mode at its last accepted
point, and on acceptance the mode's own replaces its column there. The media of a middle
frequency are the air and the equivalent earth of its own frequency.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula of
  [`Modes`](@ref) in its slot `modes`, at the frequency of index `state.k` of its problem.
  The method reads its options `max_evals`, `rtol`, `step_rtol` and `max_halvings`.
- `workspace`: the arrays of the search and of the frequency. The method adds the
  evaluations of the mode to `evaluations`, its depth to `halvings`, and the relative step
  of its accepted root at the frequency of index `state.k` to `relative_step`.
- `mode`: index of the mode.
- `f`: frequency \\[Hz\\].
- `depth`: the number of halvings above this frequency.

# Returns

- Whether the mode has an accepted point at `f`.
"""
function step!(state::Computation{<:Any, T}, workspace::NamedTuple, mode::Integer, f::Real,
        depth::Integer) where {T <: Real}
    (; problem, formulation, buffers, options, eigentracking) = state
    (; previous) = eigentracking
    (; rtol, step_rtol, max_evals, max_halvings) = options
    (; Z₀, Y₀, P₀) = workspace
    C = Complex{T}
    k = findfirst(==(f), problem.frequencies)
    media = (first(problem.earth.layers),
        k === nothing ?
        formulation.equivalent_earth(
            map(layer -> formulation.earth_properties(layer, f),
                Base.tail(problem.earth.layers)), f) : buffers.earth.equivalent[k])
    s = C(im * (2 * π * f))
    if workspace.f[] != f
        state(Z₀, Y₀, (; f, media, Γ = zero(C), κ = ()))
        P₀ .= inv(Y₀)
        workspace.f[] = f
    end
    eigenpairs = formulation.modes(Y₀ * Z₀, eigentracking.eigenpairs[], s)
    bulk = (buffers.earth.γ²[1], buffers.earth.γ²[2])
    w, q, near = predictor(previous[mode], eigenpairs, mode, f, bulk)
    κ = if isempty(previous[mode])
        # From Γx = 0 around the branch point of the air, then out of its loop, each piece
        # of the last leg spanning a factor of two of the distance from the loop.
        d = min(-real(bulk[1]), imag(bulk[2]) / 4)
        turn = real(bulk[1]) - d
        P, Q = C(turn, d), C(real(w), imag(bulk[2]) / 2)
        L = abs(Q - P)
        stops = [zero(C); C(turn, -d); P;
                 [P + (Q - P) * min(1, 2^n * d / L)
                  for n in 1:ceil(Int, log2(max(L / d, 1)))]; Q; w]
        reached = sqrt.(bulk)
        for (a, b) in zip(stops, Iterators.drop(stops, 1))
            reached = atsheet(t -> (; bulk, w = (1 - t) * a + t * b), reached)
            reached === nothing && break
        end
        reached
    else
        # Across the frequency, in the κ² of the medium nearer to its branch point at both
        # ends, the earth's or else the air's.
        p = last(previous[mode])
        target = atsheet(state, w, near).κ
        t = abs(p.κ[2]) < abs(p.κ[1]) && abs(target[2]) < abs(target[1]) ? 2 : 1
        atsheet((p.κ[1], p.κ[2])) do u
            r = ((1 - u) * p.f + u * f) / f
            scaled = map(γ² -> C(real(γ²) * r^2, imag(γ²) * r), bulk)
            return (; bulk = scaled,
                w = scaled[t] - ((1 - u) * p.κ[t]^2 + u * target[t]^2))
        end
    end
    found = κ === nothing || any(i -> real(conj(near[i]) * κ[i]) <= 0, 1:2) ? nothing :
            root(state, (; f, media, bulk, Γ = sqrt(w), κ, q), workspace; rtol, max_evals)
    nearer = abs(w - bulk[2]) < abs(w - bulk[1]) ? 2 : 1
    reach = abs(w - bulk[nearer])
    accepted = found !== nothing && found.converged &&
               (isempty(previous[mode]) ||
                abs(found.Γ^2 - w) <= step_rtol * reach &&
                norm(found.null * (found.null \ q) - q, Inf) <= step_rtol * norm(q, Inf))
    found === nothing || (workspace.evaluations[mode] += found.evaluations)
    workspace.halvings[mode] = max(workspace.halvings[mode], depth)
    if accepted
        point = (f = T(f), w = found.Γ^2, q = found.q, κ = [found.κ[1], found.κ[2]],
            λ = eigenpairs.values[mode], d = T(abs(found.Γ^2 - w) / reach))
        # A point at the frequency of the last one, to rounding, replaces it: the law of
        # the predictor divides by the logarithm of the ratio of their frequencies.
        previous[mode] = isempty(previous[mode]) ? (point,) :
                         isapprox(last(previous[mode]).f, point.f) ?
                         (Base.front(previous[mode])..., point) :
                         (last(previous[mode]), point)
        eigentracking.eigenpairs[].values[mode] = eigenpairs.values[mode]
        eigentracking.eigenpairs[].vectors[:, mode] .= view(eigenpairs.vectors, :, mode)
        f == problem.frequencies[state.k] && (workspace.relative_step[mode] = found.miss)
        return true
    end
    (isempty(previous[mode]) || depth >= max_halvings) && return false
    step!(state, workspace, mode, sqrt(last(previous[mode]).f * f), depth + 1) ||
        return false
    return step!(state, workspace, mode, f, depth + 1)
end

"""
$(TYPEDSIGNATURES)

Compute the next frequency of the problem by the modes of the line. The method writes the
roots of the modal equation at the frequency into the roots of `state`, and its `Z` and `Y`
where the modes form the pair, by [`phase!`](@ref).

Under a ``\\Gamma_x`` prescribed to the earth formulas, `Z` and `Y` are the pair of the
state there, and the modes are the eigenpairs of `Y Z`, continued from those of the
frequency before by the formula of the slot `modes`.

Where none is prescribed, each mode is continued on its own from its accepted points by
[`step!`](@ref), and the pair at ``\\Gamma_x = 0`` is written into the frequency's own `Z`
and `Y`, before the pair of the modes. Roots that lie within
``\\sqrt{\\mathrm{rtol}}`` of each other form a cluster. Its vectors are those of the modal
matrix at its root, matched to the vectors of the modes by the formula of the slot `modes`.
With the residues in blocks on the cluster, the pair does not depend on that basis.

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
    (; problem, formulation, buffers, options, trace, valid, eigentracking) = state
    (; previous) = eigentracking
    C = Complex{T}
    m = size(buffers.M, 1)
    k = state.k += 1
    f = problem.frequencies[k]
    media = (first(problem.earth.layers), buffers.earth.equivalent[k])
    s = C(im * (2 * π * f))
    Zk, Yk = view(state.Z,:,:,k), view(state.Y,:,:,k)
    done = falses(m)
    if Γx(formulation) !== ()
        state(Zk, Yk, (; f, media, Γ = C(Γx(Γx(formulation), s)), κ = ()))
        modes = formulation.modes(Yk * Zk, eigentracking.eigenpairs[], s)
        eigentracking.eigenpairs[] = modes
        w, Q, κ = modes.values, copy(modes.vectors), ()
        done .= true
        if options.trace
            trace.relative_step[:, k] .= 0
            trace.evaluations[:, k] .= 0
            trace.halvings[:, k] .= 0
            trace.accepted[:, k] .= true
        end
    else
        A = zeros(C, m, m)
        workspace = (; M = zeros(C, m, m), ∂M = zeros(C, m, m), A,
            eigen = EigenWs(A; lvecs = true, rvecs = true), direction = zeros(C, m),
            index = Ref(0), Z₀ = zeros(C, m, m), Y₀ = zeros(C, m, m), P₀ = zeros(C, m, m),
            f = Ref(T(NaN)),
            evaluations = zeros(Int, m), halvings = zeros(Int, m),
            relative_step = fill(T(Inf), m))
        for mode in 1:m
            done[mode] = step!(state, workspace, mode, f, 0)
        end
        # Each search ends at f: the workspace stores the pair at Γx = 0 of the frequency.
        Zk .= workspace.Z₀
        Yk .= workspace.Y₀
        seen = falses(m)
        for a in 1:m
            (done[a] && !seen[a]) || continue
            p = last(previous[a])
            members = [b
                       for b in a:m
                       if done[b] && !seen[b] &&
                          isapprox(last(previous[b]).w, p.w; rtol = sqrt(options.rtol))]
            seen[members] .= true
            length(members) > 1 || continue
            modal!(state, workspace.M, (;
                f, media, Γ = sqrt(p.w), κ = (p.κ[1], p.κ[2]))) ===
            nothing && continue
            vectors = all(done) ? reduce(hcat, (last(previous[b]).q for b in 1:m)) :
                      Matrix{C}(I, m, m)
            F = formulation.modes(workspace.M, Eigen(zeros(C, m), vectors), s)
            for b in members
                previous[b] = (Base.front(previous[b])...,
                    merge(last(previous[b]), (; q = F.vectors[:, b])))
            end
        end
        w = C[done[mode] ? last(previous[mode]).w : C(NaN, NaN) for mode in 1:m]
        Q = fill(C(NaN, NaN), m, m)
        κ = fill(C(NaN, NaN), 2, m)
        for mode in 1:m
            done[mode] || continue
            Q[:, mode] .= last(previous[mode]).q
            κ[:, mode] .= last(previous[mode]).κ
        end
        if options.trace
            trace.relative_step[:, k] .= workspace.relative_step
            trace.evaluations[:, k] .= workspace.evaluations
            trace.halvings[:, k] .= workspace.halvings
            trace.accepted[:, k] .= done
        end
    end
    for mode in 1:m
        done[mode] || continue
        q = view(Q, :, mode)
        largest = maximum(abs, q)
        q ./= q[findfirst(x -> abs(x) >= (1 - 1e-10) * largest, q)]
    end
    valid[k] = phase!(Γx(formulation), state, (;
        modes = Eigen(w, Q), κ, accepted = done)) !==
               nothing
    return state
end
