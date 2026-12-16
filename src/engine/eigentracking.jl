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
[`objective(::AbstractMatrix, ::NamedTuple)`](@ref)), with the slope of its line there. The
search of the [`root`](@ref) then steps toward the zero of that line.

The coaxial formulation returns the slope of the line through this point and the one before,
and the search is the secant method. The run of the finite-element formulation also returns
the derivative of the modal matrix. The slope is then that of the tangent, and the search is
Newton's method:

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
- `before`: the point evaluated before, with its `Γ` \\[1/m\\] and its value `μ` \\[Ω/m\\], or
  `nothing` at the first point of a search.

# Returns

- ``\\mu`` \\[Ω/m\\] and the slope \\[Ω\\], which is `nothing` on the coaxial formulation at
  the first point. Where the modal matrix is not available, `nothing`.
"""
function objective(state::Computation{<:CoaxialFormulation}, sample::NamedTuple, before)
    (; M, search) = state.buffers
    modal!(state, M, sample) === nothing && return nothing
    μ = objective(M, search)
    return μ, before === nothing ? nothing : (μ - before.μ) / (sample.Γ - before.Γ)
end

function objective(state::Computation{<:FEM}, sample::NamedTuple, _)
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

Return the root of the modal equation for one mode at one frequency, sought from `start` on
the eigenvalue ``\\mu`` followed by its vector. [`objective`](@ref) returns ``\\mu`` at each
point with the slope ``m`` of its line, and the line vanishes at

```math
y = \\Gamma_x - \\frac{\\mu}{m}.
```

The search then takes a step toward ``y`` (see
[`atsheet(::NamedTuple, ::Complex, ::NTuple{2, Complex})`](@ref)). Where the first point has
no slope, the second is the start times
``1 + 10^{-3} \\min(1, |\\kappa|^2 / |\\Gamma_x|^2)``, with ``\\kappa`` of the medium nearer
to its branch point. Its step in ``\\Gamma_x^2`` is at most two thousandths of the distance of
``\\Gamma_x^2`` from zero and from the ``\\gamma^2`` of that medium.

The root is accepted at the point where two values are at most `rtol`. The first is the
relative step ``|y - \\Gamma_x| / |\\Gamma_x|``, an estimate of the distance of the point from
the root. The second is the residual of the modal equation on the vector of ``\\mu``:

```math
\\frac{\\lVert \\mathbf M \\mathbf q \\rVert}{\\lVert \\mathbf Z_0 \\mathbf q \\rVert +
|\\Gamma_x|^2 \\lVert \\mathbf P_0 \\mathbf q \\rVert} \\le \\mathrm{rtol},
```

with ``\\mathbf Z_0`` and ``\\mathbf P_0 = \\mathbf Y_0^{-1}`` the pair of the frequency at
``\\Gamma_x = 0``. The search ends without a root where a point has no modal matrix, where a
step has no path, or after `max_evals` evaluations. The vector of the root is the projection
of the predicted vector on the vectors of the modal matrix there whose eigenvalues are roots
within ``\\sqrt{\\mathrm{rtol}}``, by the same residual. The modal matrix and its
eigendecomposition at the root are those of the last evaluation, which stay in the buffers of
`state` (see [`objective`](@ref)).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation.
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
  - `miss`: the relative step at the point, or `Inf` where no point had a slope.
  - `evaluations`: the number of evaluations of the modal matrix.
"""
function root(state::Computation{<:Any, T}, start::NamedTuple; rtol,
        max_evals) where {T <: Real}
    (; f, media) = start
    (; M, search, earth) = state.buffers
    (; eigen, direction, index) = search
    Z₀, _, P₀ = regular!(state, f, media)
    scale(v, Γ) = norm(Z₀ * v) + abs2(Γ) * norm(P₀ * v)
    bulk = (earth.γ²[1], earth.γ²[2])
    direction .= start.q ./ norm(start.q)
    trial = point = (; f, media, start.Γ, start.κ)
    before, miss, converged, evaluations = nothing, T(Inf), false, 0
    while trial !== nothing && evaluations < max_evals
        value = objective(state, trial, before)
        evaluations += 1
        value === nothing && break
        point = trial
        μ, slope = value
        q = view(eigen.VR, :, index[])
        # The first step of the secant has no slope: it goes to a second start.
        y = slope === nothing ?
            point.Γ * (1 + min(1, minimum(abs2, point.κ) / abs2(point.Γ)) / 1000) :
            point.Γ - μ / slope
        slope === nothing || (miss = abs(y - point.Γ) / abs(point.Γ))
        converged = miss <= rtol && norm(M * q) <= rtol * scale(q, point.Γ)
        (converged || isnan(miss)) && break
        before = (; point.Γ, μ)
        trial = atsheet(point, y, bulk)
    end
    (; Γ) = point
    null = [n
            for n in axes(eigen.VR, 2)
            if abs(eigen.W[n]) <= sqrt(rtol) * scale(view(eigen.VR, :, n), Γ)]
    q = converged ? eigen.VR[:, null] * (eigen.VR[:, null] \ start.q) : start.q
    return (; converged, point = (; point..., q, start.λ), miss, evaluations)
end

"""
    atsheet(p, y, bulk)

Return the sample of a step of the search of a [`root`](@ref) from the point `p` toward the
longitudinal wavenumber `y`, at the same frequency. With ``\\Delta = \\Gamma_x (y - \\Gamma_x)``
at `p`, the step goes in ``\\Gamma_x^2`` by ``2 \\Delta`` where ``|\\kappa|`` of both media is
at least ``|\\Gamma_x|``. Otherwise it goes by ``-\\Delta / \\kappa`` in the signed
``\\kappa`` of the medium nearer to its branch point, at most half of ``|\\kappa|``.

The transverse wavenumbers are continued along the path of the step (see
[`atsheet(::Function, ::NTuple{2, Complex})`](@ref)). A step is halved where its path passes
too near a branch point, or turns a wavenumber by a right angle or more, at most 40 times.

# Arguments

- `p`: the point, with its frequency `f` \\[Hz\\], the `media`, its longitudinal wavenumber
  `Γ` \\[1/m\\] and the transverse wavenumbers `κ` of the two media \\[1/m\\].
- `y`: the longitudinal wavenumber toward which the step goes \\[1/m\\].
- `bulk`: ``\\gamma^2`` of each medium \\[1/m²\\].

# Returns

- `p` with the `Γ` and the `κ` of the end of the step, or `nothing` where no step has a path.
"""
function atsheet(p::NamedTuple, y::Complex, bulk::NTuple{2, Complex})
    (; Γ, κ) = p
    t = argmin(abs2.(κ))
    near = abs2(κ[t]) < abs2(Γ)
    increment = -Γ * (y - Γ) / κ[t]
    dκ = min(1, abs(κ[t]) / (2 * abs(increment))) * increment
    for halving in 0:40
        factor = oftype(abs(Γ), 2)^(-halving)
        g = near ? sqrt(Γ^2 - factor * dκ * (2 * κ[t] + factor * dκ)) :
            sqrt(Γ^2 + 2 * factor * Γ * (y - Γ))
        κ′ = atsheet(κ) do u
            return (; bulk,
                w = near ? bulk[t] - (κ[t] + u * factor * dκ)^2 :
                    (1 - u) * Γ^2 + u * g^2)
        end
        κ′ === nothing || any(<=(0), real.(conj.(κ) .* κ′)) ||
            return (; p..., Γ = g, κ = κ′)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Continue one mode of `state` to the frequency `f` from its accepted points in
`state.eigentracking.previous`, and add its root there to them on acceptance. The
[`root`](@ref) is sought from the point of the [`predictor`](@ref) of the mode.

A root that converged is accepted where its vector is independent of those of the modes
accepted at `f` whose roots lie within ``\\sqrt{\\mathrm{rtol}}`` of it: the largest entry of
its difference from its projection on their vectors exceeds ``\\sqrt{\\mathrm{rtol}}`` of its
own largest entry. For a mode with an accepted point, these also hold.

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
equivalent earth of that frequency as its media. The eigenpairs of `Y Z` of the pair of
[`regular!`](@ref) there are continued by the formula of the slot `modes` from
`state.eigentracking.eigenpairs`, which holds the eigenpair of each mode at its last accepted
point, and on acceptance the mode's own replaces its column there.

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
    (; earth) = buffers
    (; rtol, step_rtol, max_evals, max_halvings) = options
    C = Complex{T}
    k = state.k
    Z₀, Y₀ = regular!(state, f, media)
    eigenpairs = formulation.modes(Y₀ * Z₀, eigentracking.eigenpairs[],
        C(im * (2 * π * f)))
    start = predictor(state, previous[mode], eigenpairs, mode)
    found = start === nothing ? nothing : root(state, start; rtol, max_evals)
    if options.trace
        found === nothing || (trace.evaluations[mode, k] += found.evaluations)
        trace.halvings[mode, k] = max(trace.halvings[mode, k], depth)
    end
    if found !== nothing && found.converged
        # The columns of V are the vectors of the modes accepted at f on the same root, within
        # √rtol.
        (; q) = found.point
        Γ² = found.point.Γ^2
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
            point = found.point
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

Compute the next frequency of the problem by the modes of the line. [`roots!`](@ref) writes
the propagation constants and the current vectors of the modes into the roots of `state`.
Each current vector takes a largest entry of one. Where entries share the largest modulus, as
on a symmetric line, the first of them is the one.

Under a ``\\Gamma_x`` prescribed to the earth formulas, `Z` and `Y` are the pair of the state
there, and the pair does not depend on the labels of the modes. Where none is prescribed, the
modes form the pair, by [`phase!`](@ref).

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
    (; problem, formulation, buffers, options, trace, valid, roots) = state
    k = state.k += 1
    if options.trace
        trace.relative_step[:, k] .= T(Inf)
        trace.evaluations[:, k] .= 0
        trace.halvings[:, k] .= 0
    end
    accepted = roots!(state, Γx(formulation), problem.frequencies[k],
        (first(problem.earth.layers), buffers.earth.equivalent[k]))
    options.trace && (trace.accepted[:, k] .= accepted)
    for mode in eachindex(accepted)
        accepted[mode] || continue
        q = view(roots.Ti, :, mode, k)
        largest = maximum(abs, q)
        q ./= q[findfirst(x -> abs(x) >= (1 - 1e-10) * largest, q)]
    end
    valid[k] = Γx(formulation) !== () || phase!(state) !== nothing
    return state
end

"""
    roots!(state, prescribed, f, media)

Write the propagation constants ``\\Gamma`` and the current vectors of the modes at the
frequency `f` into the roots of `state`, at its index `state.k`.

Where no ``\\Gamma_x`` is prescribed, they are roots of the modal equation. Each mode is
continued on its own from its accepted points by [`step!`](@ref). A mode that the loop did not
accept has NaN in the roots. Roots that lie within ``\\sqrt{\\mathrm{rtol}}`` of each other
form a cluster, whose vectors are the projections of the predicted ones. With the residues in
blocks on the cluster, the pair of [`phase!`](@ref) does not depend on that basis.

Under a prescribed ``\\Gamma_x``, the modes are the eigenpairs of `Y Z`, with `Z` and `Y` the
pair of the state there, which the method writes into the arrays of the record. They are
continued from those of the frequency before by the formula of the slot `modes`. Each
eigenpair is a mode, accepted.

At the first frequency, the eigenpairs of `Y Z` from which the modes are continued are those
of the formula on the basis of `state.eigentracking` (see [`Modes`](@ref)).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula of
  [`Modes`](@ref) in its slot `modes`.
- `prescribed`: the ``\\Gamma_x`` of the formulation: `()` for none, a number \\[1/m\\], or
  the medium whose propagation constant it is.
- `f`: frequency \\[Hz\\] of index `state.k` of the problem.
- `media`: the air and the equivalent earth at `f`.

# Returns

- Whether each mode is accepted.
"""
function roots! end

function roots!(state::Computation{<:Any, T}, ::Tuple{}, f, media) where {T <: Real}
    (; formulation, roots, eigentracking, k) = state
    if k == 1
        Z₀, Y₀ = regular!(state, f, media)
        eigentracking.eigenpairs[] = formulation.modes(Y₀ * Z₀, eigentracking.basis)
    end
    Γ, Ti = view(roots.Γ, :, k), view(roots.Ti,:,:,k)
    Γ .= Complex{T}(NaN, NaN)
    Ti .= Complex{T}(NaN, NaN)
    accepted = falses(length(Γ))
    for mode in eachindex(Γ)
        accepted[mode] = step!(state, mode, f, media, 0)
        accepted[mode] || continue
        point = last(eigentracking.previous[mode])
        Γ[mode] = point.Γ
        Ti[:, mode] .= point.q
    end
    return accepted
end

function roots!(state::Computation{<:Any, T}, prescribed, f, media) where {T <: Real}
    (; formulation, roots, trace, options, eigentracking, k) = state
    s = Complex{T}(im * (2 * π * f))
    Z, Y = view(state.Z,:,:,k), view(state.Y,:,:,k)
    state(Z, Y, (; f, media, Γ = Complex{T}(Γx(prescribed, s)), κ = ()))
    A = Y * Z
    k == 1 && (eigentracking.eigenpairs[] = formulation.modes(A, eigentracking.basis))
    modes = formulation.modes(A, eigentracking.eigenpairs[], s)
    eigentracking.eigenpairs[] = modes
    options.trace && (trace.relative_step[:, k] .= 0)
    view(roots.Γ, :, k) .= sqrt.(modes.values)
    view(roots.Ti,:,:,k) .= modes.vectors
    return trues(length(modes.values))
end

"""
$(TYPEDSIGNATURES)

Return the regular pair of the frequency `f`, the series impedances and the shunt admittances
at ``\\Gamma_x = 0``, with the inverse of the admittances, and leave `state` at `f`. The pair
is computed once for each frequency, into the arrays of the search, `search` in the buffers.
Their first slot stores the pair of the frequency of index `state.k` of the problem, and the
second that of a halving. The first serves the returns to its frequency after each halving,
where the state takes the frequency again by [`stepfrequency!`](@ref).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula of
  [`Modes`](@ref) in its slot `modes`.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at `f`.

# Returns

- `Z₀` \\[Ω/m\\], `Y₀` \\[S/m\\] and `P₀`, the inverse of `Y₀` \\[Ω·m\\], views of the slot.
"""
function regular!(state::Computation{<:Any, T}, f::Real, media) where {T <: Real}
    (; search, M_r, pivots, identity) = state.buffers
    j = f == state.problem.frequencies[state.k] ? 1 : 2
    Z₀, Y₀, P₀ = view(search.Z₀,:,:,j), view(search.Y₀,:,:,j), view(search.P₀,:,:,j)
    if search.f[j] != f
        state(Z₀, Y₀, (; f, media, Γ = zero(Complex{T}), κ = ()))
        copyto!(M_r, Y₀)
        ldiv!(P₀, factorize!(M_r, pivots), identity)
        search.f[j] = f
    elseif state.f != f
        # The pair is held, but a halving left the state at its own frequency.
        stepfrequency!(state, f, media)
    end
    return Z₀, Y₀, P₀
end
