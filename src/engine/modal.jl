# The modal matrix at a point of the modal solve. A formula that computes its term directly
# writes that method beside its fill, as `:martins2026` does.

# A formula's term of the modal equation from its two entries, `Z − (Γx²/s) P`.
function modal!(f::EarthReturn.Formula, M, buffers, input::CoaxialInput, sample, s)
    evaluate!(f, buffers, input, sample, s)
    for j in eachindex(input.radius), i in eachindex(input.radius)

        M[i, j] = f(Val(:Z), i, j, buffers, input, sample, s) -
                  sample.Γ^2 / s * f(Val(:P), i, j, buffers, input, sample, s)
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the `sample` into `M`:

```math
M = Z - \\Gamma_x^2 Y^{-1}.
```

For the conductors of an untransposed line, with one earth formula for all pairs in both
earth slots, the matrix is the cable-internal term plus the formula's earth-return term by
[`modal!`](@ref):

```math
M_{ij} = Z_{\\mathrm{in},ij} - \\frac{\\Gamma_x^2}{s} P_{\\mathrm{in},ij} + M_{g,c_i c_j},
```

where ``M_g`` is the earth-return term of the cables, written into `buffers.Mg` by the
method of the formula, and ``c_i`` the cable of conductor ``i``. The matrix contains no
voltage of the earth. For any other line, the matrix is computed from `Z` and `Y` of the
state at the sample (see [`Computation`](@ref)). Where the frequency of the sample is not
that of `state`, the terms of the frequency are computed first by [`stepfrequency!`](@ref).

A point where the Sommerfeld integrals of the earth have no path lies outside their domain:
the integrals throw `DomainError` there, and the method returns `nothing`. The data of the
problem are checked before the loop of the modes, so that within it such an error is caused
by the point.

# Arguments

- `state`: computation of the coaxial formulation.
- `M`: destination of the order of the kept conductors \\[Ω/m\\].
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.

# Returns

- `M`, with computed entries \\[Ω/m\\], or `nothing` at a point outside the domain of the
  Sommerfeld integrals.
"""
function modal!(state::Computation{<:CoaxialFormulation, T}, M::AbstractMatrix,
        sample::NamedTuple)::Union{Nothing, AbstractMatrix} where {T <: Real}
    sample.f == state.f || stepfrequency!(state, sample.f, sample.media)
    (; formulation, buffers, input) = state
    (; Zin, Pin, Mg) = buffers
    s = Complex{T}(im * (2 * π * sample.f))
    w = sample.Γ^2
    formulas = (Tuple(formulation.earth_impedance)...,
        Tuple(formulation.earth_admittance)...)
    try
        # The map over the tuple of formulas unrolls, where `allequal` dispatches on each
        # formula at run time.
        if isempty(input.bundles) && isempty(input.eliminated) &&
           !formulation.options.transposition &&
           all(map(isequal(first(formulas)), formulas))
            modal!(first(formulas), Mg, buffers, input, sample, s)
            for (b, j) in enumerate(input.kept), (a, i) in enumerate(input.kept)

                M[a, b] = Zin[i, j] - w / s * Pin[i, j] + Mg[input.cable[i], input.cable[j]]
            end
        else
            (; Y, M_r, pivots, identity) = buffers
            state(M, Y, sample)
            copyto!(M_r, Y)
            ldiv!(Y, factorize!(M_r, pivots), identity)
            M .-= w .* Y
        end
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the `sample` into `M`, and its derivative in
``\\Gamma_x`` into `∂M`. The derivative is the Cauchy integral of the modal matrix on
a circle of radius ``\\rho`` about ``\\Gamma_x``, by the trapezoidal rule on ``N`` points:

```math
\\frac{\\partial \\mathbf M}{\\partial \\Gamma_x} \\approx \\frac{1}{N \\rho}
\\sum_{k=0}^{N-1} \\mathbf M\\left(\\Gamma_x + \\rho \\, e^{\\mathrm{j} \\theta_k}\\right)
e^{-\\mathrm{j} \\theta_k}, \\qquad \\theta_k = \\arg \\Gamma_x + \\frac{2 \\pi k}{N}, \\qquad
\\rho = \\min\\left(\\frac{|\\Gamma_x|}{10^4}, \\frac{R}{8}\\right),
```

where ``R`` is the distance of ``\\Gamma_x`` from the nearest branch point ``\\pm \\gamma_m``,
at which ``\\kappa_m`` vanishes. The error of the sum falls as ``(\\rho / R)^N``, and at
``N = 2`` the sum is the central difference of step ``\\rho e^{\\mathrm{j} \\arg \\Gamma_x}``.

The method evaluates the sum at ``N = 2, 4, 8, 16`` on nested points. It stops where two
successive sums agree entry by entry within the square root of `rtol` of `options`, the
tolerance of a root. Where no two agree, `∂M` is the sum on 16 points. The modal matrix at
each point is written into `buffers.M`, which must be an array other than `M`. Each point is
the sample of [`atsheet`](@ref), with for each medium the root of
``\\kappa^2 = \\gamma^2 - \\Gamma_x^2`` nearer to its transverse wavenumber at the sample.

# Arguments

- `state`: computation of the coaxial formulation. Its options have `rtol`.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `∂M`: destination of the derivative \\[Ω\\].
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.

# Returns

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`. Where one of its
  points lies outside the domain of the Sommerfeld integrals, `nothing`.
"""
function modal!(state::Computation{<:CoaxialFormulation}, M::AbstractMatrix,
        ∂M::AbstractMatrix, sample::NamedTuple)::Union{Nothing, AbstractMatrix}
    sample.f == state.f || stepfrequency!(state, sample.f, sample.media)
    (; buffers, options) = state
    (; earth) = buffers
    Γ = sample.Γ
    near = sample.κ
    R = minimum(1:2) do t
        γ = sqrt(earth.γ²[t])
        return min(abs(Γ - γ), abs(Γ + γ))
    end
    ρ = min(abs(Γ) / 10000, R / 8)
    # The modal matrix at each point goes to `buffers.M`, as in a search. `∂M` sums the
    # points so far, and `M` holds the derivative from the last N until the center.
    Mk = buffers.M
    ∂M .= 0
    M .= 0
    for N in (1, 2, 4, 8, 16)
        # The points of N not among those of N / 2: the angles in the order of bit reversal.
        for k in (N ÷ 2):(N - 1)
            θ = angle(Γ) + π * (bitreverse(UInt8(k)) >> 4) / 8
            modal!(state, Mk, atsheet(state, (Γ + ρ * cis(θ))^2, near)) === nothing &&
                return nothing
            ∂M .+= Mk .* cis(-θ)
        end
        agree = all(eachindex(M)) do i
            return abs(∂M[i] / (N * ρ) - M[i]) <= sqrt(options.rtol) * abs(∂M[i]) / (N * ρ)
        end
        M .= ∂M ./ (N * ρ)
        agree && break
    end
    ∂M .= M
    return modal!(state, M, sample)
end

"""
    atsheet(state, w, near)

Return the sample at the point ``\\Gamma_x^2 = w`` of the frequency of `state`: the
longitudinal wavenumber ``\\Gamma_x = \\sqrt{w}``, and for each medium the root of

```math
\\kappa^2 = \\gamma^2 - w
```

nearer in direction to its transverse wavenumber in `near`. The root is the continuation of
the wavenumber of the medium from `near` across the cut of the square root. The directions
of a bound mode are ``1 - \\mathrm{j}`` for the air and ``1 + \\mathrm{j}`` for the earth.
The roots nearer to them are ``(1 - \\mathrm{j}) \\sqrt{\\mathrm{j} \\kappa^2 / 2}`` and
``(1 + \\mathrm{j}) \\sqrt{-\\mathrm{j} \\kappa^2 / 2}``. Their cuts lie on the positive and
on the negative imaginary axis of ``\\kappa^2``.

The continuation of a mode across the frequency takes the end of its path from this method
(see [`atsheet(::Computation, ::Complex, ::NamedTuple)`](@ref)). The coaxial formulation evaluates the points of the
contour of its derivative at the samples of this method (see [`modal!`](@ref)).

The run of the finite-element formulation reads ``\\Gamma_x`` and the transverse wavenumbers
of its sample. In its native files, the sheet of each medium is selected from those
wavenumbers, and the layers that damp the field at the edges of the domain are sized from
them. The run solves its derivative at the constant transverse wavenumbers of its sample.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation at its frequency,
  with the record `earth` of its buffers filled.
- `w`: the point ``\\Gamma_x^2`` \\[1/m²\\].
- `near`: a transverse wavenumber of each medium, or a direction \\[1/m\\].

# Returns

- The sample of the frequency `f` and the `media` of `state`, with the longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` of the two media \\[1/m\\].
"""
function atsheet(state::Computation, w::Complex, near)
    (; γ²) = state.buffers.earth
    κ = map((1, 2)) do t
        root = sqrt(γ²[t] - w)
        return real(nominal(root) * conj(nominal(near[t]))) < 0 ? -root : root
    end
    return (f = state.f, media = state.media, Γ = sqrt(w), κ)
end

"""
    atsheet(state, w, p)

Return the sample at the point ``\\Gamma_x^2 = w`` of the frequency of `state`, with the
transverse wavenumbers continued across the frequency from those of the point `p` of another
frequency. Along the path the ``\\gamma^2`` of each medium is scaled from its value at the
frequency of `state` as that of a medium of constant properties, its real part by the square
and its imaginary part by the ratio of the frequencies. The path is straight in the
``\\kappa^2`` of one medium, from its value at `p` to the root at `w` nearer in direction to
that of `p` (see [`atsheet(::Computation, ::Complex, ::Any)`](@ref)). That medium is the
earth where its transverse wavenumber is the smaller at both ends, and the air otherwise. The
wavenumber of the other medium is continued along the path (see
[`atsheet(::Function, ::NTuple{2, Complex})`](@ref)).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation at its frequency,
  with the record `earth` of its buffers filled.
- `w`: the point ``\\Gamma_x^2`` \\[1/m²\\].
- `p`: a point of another frequency, with its frequency `f` \\[Hz\\] and the transverse
  wavenumbers `κ` of the two media \\[1/m\\].

# Returns

- The sample of the frequency `f` and the `media` of `state`, with the longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` of the two media \\[1/m\\].
  Where the path passes too near a branch point, or turns a wavenumber more than a right
  angle from that of `p`, `nothing`.
"""
function atsheet(state::Computation, w::Complex, p::NamedTuple)
    (; f) = state
    (; γ²) = state.buffers.earth
    C = eltype(γ²)
    target = atsheet(state, w, p.κ).κ
    t = argmin(abs2.(p.κ)) == argmin(abs2.(target)) == 2 ? 2 : 1
    κ = atsheet(p.κ) do u
        r = ((1 - u) * p.f + u * f) / f
        bulk = map(g -> C(real(g) * r^2, imag(g) * r), (γ²[1], γ²[2]))
        return (; bulk, w = bulk[t] - ((1 - u) * p.κ[t]^2 + u * target[t]^2))
    end
    (κ === nothing || any(i -> real(conj(p.κ[i]) * κ[i]) <= 0, 1:2)) && return nothing
    return (; f, media = state.media, Γ = sqrt(w), κ)
end

"""
    roots(f, x₀, P, formulation; rtol, max_evals)

Return a zero of `f` by the method available for the evaluation of the formulation. Under
the coaxial formulation it is the [`secant`](@ref) method, from the two initial values of
`x₀`. The run of the finite-element formulation also returns the derivative, and the method
is [`newton`](@ref), from the first of them. `f` returns what the method uses, the value or
the value and its derivative.

# Arguments

- `f`: the function, or `nothing` where it has no value.
- `x₀`: the pair of initial values.
- `P`: the function that returns the iterate of a step. It returns `nothing` where the step
  has no iterate.
- `formulation`: coaxial or finite-element formulation.
- `rtol`: the largest relative step at a zero.
- `max_evals`: the largest number of evaluations of `f`.

# Returns

- The named tuple of [`secant`](@ref) or [`newton`](@ref).
"""
function roots end

function roots(f, x₀::Tuple, P, ::CoaxialFormulation; rtol, max_evals)
    return secant(f, x₀[1], x₀[2], P; rtol, max_evals)
end

roots(f, x₀::Tuple, P, ::FEM; rtol, max_evals) = newton(f, x₀[1], P; rtol, max_evals)

"""
    predictor(state, previous, eigenpairs, mode)

Return the point predicted for one mode at the frequency of `state`, from the accepted points
of the mode, the last two at most: the sample there, with the current vector of the mode and
its eigenvalue ``\\lambda^0`` of `Y Z`, where `Y` and `Z` are the pair at
``\\Gamma_x = 0``. The search of the mode starts there (see [`root`](@ref)).

- With no point, the mode is its eigenpair of `Y Z`, the eigenvalue ``\\lambda^0`` with its
  vector. The transverse wavenumbers are continued from ``\\Gamma_x = 0`` around the branch
  point of the air, then out of its loop, on the sheet of a bound mode, whose directions are
  ``1 - \\mathrm{j}`` for the air and ``1 + \\mathrm{j}`` for the earth (see
  [`atsheet`](@ref)). The path leaves that branch point at the scale ``d`` of its loop, with
  stops at ``2^n d`` along its last leg.
- With one point, at ``f_1``, ``\\Gamma^2`` scales with the eigenvalue of `Y Z` of the mode,

  ```math
  \\Gamma^2 = \\Gamma_1^2 \\frac{\\lambda^0(f)}{\\lambda^0(f_1)},
  ```

  where no other eigenvalue of `Y Z` lies within ``10^{-3}`` of ``\\lambda^0(f)``. Where one
  does, ``\\Gamma^2 = \\lambda^0(f)``. The vector is that of the point.
- With two points, at ``f_1 < f_2``, the law is that of the medium whose ``\\gamma^2`` lies
  nearer to ``\\Gamma^2`` at the second point. Near the ``\\gamma_2^2`` of the earth, the
  distance at each point is ``d = \\kappa^2 = \\gamma_2^2 - \\Gamma^2``, from its transverse
  wavenumber, and it obeys a power law of the frequency through the two points,

  ```math
  \\Gamma^2 = \\gamma_2^2 - d_2 \\left(\\frac{d_2}{d_1}\\right)^{\\log(f / f_2) / \\log(f_2 / f_1)},
  ```

  with ``\\gamma_2`` the propagation constant of the earth at ``f``. Across a decade the
  ratio of the law of one point can miss ``\\kappa^2`` by less. From points a fraction of a
  decade apart, as after a halving, it misses ``\\kappa^2`` by more than this law.

  Near the ``\\gamma_1^2`` of the air, the distance ``\\kappa^2 = \\gamma_1^2 - \\Gamma^2`` of
  ``\\Gamma^2`` from it, over its value at ``\\Gamma^2 = \\lambda^0``,
  ``\\gamma_1^2 - \\lambda^0``, follows the power law,

  ```math
  \\Gamma^2 = \\gamma_1^2 - \\left(\\gamma_1^2 - \\lambda^0\\right) c_2
  \\left(\\frac{c_2}{c_1}\\right)^{\\log(f / f_2) / \\log(f_2 / f_1)}, \\qquad
  c = \\frac{\\kappa^2}{\\gamma_1^2 - \\lambda^0},
  ```

  with ``\\kappa`` the transverse wavenumber of the air at each point and ``\\gamma_1`` the
  propagation constant of the air at its frequency. Far from the wavenumber of the air,
  ``c`` is the ratio of ``\\Gamma^2`` to ``\\lambda^0``. Near it, ``c`` varies with the
  departure of ``\\Gamma^2`` from ``\\gamma_1^2``. The law applies where no other eigenvalue of
  `Y Z` lies within ``10^{-3}`` of ``\\lambda^0(f)``. In a cluster, ``\\Gamma^2``
  itself follows the power law,
  ``\\Gamma_2^2 (\\Gamma_2^2 / \\Gamma_1^2)^{\\log(f / f_2) / \\log(f_2 / f_1)}``.

  The vector is extrapolated along the line through the two,
  ``\\mathbf q_2 + a (\\mathbf q_2 - \\mathbf q_1')``. Here ``a = (f - f_2) / (f_2 - f_1)``,
  at most 1 in modulus, and
  ``\\mathbf q_1' = \\mathbf q_1 (\\mathbf q_2^{\\mathsf H} \\mathbf q_2) /
  (\\mathbf q_2^{\\mathsf H} \\mathbf q_1)`` is the first vector at the scale and phase of
  the second. Where the extrapolated vector is at a right angle to the one before, the
  predicted vector is the last one.

With one point or two, the transverse wavenumbers of the predicted point are continued across
the frequency from those of the last point (see
[`atsheet(::Computation, ::Complex, ::NamedTuple)`](@ref)).

# Arguments

- `state`: computation of the coaxial or the finite-element formulation at the frequency,
  with the record `earth` of its buffers filled.
- `previous`: the accepted points of the mode, a tuple of at most two. Each is the sample at
  its root, the frequency `f` \\[Hz\\], the `media`, `Γ` \\[1/m\\] and the transverse
  wavenumbers `κ` \\[1/m\\] of the air and the earth, with the current vector `q` and the
  eigenvalue `λ` of `Y Z` \\[1/m²\\].
- `eigenpairs`: the `LinearAlgebra.Eigen` of `Y Z` at the frequency, in the order of the
  modes.
- `mode`: index of the mode.

# Returns

- The predicted point, of the form of those of `previous`, the start of the search. Where the
  path of the transverse wavenumbers passes too near a branch point, or turns them more than
  a right angle, `nothing`.
"""
function predictor end

function predictor(state::Computation, ::Tuple{}, eigenpairs::Eigen, mode::Integer)
    C = eltype(eigenpairs.values)
    (; γ²) = state.buffers.earth
    bulk = (γ²[1], γ²[2])
    λ⁰ = eigenpairs.values[mode]
    # From Γx = 0 around the branch point of the air, then out of its loop, each piece of the
    # last leg spanning a factor of two of the distance from the loop.
    d = min(-real(bulk[1]), imag(bulk[2]) / 4)
    turn = real(bulk[1]) - d
    P, Q = C(turn, d), C(real(λ⁰), imag(bulk[2]) / 2)
    L = abs(Q - P)
    stops = [zero(C); C(turn, -d); P;
             [P + (Q - P) * min(1, 2^n * d / L) for n in 1:ceil(Int, log2(max(L / d, 1)))];
             Q; λ⁰]
    κ = sqrt.(bulk)
    for (a, b) in zip(stops, Iterators.drop(stops, 1))
        κ = atsheet(t -> (; bulk, w = (1 - t) * a + t * b), κ)
        κ === nothing && return nothing
    end
    # The sheet of a bound mode: within a right angle of 1 - j for the air, 1 + j for the earth.
    (real((1 + im) * κ[1]) <= 0 || real((1 - im) * κ[2]) <= 0) && return nothing
    return (; f = state.f, media = state.media, Γ = sqrt(λ⁰), κ,
        q = eigenpairs.vectors[:, mode], λ = λ⁰)
end

function predictor(state::Computation, (p,)::Tuple{Any}, eigenpairs::Eigen, mode::Integer)
    λ⁰ = eigenpairs.values[mode]
    isolated = all(j -> j == mode || abs(eigenpairs.values[j] - λ⁰) > abs(λ⁰) / 1000,
        eachindex(eigenpairs.values))
    sample = atsheet(state, isolated ? p.Γ^2 * λ⁰ / p.λ : λ⁰, p)
    return sample === nothing ? nothing : (; sample..., p.q, λ = λ⁰)
end

function predictor(state::Computation, (p₁, p₂)::NTuple{2, Any}, eigenpairs::Eigen,
        mode::Integer)
    (; f) = state
    (; γ²) = state.buffers.earth
    a = clamp((f - p₂.f) / (p₂.f - p₁.f), -one(f), one(f))
    back = p₁.q .* (dot(p₂.q, p₂.q) / dot(p₂.q, p₁.q))
    λ⁰ = eigenpairs.values[mode]
    isolated = all(j -> j == mode || abs(eigenpairs.values[j] - λ⁰) > abs(λ⁰) / 1000,
        eachindex(eigenpairs.values))
    t = log(f / p₂.f) / log(p₂.f / p₁.f)
    c₁ = p₁.κ[1]^2 / (p₁.κ[1]^2 + p₁.Γ^2 - p₁.λ)
    c₂ = p₂.κ[1]^2 / (p₂.κ[1]^2 + p₂.Γ^2 - p₂.λ)
    sample = atsheet(state,
        argmin(abs2.(p₂.κ)) == 2 ? γ²[2] - p₂.κ[2]^2 * (p₂.κ[2]^2 / p₁.κ[2]^2)^t :
        isolated ? γ²[1] - (γ²[1] - λ⁰) * c₂ * (c₂ / c₁)^t : p₂.Γ^2 * (p₂.Γ^2 / p₁.Γ^2)^t, p₂)
    sample === nothing && return nothing
    return (; sample..., q = all(isfinite, back) ? p₂.q .+ a .* (p₂.q .- back) : p₂.q,
        λ = λ⁰)
end

"""
$(TYPEDSIGNATURES)

Write the series impedances and shunt admittances of the frequency of `state`, built from its
solved modes `step`: the modes transformed to the phase domain. With ``\\mathbf T`` the current
vectors, ``\\boldsymbol\\Lambda`` the propagation constants and ``\\mathbf N`` the residues
of the modes,

```math
\\mathbf Z = \\mathbf T^{-\\mathsf T} \\mathbf N \\boldsymbol\\Lambda \\mathbf T^{-1}, \\qquad
\\mathbf Y = \\mathbf T \\boldsymbol\\Lambda \\mathbf N^{-1} \\mathbf T^{\\mathsf T}, \\qquad
N_{ab} = -\\frac{1}{2} \\mathbf q_a^{\\mathsf T}
\\frac{\\partial \\mathbf M}{\\partial \\Gamma}(\\Gamma_a) \\mathbf q_b,
```

symmetrized, for modes ``a`` and ``b`` whose ``\\Gamma^2`` agree within ``\\sqrt{\\mathrm{rtol}}``,
and zero otherwise, where ``\\mathbf M`` is the modal matrix of [`modal!`](@ref) with
``\\Gamma_x = \\Gamma``. Distinct roots have no entry between them, by the orthogonality of
their modes, ``\\mathbf q_a^{\\mathsf T} (\\mathbf M(\\Gamma_a) - \\mathbf M(\\Gamma_b))
\\mathbf q_b = 0``. The vectors of a root that several modes share are any basis of their
subspace. With the block of their residues, ``\\mathbf Z`` and ``\\mathbf Y`` do not depend on
that basis. Within ``\\sqrt{\\mathrm{rtol}}``, the error of such vectors, of order
``\\mathrm{rtol}`` over the distance of the roots, exceeds that of the block, of order the
distance.

The method of `modal!` with two destinations returns the derivative at the root, each medium
with the transverse wavenumber of the mode. The residue ``N_{mm}`` of a mode alone is its
characteristic impedance: series sources ``\\mathbf V_0`` at one point of the infinite line
excite the current
``\\mathbf q_m (\\mathbf q_m^{\\mathsf T} \\mathbf V_0) e^{-\\Gamma_m x} / (2 N_{mm})`` in
it.

The method reads the root and the current vector of each mode from the roots of the
frequency, where a mode that the loop did not accept has NaN (see [`step!`](@ref)). The modes
do not form a pair where:

- the loop did not accept a mode,
- the real or the imaginary part of a ``\\Gamma_m`` is not positive,
- a mode has net current, and
  ``-\\operatorname{Im}(\\Gamma_m^2 / \\gamma_2^2) > 2.5``.

The method then returns `nothing`. A mode has net current where the sum of its current
vector exceeds ``10^{-6}`` of its norm. ``\\gamma_2`` is the propagation constant of the
earth.

A bare conductor in the earth has the resistance ``R``, the inductance ``L`` and the
conductance ``G`` to the earth per unit length. At the angular frequency ``\\omega``,
``\\Gamma^2 \\approx (R + \\mathrm{j} \\omega L) G`` and
``\\mathrm{j} \\omega L G \\approx \\gamma_2^2``. Then
``\\Gamma^2 / \\gamma_2^2 \\approx 1 - \\mathrm{j} R / \\omega L``, and the condition is a
comparison of ``R / \\omega L``, the resistance over the reactance, with 2.5.

At low frequency the resistance exceeds the reactance, and the current flows out radially
along the line. A mode with net current then returns through remote earth, and its decay
rate changes along the line. Its root is not a propagation constant of the line. A mode
without net current, such as the odd mode of a symmetric pair, is a mode of the line. Its
field is confined between the conductors.

The modulus of ``\\Gamma^2 / \\gamma_2^2`` is also large for a mode slower than the wave of
the earth. The coaxial mode of a cable is one, above the relaxation frequency of an earth
whose permittivity is below that of the insulation. The imaginary part of its ratio is
positive or small, so that the condition does not hold and the mode forms its pair.

# Arguments

- `state`: computation at its frequency `k`, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled,
  the roots of the frequency written, and the last accepted point of each mode, at the
  frequency, in `eigentracking.previous`. Before the pair, the arrays of the series impedances
  and the shunt admittances of the frequency store the modal matrix at a root and its
  derivative.

# Returns

- `Z` of the frequency, with computed entries \\[Ω/m\\], and `Y` of the frequency filled.
  Where the modes do not form a pair, `nothing`.
"""
function phase!(state::Computation{
        <:Any, T})::Union{Nothing, AbstractMatrix{Complex{T}}} where {
        T <: Real}
    (; k, buffers, options, roots, eigentracking) = state
    (; previous) = eigentracking
    Z, Y = view(state.Z,:,:,k), view(state.Y,:,:,k)
    Γ, Ti = view(roots.Γ, :, k), view(roots.Ti,:,:,k)
    # A mode that the loop did not accept has NaN, which fails the test.
    all(g -> real(g) > 0 && imag(g) > 0, Γ) || return nothing
    γ₂² = buffers.earth.γ²[2]
    for mode in eachindex(Γ)
        q = view(Ti, :, mode)
        -imag(Γ[mode]^2 / γ₂²) > 2.5 && abs(sum(q)) > 1e-6 * norm(q) && return nothing
    end
    N = zeros(Complex{T}, length(Γ), length(Γ))
    for mode in eachindex(Γ)
        p = last(previous[mode])
        # Where the modal matrix is not available, the modes do not form a pair.
        modal!(state, Z, Y, (; p.f, p.media, Γ = Γ[mode], p.κ)) === nothing &&
            return nothing
        # The residues of the modes that share its root, within √rtol, form one block.
        for other in eachindex(Γ)
            other == mode ||
                isapprox(last(previous[other]).Γ^2, p.Γ^2; rtol = sqrt(options.rtol)) ||
                continue
            N[mode, other] = -transpose(view(Ti, :, mode)) * Y * view(Ti, :, other) / 2
        end
    end
    N .= (N .+ transpose(N)) ./ 2
    V = transpose(inv(Ti)) * N
    Z .= V * Diagonal(Γ) / Ti
    Y .= Ti * Diagonal(Γ) / V
    return Z
end

"""
$(TYPEDSIGNATURES)

Return the computation of `problem` with its modes before its first frequency, with the
destinations of its record allocated. The arrays of the search of a root join its buffers
under `search`.

- `A`: the copy of the modal matrix that LAPACK overwrites.
- `eigen`: the eigendecomposition of `A`.
- `direction` and `index`: the right vector that the search follows, and its index.
- `Z₀` and `Y₀`: the pairs at ``\\Gamma_x = 0`` of two frequencies, in two slots, and `P₀` the
  inverses of `Y₀`. The first slot stores the pair of the frequency of index `k` of the
  problem, the second that of a halving.
- `f`: those frequencies \\[Hz\\], NaN before the first.

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `input`: numerical input of the formulation.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: preallocated arrays of the formulation, with the modal matrix `M` and its
  derivative `∂M`, which the search writes.
- `options`: backend controls, with those of the loop of the modes.

# Returns

- A [`Computation`](@ref) with `k = 0`.
"""
function Computation(problem::LineParametersProblem{T}, input,
        formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}},
        buffers, options::ComputationOptions) where {T <: Real}
    C = Complex{T}
    m = size(buffers.M, 1)
    nf = length(problem.frequencies)
    Z = Array{C, 3}(undef, m, m, nf)
    Y = Array{C, 3}(undef, m, m, nf)
    roots = (Γ = Matrix{C}(undef, m, nf), Ti = Array{C, 3}(undef, m, m, nf))
    # The steps of the loop, mode × frequency, where the computation keeps them.
    shape = options.trace ? (m, nf) : (0, 0)
    trace = (relative_step = Matrix{T}(undef, shape), evaluations = zeros(Int, shape),
        halvings = zeros(Int, shape), accepted = falses(shape))
    # The last accepted points of each mode, a tuple of at most two. A point is the sample at
    # its root, the frequency, the media, Γ and the transverse wavenumbers of the air and the
    # earth, with its current vector and the eigenvalue of `Y Z` of the mode. A mode that the
    # loop did not accept at a frequency restarts at the next.
    media = (first(problem.earth.layers), buffers.earth.equivalent[1])
    P = @NamedTuple{f::T, media::typeof(media), Γ::C, κ::NTuple{2, C}, q::Vector{C}, λ::C}
    # The real basis of the discrete Fourier transform, the cosines and the sines: the current
    # vectors of the modes of a transposed line. Each order j has its cosine, and its sine
    # where that is not zero. A line without the transposition has no such basis.
    basis = zeros(T, m, formulation.options.transposition ? m : 0)
    for (column, q) in enumerate(eachcol(basis))
        j = column ÷ 2
        q .= (column > 1 && isodd(column) ? sin : cos).(2π * j .* (0:(m - 1)) ./ m)
        q ./= norm(q)
    end
    eigentracking = (; basis, eigenpairs = Ref{Eigen{C, C, Matrix{C}, Vector{C}}}(),
        previous = Union{Tuple{}, Tuple{P}, NTuple{2, P}}[() for _ in 1:m])
    A = zeros(C, m, m)
    search = (; A, eigen = EigenWs(A; lvecs = true, rvecs = true), direction = zeros(C, m),
        index = Ref(0), Z₀ = zeros(C, m, m, 2), Y₀ = zeros(C, m, m, 2),
        P₀ = zeros(C, m, m, 2), f = fill(T(NaN), 2))
    return Computation(
        formulation, problem, options, input, merge(buffers, (; search)), Z, Y,
        trace, roots, falses(nf), eigentracking, 0, zero(T), media)
end

"""
$(TYPEDSIGNATURES)

Check the controls of the loop of the modes in the options of a computation by a formulation
with modes. The caps `max_evals` and `max_halvings` are the largest numbers of evaluations
of the modal matrix in one search and of halvings of one frequency step. The tolerances
`rtol` and `step_rtol` are relative, of a solved root and of a frequency step. Where no
``\\Gamma`` is prescribed in the formulation, the method also checks that the formula of its
slot `modes` applies to the loop by which it is solved (see [`Modes`](@ref)).

# Arguments

- `options`: computation options of the backend, with the controls of the loop.
- `formulation`: formulation with a formula of [`Modes`](@ref) in its slot `modes`.

# Returns

- `options`, unchanged.

# Errors

- Throws `ArgumentError` for `max_evals` below 1 or `max_halvings` below 0.
- Throws `ArgumentError` for an `rtol` or a `step_rtol` that is not finite and positive.
- Throws `DomainError` for a formula other than `:fan2009` in the slot `modes` where no
  ``\\Gamma`` is prescribed in the formulation.
"""
function validate(options::ComputationOptions,
        formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}})
    options.max_evals >= 1 || throw(ArgumentError(
        "max_evals must be at least 1; received $(options.max_evals)"))
    options.max_halvings >= 0 || throw(ArgumentError(
        "max_halvings must be at least 0; received $(options.max_halvings)"))
    isfinite(options.rtol) && options.rtol > 0 || throw(ArgumentError(
        "rtol must be finite and positive; received $(options.rtol)"))
    isfinite(options.step_rtol) && options.step_rtol > 0 || throw(ArgumentError(
        "step_rtol must be finite and positive; received $(options.step_rtol)"))
    Γx(formulation) === () && validate(formulation.modes, ())
    return options
end

"""
$(TYPEDSIGNATURES)

Return `options` unchanged: a coaxial formulation without modes has no loop of the modes, and
none of its controls applies.
"""
validate(options::ComputationOptions, ::CoaxialFormulation{Tuple{}}) = options

"""
$(TYPEDSIGNATURES)

Return the line parameters of the problem of `state` with its modes, the last step of
[`compute`](@ref) on either backend. The slot `modes` of the formulation contains the formula
by which the modes are continued from one frequency to the next. [`step!`](@ref) computes the
frequencies that remain, finds the roots and writes `Z` and `Y`. The terminals of the record
are those kept by the reductions of the formulation.

# Arguments

- `state`: computation of the coaxial or the finite-element formulation, with a formula
  of [`Modes`](@ref) in its slot `modes`. The loop of the modes reads five of its options.
  - `max_evals`: the largest number of evaluations of the modal matrix in one search.
  - `rtol`: the largest relative step of a solved ``\\Gamma^2`` at its root. The step is
    relative to its distance from the nearer of the ``\\gamma^2`` of the air and of the earth.
    It is also the largest residual of the modal equation at an accepted mode, relative to
    its terms.
  - `step_rtol`: the largest distance of a mode from its predictor in an accepted step.
  - `max_halvings`: the largest number of halvings of the step of a mode.
  - `trace`: whether the record includes the steps of the loop.

# Returns

- A [`PropagationParameters`](@ref) record. Its `roots` cover every frequency of `problem`,
  with the roots that the loop accepted, and NaN for a mode that it did not. Under a
  prescribed ``\\Gamma_x`` every mode is an eigenpair of `Y Z`, accepted or not. Its `parameters`,
  `Yc` and `H` cover the frequencies where the modes form the pair, all of them under a
  prescribed ``\\Gamma_x``. The arrays of the trace of `parameters` are empty. Under the
  option `trace`, the steps of the loop are recorded in its own trace.
"""
function solve!(state::Computation{
        <:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <:
                                                                                       Real}
    (; problem, formulation, Z, Y, roots, trace, valid) = state
    while state.k < length(problem.frequencies)
        step!(state)
    end
    C = Complex{T}
    empty = Array{C, 3}(undef, 0, 0, 0)
    parameters = LineParameters{T}(Z[:, :, valid], Y[:, :, valid],
        problem.frequencies[valid], reductions(problem.system, formulation.options).terminals,
        convert(T, problem.system.line_length), formulation,
        (Z = empty, P = empty, Zin = empty, Pin = empty, Zg = empty, Pg = empty))
    return PropagationParameters(parameters, problem.frequencies, roots, trace)
end
