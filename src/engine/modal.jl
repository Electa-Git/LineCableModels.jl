# The modal matrix at a point of the modal solve. A formula that computes its term directly
# writes that method beside its fill, as `:martins2026` does.

# A formula's term of the modal equation from its two entries, `Z − (Γx²/s) P`.
function modal!(f::EarthReturn.Formula, M, buffers, input::CoaxialInput, media, s)
    to_buffer!(f, buffers, input, media, s)
    for j in eachindex(input.radius), i in eachindex(input.radius)

        M[i, j] = f(Val(:Z), i, j, buffers, input, media, s) -
                  buffers.Γx[]^2 / s * f(Val(:P), i, j, buffers, input, media, s)
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`:

```math
M = Z - \\Gamma_x^2 Y^{-1}.
```

The matrix of a line can be that of its conductors, untransposed, under one earth formula in
every earth place. It is then the cable-internal term plus the formula's earth-return term by
[`modal!`](@ref):

```math
M_{ij} = Z_{\\mathrm{in},ij} - \\frac{\\Gamma_x^2}{s} P_{\\mathrm{in},ij} + M_{g,c_i c_j},
```

where ``M_g`` is the earth-return term of the cables, which the formula writes into
`buffers.Mg`, and ``c_i`` the cable of conductor ``i``. No voltage of the earth enters. Any
other line takes `Z` and `Y` of [`solve!`](@ref) at the point.

A point where the Sommerfeld integrals of the earth have no path lies outside their domain:
the integrals throw `DomainError` there, and the method returns `nothing`. The problem's data
pass their checks before the loop of the modes, so that within it such an error comes from
the point.

# Arguments

- `formulation`: formulas and formulation controls.
- `M`: destination of the order of the kept conductors \\[Ω/m\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled
  and the point set.
- `input`: numerical cable geometry and reduction indices.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls, of which the coaxial formulas read none.

# Returns

- `M`, with computed entries \\[Ω/m\\], or `nothing` at a point outside the domain of the
  Sommerfeld integrals.
"""
function modal!(formulation::CoaxialFormulation, M::AbstractMatrix, buffers,
        input::CoaxialInput, media, s, options)::Union{Nothing, AbstractMatrix}
    (; Zin, Pin, Mg) = buffers
    w = buffers.Γx[]^2
    places = (Tuple(formulation.earth_impedance)..., Tuple(formulation.earth_admittance)...)
    try
        if isempty(input.bundles) && isempty(input.eliminated) &&
           !formulation.options.transposition && allequal(places)
            modal!(first(places), Mg, buffers, input, media, s)
            for j in eachindex(input.cable), i in eachindex(input.cable)

                M[i, j] = Zin[i, j] - w / s * Pin[i, j] + Mg[input.cable[i], input.cable[j]]
            end
        else
            Y = similar(M)
            solve!(M, Y, formulation, buffers, input, media, s, options)
            M .-= w .* inv(Y)
        end
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`, and its derivative
in ``\\Gamma_x`` into `∂M`. The derivative is the Cauchy integral of the modal matrix on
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

The method takes ``N = 2, 4, 8, 16`` on nested points. It stops where two successive sums
agree entry by entry within the square root of `rtol` of `options`, the tolerance of a root.
Where none agree, `∂M` is the sum on 16 points. The modal matrix at each point goes to
`buffers.M`, which `M` must not be. At each of the points, [`to_buffer!`](@ref) gives each medium the root of
``\\kappa^2 = \\gamma^2 - \\Gamma_x^2`` nearer to its transverse wavenumber at the point.

# Arguments

- `formulation`: formulas and formulation controls.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `∂M`: destination of the derivative \\[Ω\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled
  and the point set.
- `input`: numerical cable geometry and reduction indices.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls, with `rtol`.

# Returns

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`. Where one of its
  points lies outside the domain of the Sommerfeld integrals, `nothing`.
"""
function modal!(formulation::CoaxialFormulation, M::AbstractMatrix, ∂M::AbstractMatrix,
        buffers, input::CoaxialInput, media, s, options)::Union{Nothing, AbstractMatrix}
    (; earth) = buffers
    Γ = buffers.Γx[]
    near = (earth.κ[1], earth.κ[2])
    R = minimum(1:2) do t
        γ = sqrt(earth.ẑ[t] * earth.ŷ[t])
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
            to_buffer!(formulation, buffers, (Γ + ρ * cis(θ))^2, near)
            modal!(formulation, Mk, buffers, input, media, s, options) === nothing &&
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
    buffers.Γx[] = Γ
    earth.κ .= near
    return modal!(formulation, M, buffers, input, media, s, options)
end

"""
    modes(prescription, formulation, Z, Y, buffers, input, media, s, predicted, κ, pending,
        radius, options)

Return the candidates for the modes of the line at one frequency, continued from the
predicted ones. A mode is a root ``\\Gamma^2`` of the modal equation

```math
\\mathbf D(\\Gamma^2) \\mathbf q = \\left(\\mathbf Z(\\Gamma_x) -
\\Gamma^2 \\mathbf Y(\\Gamma_x)^{-1}\\right) \\mathbf q = 0
```

with its current vector ``\\mathbf q``, in the order of the predicted ones. The prescription
of the earth formulas gives ``\\Gamma_x``. Under a value or a medium, `Z` and `Y` do not depend
on ``\\Gamma``. The modes are then the eigenpairs of `Y Z` at the point, which the loop wrote
into `Z` and `Y`. The formula of the slot `modes` continues every one of them. Where the
earth formulas prescribe none, ``\\Gamma_x = \\Gamma``, and [`root`](@ref) seeks each pending
mode from its predictor, within its radius.

Each candidate comes with the residual ``\\mathbf D(\\Gamma^2) \\mathbf q`` of the equation,
undeflated, on the vector that the mode keeps. The loop measures it against the terms of
``\\mathbf D`` before they cancel.

# Arguments

- `prescription`: `()` for none, a number \\[1/m\\], or the [`EarthLayer`](@ref) of a medium.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `Z`: series impedances at the point of the prescription, or at zero \\[Ω/m\\].
- `Y`: shunt admittances at that point \\[S/m\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled
  and the point of the prescription set.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `predicted`: the `LinearAlgebra.Eigen` of the predicted ``\\Gamma^2`` \\[1/m²\\] and current
  vectors.
- `κ`: the predicted transverse wavenumbers \\[1/m\\], medium × mode.
- `pending`: whether the method seeks each mode. Under a prescription, the formula continues
  every eigenpair.
- `radius`: the largest distance of the search of each mode from its predictor \\[1/m²\\].
  Under a prescription, not read.
- `options`: computation controls, with `max_evals`, `rtol` and `step_rtol`.

# Returns

- A named tuple of the candidates of the frequency, with these entries.
  - `modes`: the `Eigen` of ``\\Gamma^2`` and the current vectors.
  - `residual`: ``\\mathbf D(\\Gamma^2) \\mathbf q`` of each candidate \\[Ω/m\\], by conductor
    and mode. A mode not sought, or whose modal matrix is not available, has `Inf`.
  - `κ`: the transverse wavenumbers of each mode \\[1/m\\].
  - `relative_step`: the relative step of each search at its candidate, zero for an
    eigenpair, `Inf` where no search found a root.
  - `evaluations`: the evaluations of the modal matrix spent on each mode.
"""
function modes end

# Γ prescribed: the formula of the slot continues the eigenpairs of Y Z at the point.
function modes(::Union{Number, EarthLayer}, formulation::Union{CoaxialFormulation, FEM},
        Z, Y, buffers, input, media, s, predicted::Eigen{Complex{T}}, κ, pending, radius,
        options) where {T <: Real}
    m = length(predicted.values)
    E = formulation.modes(Y * Z, predicted, s)
    return (modes = E, residual = Z * E.vectors .- (Y \ E.vectors) .* transpose(E.values),
        κ, relative_step = zeros(T, m), evaluations = zeros(Int, m))
end

# None prescribed: Γx solved. `root` seeks each pending mode from its predictor, above the
# cut of the air. Where that search does not converge, a second search can cross the cut.
# The mode keeps the root nearer to its predictor. A mode within 1e-3 of one before it
# divides out the roots of that cluster.
#
# The modes of a cluster then take the vectors of the modal matrix at their root. The formula
# of the slot matches those vectors to their predicted ones. Last, a mode that did not
# converge, or that shares its root and vector with another, divides out the roots of all
# others. Its search runs above the cut and then across it, and the mode keeps a root that it
# finds. Every search stays within the radius of its predictor.
function modes(::Tuple{}, formulation::Union{CoaxialFormulation, FEM}, Z, Y, buffers,
        input, media, s, predicted::Eigen{Complex{T}}, κp, pending, radius,
        options) where {T <: Real}
    (; earth, M) = buffers
    (; rtol) = options
    m = length(predicted.values)
    C = Complex{T}
    wp = predicted.values
    γ₁² = earth.ẑ[1] * earth.ŷ[1]
    # A search that stays above the cut of the air starts above it.
    above = [imag(x) > 0 ? x : complex(real(x), max(abs(imag(x)), eps(T) * abs(x)))
             for x in wp]
    w = copy(wp)
    q = copy(predicted.vectors)
    miss = fill(T(Inf), m)
    κ = copy(κp)
    evaluations = zeros(Int, m)
    for mode in 1:m
        pending[mode] || continue
        taken = C[w[other]
                  for other in 1:(mode - 1)
                  if miss[other] <= rtol &&
                     abs(wp[other] - wp[mode]) <= abs(wp[mode]) / 1000]
        near = view(κp, :, mode)
        # A mode alone follows its eigenvalue, a member of a cluster divides out the roots
        # of the members before it.
        follow = isempty(taken) ? mode : taken
        found = root(formulation, buffers, input, media, s, predicted, mode, follow,
            above[mode], T(Inf), near, radius[mode], options)
        evaluations[mode] += found.evaluations
        if found.miss > rtol
            across = root(formulation, buffers, input, media, s, predicted, mode, follow,
                wp[mode], real(nominal(γ₁²)), near, radius[mode], options)
            evaluations[mode] += across.evaluations
            if across.miss <= rtol
                (found.miss > rtol ||
                 abs(across.w - wp[mode]) < abs(found.w - wp[mode])) && (found = across)
            elseif across.miss < found.miss
                found = across
            end
        end
        w[mode], miss[mode] = found.w, found.miss
        q[:, mode] .= found.q
        κ[:, mode] .= found.κ
    end
    seen = falses(m)
    for mode in 1:m
        seen[mode] && continue
        members = [other
                   for other in mode:m
                   if other == mode ||
                      (miss[other] <= rtol && miss[mode] <= rtol &&
                       abs(w[other] - w[mode]) <= abs(w[mode]) / 1000)]
        seen[members] .= true
        length(members) > 1 || continue
        # A root where the modal matrix is not available keeps the vectors of its search.
        modal!(formulation, M,
            to_buffer!(formulation, buffers, w[mode], view(κ, :, mode)), input, media, s,
            options) === nothing && continue
        E = formulation.modes(M, Eigen(zeros(C, m), q), s)
        q[:, members] .= E.vectors[:, members]
    end
    for mode in 1:m
        pending[mode] || continue
        miss[mode] <= rtol &&
            !any(
                other -> miss[other] <= rtol &&
                         abs(w[other] - w[mode]) <= sqrt(rtol) * abs(w[mode]) &&
                         abs(dot(view(q, :, other), view(q, :, mode))) >
                         0.999 * norm(view(q, :, other)) * norm(view(q, :, mode)),
                1:(mode - 1)) && continue
        others = C[w[other] for other in 1:m if other != mode && miss[other] <= rtol]
        near = view(κp, :, mode)
        follow = isempty(others) ? mode : others
        found = root(formulation, buffers, input, media, s, predicted, mode, follow,
            above[mode], T(Inf), near, radius[mode], options)
        evaluations[mode] += found.evaluations
        if found.miss > rtol
            found = root(formulation, buffers, input, media, s, predicted, mode, follow,
                wp[mode], real(nominal(γ₁²)), near, radius[mode], options)
            evaluations[mode] += found.evaluations
        end
        found.miss <= rtol || continue
        w[mode], miss[mode] = found.w, found.miss
        q[:, mode] .= found.q
        κ[:, mode] .= found.κ
    end
    # The residual of each root on the vector that it keeps, at its own point.
    residual = fill(C(Inf), m, m)
    for mode in 1:m
        miss[mode] <= rtol || continue
        D = modal!(formulation, M,
            to_buffer!(formulation, buffers, w[mode], view(κ, :, mode)), input, media, s,
            options)
        evaluations[mode] += 1
        D === nothing || mul!(view(residual, :, mode), D, view(q, :, mode))
    end
    return (modes = Eigen(w, q), residual, κ, relative_step = miss, evaluations)
end

"""
    to_buffer!(buffers, w, near)
    to_buffer!(formulation, buffers, w, κ)

Write a point of the modal equation into the buffers: the longitudinal wavenumber
``\\Gamma_x = \\sqrt{w}``, and for each medium the root of

```math
\\kappa^2 = \\gamma^2 - w
```

nearer in direction to its transverse wavenumber in `near`. The root continues the
wavenumber of the medium from `near` across the cut of the square root. A bound mode starts
from the directions ``1 - \\mathrm{j}`` for the air and ``1 + \\mathrm{j}`` for the earth. The
roots nearer to them are ``(1 - \\mathrm{j}) \\sqrt{\\mathrm{j} \\kappa^2 / 2}`` and
``(1 + \\mathrm{j}) \\sqrt{-\\mathrm{j} \\kappa^2 / 2}``. Their cuts lie on the positive and on
the negative imaginary axis of ``\\kappa^2``.

A search of a mode continues the wavenumbers to its start with this method. The method of
the formulation then writes the point of each evaluation. The formulas of the coaxial
formulation read the transverse wavenumbers of the point, and each evaluation continues them
from those of the start.

The run of the finite-element formulation reads ``\\Gamma_x`` alone. Its native files take the sheet of each medium from the transverse wavenumbers in the
buffers. They size from them the layers that damp the field at the edges of the domain. The
run solves its derivative at constant transverse wavenumbers, and each evaluation of a search
writes those of the start. The search restarts from its root until those are the root's own
(see [`root`](@ref)).

# Arguments

- `formulation`: coaxial or finite-element formulation.
- `buffers`: computation arrays of the frequency, with the record `earth` filled.
- `w`: the point ``\\Gamma_x^2`` \\[1/m²\\].
- `near`: a transverse wavenumber of each medium, or a direction \\[1/m\\].
- `κ`: the transverse wavenumbers of the start of the search \\[1/m\\].

# Returns

- `buffers`, with `Γx` \\[1/m\\] and `earth.κ` \\[1/m\\] set.
"""
function to_buffer!(buffers, w::Complex, near)
    (; earth) = buffers
    buffers.Γx[] = sqrt(w)
    for t in 1:2
        κ = sqrt(earth.ẑ[t] * earth.ŷ[t] - w)
        earth.κ[t] = real(nominal(κ) * conj(nominal(near[t]))) < 0 ? -κ : κ
    end
    return buffers
end

to_buffer!(::CoaxialFormulation, buffers, w::Complex, κ) = to_buffer!(buffers, w, κ)

"""
    objective(follow, q, M, vectors, w, formulation, s)
    objective(follow, q, M, ∂M, vectors, w, formulation, s)

Return the value whose zero the search of a mode seeks, from the modal matrix `M` at the
point ``\\Gamma_x^2 = w``. Write into `q` the current vector of what the search follows.

- For a mode alone, `follow` is its index, and the value is the eigenvalue ``\\mu`` of `M`
  whose vector the formula of the slot `modes` matches to the mode's. The predicted vectors of
  the other modes, the columns of `vectors`, take part in that match, and `q` is the mode's
  column.
- For a member of a cluster, `follow` is the roots ``t_i`` of the other members. The value
  is then ``\\det \\mathbf M / \\prod_i (w - t_i)``, the determinant over the factors of those
  roots. Its vector is the one of the eigenvalue of `M` nearest to zero.

Given `∂M`, the derivative of the modal matrix in ``\\Gamma_x``, the method also returns the
derivative of the value in ``w``. With ``\\partial_w \\mathbf M = \\partial \\mathbf M /
\\partial \\Gamma_x / (2 \\Gamma_x)``, the eigenvalue has the derivative
``\\mathbf q^{\\mathsf T} \\partial_w \\mathbf M \\, \\mathbf q / \\mathbf q^{\\mathsf T}
\\mathbf q`` for the symmetric `M`. The derivative of the determinant over the roots is the
value times ``\\operatorname{tr}(\\mathbf M^{-1} \\partial_w \\mathbf M) - \\sum_i 1 / (w -
t_i)``.

# Arguments

- `follow`: the index of the mode, or the roots ``t_i`` \\[1/m²\\] to divide out.
- `q`: destination of the current vector.
- `M`: the modal matrix at the point \\[Ω/m\\].
- `∂M`: its derivative in ``\\Gamma_x`` \\[Ω\\].
- `vectors`: the current vectors of the modes, of which `q` is the mode's column.
- `w`: the point ``\\Gamma_x^2`` \\[1/m²\\].
- `formulation`: formulation with a formula of [`Modes`](@ref) in its slot `modes`.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- The value \\[Ω/m\\], or with `∂M` the value and its derivative in ``w`` \\[Ω·m\\].
"""
function objective end

function objective(mode::Integer, q, M::AbstractMatrix, vectors, w, formulation, s)
    E = formulation.modes(M, Eigen(zeros(eltype(M), size(M, 1)), vectors), s)
    q .= view(E.vectors, :, mode)
    return E.values[mode]
end

function objective(taken::AbstractVector, q, M::AbstractMatrix, vectors, w, formulation, s)
    E = eigen(M)
    q .= view(E.vectors, :, argmin(abs.(E.values)))
    return prod(E.values) / prod(w .- taken)
end

function objective(mode::Integer, q, M, ∂M, vectors, w, formulation, s)
    μ = objective(mode, q, M, vectors, w, formulation, s)
    return μ, transpose(q) * ∂M * q / (2 * sqrt(w) * (transpose(q) * q))
end

function objective(taken::AbstractVector, q, M, ∂M, vectors, w, formulation, s)
    value = objective(taken, q, M, vectors, w, formulation, s)
    return value,
    value * (tr(M \ ∂M) / (2 * sqrt(w)) - sum(inv, w .- taken; init = zero(w)))
end

function objective(follow, q, buffers::NamedTuple, vectors, w,
        formulation::CoaxialFormulation, s)
    return objective(follow, q, buffers.M, vectors, w, formulation, s)
end

function objective(follow, q, buffers::NamedTuple, vectors, w, formulation::FEM, s)
    return objective(follow, q, buffers.M, buffers.∂M, vectors, w, formulation, s)
end

"""
    roots(f, x₀, P, formulation; rtol, max_evals)

Return a zero of `f` by the method that the evaluation of the formulation allows. Under the
coaxial formulation it is the [`secant`](@ref) method, from `x₀` and ``(1 + 10^{-3}) x_0``.
The run of the finite-element formulation gives the derivative, and the method is
[`newton`](@ref). `f` gives what the method reads, the value or the value and its derivative.

# Arguments

- `f`: the function, or `nothing` where it has no value.
- `x₀`: the initial value.
- `P`: the iterate that the method takes for a step, or `nothing` where it takes none.
- `formulation`: coaxial or finite-element formulation.
- `rtol`: the largest relative step at a zero.
- `max_evals`: the largest number of evaluations of `f`.

# Returns

- The named tuple of [`secant`](@ref) or [`newton`](@ref).
"""
function roots end

function roots(f, x₀, P, ::CoaxialFormulation; rtol, max_evals)
    return secant(f, x₀, x₀ + x₀ / 1000, P; rtol, max_evals)
end

roots(f, x₀, P, ::FEM; rtol, max_evals) = newton(f, x₀, P; rtol, max_evals)

"""
$(TYPEDSIGNATURES)

Return the root ``\\Gamma^2`` of the modal equation for one mode of `predicted`, with its
current vector. The search seeks a zero of the [`objective`](@ref) of `follow` by
[`roots`](@ref). It continues the transverse wavenumber of each medium from `near` to its
start. At each evaluation, [`to_buffer!`](@ref) of the formulation sets the point
``\\Gamma_x^2 = \\Gamma^2`` with the wavenumbers of the start, and [`modal!`](@ref) writes
the modal matrix into `buffers.M`. The search ends at a point where the modal matrix is not
available.

A step is at most half of ``|\\Gamma^2|``. The search keeps ``\\Gamma^2`` above the real axis,
the cut of the air, where a bound mode lies. Where ``\\operatorname{Re} \\Gamma^2`` exceeds
`crossing`, it continues the root of the air across the cut. Elsewhere a step that would go
below the axis halves the imaginary part of ``\\Gamma^2``. The search ends where the distance
of a step from the predicted ``\\Gamma^2`` of the mode exceeds `radius`.

The method runs in the distance of ``\\Gamma^2`` from its origin, the ``\\gamma^2`` of the air or
of the earth, whichever lies nearer to the start. At the ``\\gamma^2`` of a medium its transverse
wavenumber vanishes, and near it the modal matrix changes with
``\\kappa^2 = \\gamma^2 - \\Gamma^2`` rather than with ``\\Gamma^2``. The relative step of the
method there is that of ``\\kappa^2``.

# Arguments

- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: computation arrays of the frequency, with the destinations `M` and `∂M`.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `predicted`: the `LinearAlgebra.Eigen` of the predicted ``\\Gamma^2`` \\[1/m²\\] and current
  vectors of every mode.
- `mode`: index of the mode.
- `follow`: the index of the mode, or the roots of other modes to divide out \\[1/m²\\].
- `start`: the ``\\Gamma^2`` that the search starts from \\[1/m²\\].
- `crossing`: the real part of ``\\Gamma^2`` above which the search crosses the cut of the
  air \\[1/m²\\], or `Inf` where the search stays above the cut.
- `near`: the transverse wavenumbers of the mode at its predictor \\[1/m\\], one per medium.
- `radius`: the largest distance of a step from the predicted ``\\Gamma^2`` \\[1/m²\\].
- `options`: computation controls, with `max_evals` and `rtol`.

# Returns

- A named tuple of the point that the search found, with these entries.
  - `w`: the root ``\\Gamma^2`` \\[1/m²\\].
  - `q`: its current vector.
  - `miss`: its distance from the root, the step of the method there relative to the
    distance of the point from the origin.
  - `κ`: its transverse wavenumbers \\[1/m\\].
  - `evaluations`: the number of evaluations of the modal matrix.

A formulation can evaluate a point with wavenumbers other than its own. A run of the
finite-element formulation sizes its layers from those of the start. Where the wavenumbers
that the formulation evaluates at the root differ from the root's own, the search restarts from
the root with the root's. It does so until they agree, within `max_evals` evaluations in all.
Where the search found
the root, the method ended at the point that it evaluated last, and the vector comes from that
evaluation. The wavenumbers are those that the formulation evaluated at the root.
"""
function root(formulation::Union{CoaxialFormulation, FEM}, buffers, input, media, s,
        predicted::Eigen, mode::Integer, follow, start::Complex, crossing::Real, near,
        radius::Real, options)
    (; earth) = buffers
    vectors = copy(predicted.vectors)
    q = view(vectors, :, mode)
    κ = copy(to_buffer!(buffers, start, near).earth.κ)
    # The method runs in the distance of Γ² from the origin, the γ² of the air or of the earth,
    # whichever lies nearer to the start.
    origin = argmin(o -> abs(start - o), (earth.ẑ[1] * earth.ŷ[1], earth.ẑ[2] * earth.ŷ[2]))
    evaluations = 0
    point = start
    while true
        found = roots(
            v -> modal!(
                formulation, buffers.M, to_buffer!(formulation, buffers, v + origin, κ),
                input, media, s, options) === nothing ? nothing :
                 objective(follow, q, buffers, vectors, v + origin, formulation, s),
            point - origin,
            (u,
                v) -> begin
                x, y = u + origin, v + origin
                abs(y - x) > abs(x) / 2 &&
                    (y = x + (y - x) * (abs(x) / (2 * abs(y - x))))
                imag(y) > 0 || real(y) > crossing || (y = complex(real(y), imag(x) / 2))
                return abs(y - predicted.values[mode]) <= radius ? y - origin : nothing
            end,
            formulation; options.rtol, max_evals = options.max_evals - evaluations)
        evaluations += found.evaluations
        w = found.x + origin
        # The wavenumbers of the root, and those that the formulation evaluates there.
        own = copy(to_buffer!(buffers, w, κ).earth.κ)
        evaluated = copy(to_buffer!(formulation, buffers, w, κ).earth.κ)
        (found.miss > options.rtol || evaluations >= options.max_evals ||
         isapprox(evaluated, own; rtol = options.rtol)) &&
            return (; w, q = collect(q), found.miss, κ = evaluated, evaluations)
        point = w
        κ .= own
    end
end

"""
    predictor(points, classical, mode, f, γ²)

Return the point that the continuation of one mode predicts at the frequency `f`, from the
accepted points of the mode, the last two at most. The search of the mode starts there (see
[`root`](@ref)).

- With no point, the mode is its classical eigenpair, the eigenvalue ``\\lambda^0`` of `Y Z`
  with its vector. `Y` and `Z` are the pair at the point of the prescription, or at zero.
  The transverse wavenumbers
  are the directions ``1 - \\mathrm{j}`` for the air and ``1 + \\mathrm{j}`` for the earth,
  those of a bound mode (see [`to_buffer!`](@ref)).
- With one point, at ``f_1``, ``\\Gamma^2`` grows as the classical eigenvalue of the mode,

  ```math
  \\Gamma^2 = \\Gamma_1^2 \\frac{\\lambda^0(f)}{\\lambda^0(f_1)},
  ```

  where no other classical eigenvalue lies within ``10^{-3}`` of ``\\lambda^0(f)``. Where one
  does, ``\\Gamma^2 = \\lambda^0(f)``. The vector and the wavenumbers are those of the point.
- With two points, at ``f_1 < f_2``, the law follows the medium whose ``\\gamma^2`` lies nearer
  to ``\\Gamma^2`` at the second point. Near the ``\\gamma_2^2`` of the earth, its transverse
  wavenumber at each point gives the distance ``d = \\kappa^2 = \\gamma_2^2 - \\Gamma^2``, which
  follows the power law of the frequency through the two points,

  ```math
  \\Gamma^2 = \\gamma_2^2 - d_2 \\left(\\frac{d_2}{d_1}\\right)^{\\log(f / f_2) / \\log(f_2 / f_1)},
  ```

  with ``\\gamma_2`` the propagation constant of the earth at ``f``. The classical eigenvalues
  of buried conductors coincide there and carry nothing of ``\\kappa^2``.

  Near the ``\\gamma_1^2`` of the air, the distance ``\\kappa^2 = \\gamma_1^2 - \\Gamma^2`` of
  ``\\Gamma^2`` from it, over its classical value ``\\gamma_1^2 - \\lambda^0``, follows the
  power law,

  ```math
  \\Gamma^2 = \\gamma_1^2 - \\left(\\gamma_1^2 - \\lambda^0\\right) c_2
  \\left(\\frac{c_2}{c_1}\\right)^{\\log(f / f_2) / \\log(f_2 / f_1)}, \\qquad
  c = \\frac{\\kappa^2}{\\gamma_1^2 - \\lambda^0},
  ```

  with ``\\kappa`` the transverse wavenumber of the air at each point and ``\\gamma_1`` the
  propagation constant of the air at its frequency. Far from the wavenumber of the air, ``c``
  is the ratio of ``\\Gamma^2`` to ``\\lambda^0``. Near it, ``c`` follows the departure of
  ``\\Gamma^2`` from ``\\gamma_1^2``. The law applies where no other classical eigenvalue lies
  within ``10^{-3}`` of ``\\lambda^0(f)``. In a cluster, ``\\Gamma^2`` itself follows the power
  law, ``\\Gamma_2^2 (\\Gamma_2^2 / \\Gamma_1^2)^{\\log(f / f_2) / \\log(f_2 / f_1)}``. Under a
  prescription the transverse wavenumbers of the points are the directions of a bound mode,
  and the law of the air applies.

  The vector follows the line through the two,
  ``\\mathbf q_2 + a (\\mathbf q_2 - \\mathbf q_1')``. Here ``a = (f - f_2) / (f_2 - f_1)``,
  at most 1 in modulus, and
  ``\\mathbf q_1' = \\mathbf q_1 (\\mathbf q_2^{\\mathsf H} \\mathbf q_2) /
  (\\mathbf q_2^{\\mathsf H} \\mathbf q_1)`` is the first vector at the scale and phase of
  the second. A vector at a right angle to the one before, as a member of a cluster can
  turn, keeps its last. The wavenumbers are those of the second point.

# Arguments

- `points`: the accepted points of the mode, a tuple of at most two. Each has the
  frequency `f` \\[Hz\\], ``\\Gamma^2`` as `w` \\[1/m²\\], the current vector `q`, the
  transverse wavenumbers `κ` \\[1/m\\] and the classical eigenvalue `λ` \\[1/m²\\].
- `classical`: the `LinearAlgebra.Eigen` of the classical eigenpairs at `f`, in the order of
  the modes.
- `mode`: index of the mode.
- `f`: frequency \\[Hz\\].
- `γ²`: the ``\\gamma^2`` of the air and the earth at `f` \\[1/m²\\].

# Returns

- The predicted ``\\Gamma^2`` \\[1/m²\\] and current vector, and the transverse wavenumbers of
  the air and the earth \\[1/m\\] whose sheet each evaluation continues.
"""
function predictor end

function predictor(::Tuple{}, classical::Eigen, mode::Integer, f::Real, γ²)
    return (classical.values[mode], classical.vectors[:, mode],
        eltype(classical.values)[1 - im, 1 + im])
end

function predictor((p,)::Tuple{Any}, classical::Eigen, mode::Integer, f::Real, γ²)
    λ⁰ = classical.values[mode]
    isolated = all(j -> j == mode || abs(classical.values[j] - λ⁰) > abs(λ⁰) / 1000,
        eachindex(classical.values))
    return (isolated ? p.w * λ⁰ / p.λ : λ⁰, p.q, p.κ)
end

function predictor((p₁, p₂)::NTuple{2, Any}, classical::Eigen, mode::Integer, f::Real, γ²)
    a = clamp((f - p₂.f) / (p₂.f - p₁.f), -one(f), one(f))
    back = p₁.q .* (dot(p₂.q, p₂.q) / dot(p₂.q, p₁.q))
    λ⁰ = classical.values[mode]
    isolated = all(j -> j == mode || abs(classical.values[j] - λ⁰) > abs(λ⁰) / 1000,
        eachindex(classical.values))
    t = log(f / p₂.f) / log(p₂.f / p₁.f)
    c₁ = p₁.κ[1]^2 / (p₁.κ[1]^2 + p₁.w - p₁.λ)
    c₂ = p₂.κ[1]^2 / (p₂.κ[1]^2 + p₂.w - p₂.λ)
    # Under a prescription the transverse wavenumbers of the points are the directions of a
    # bound mode, of one modulus, and the law of the air applies.
    return (
        abs(p₂.κ[2]^2) < abs(p₂.κ[1]^2) ?
        γ²[2] - p₂.κ[2]^2 * (p₂.κ[2]^2 / p₁.κ[2]^2)^t :
        isolated ? γ²[1] - (γ²[1] - λ⁰) * c₂ * (c₂ / c₁)^t : p₂.w * (p₂.w / p₁.w)^t,
        all(isfinite, back) ? p₂.q .+ a .* (p₂.q .- back) : p₂.q, p₂.κ)
end

"""
$(TYPEDSIGNATURES)

Return the series impedances of one frequency whose modes `step` are the eigenpairs of `Y Z`
at a value or a medium prescribed. The loop wrote the pair of that point into `Z` and `Y`, and
the pair of the modes is that pair. Every eigenpair is a mode. The method writes each into
the roots of the frequency, also one that the loop did not accept. `Y Z` has no other
eigenpairs, and the pair does not depend on the labels of the modes.

# Arguments

- `Z`: destination series-impedance matrix \\[Ω/m\\].
- `Y`: destination shunt-admittance matrix \\[S/m\\].
- `Γ`: destination of the root of each mode \\[1/m\\].
- `Ti`: destination of the current vectors, by conductor and mode.
- `prescription`: a number \\[1/m\\] or the [`EarthLayer`](@ref) of a medium.
- `step`: the modes of the frequency, with the `Eigen` of ``\\Gamma^2`` and the current
  vectors under `modes`.
- `formulation`: formulas and formulation controls.
- `buffers`: computation arrays of the frequency.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls.

# Returns

- `Z`, as it was \\[Ω/m\\]. The method also fills `Γ` and `Ti`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}}, Γ, Ti,
        ::Union{Number, EarthLayer}, step, formulation::Union{CoaxialFormulation, FEM},
        buffers, input, media, s, options) where {T <: Real}
    Γ .= sqrt.(step.modes.values)
    Ti .= step.modes.vectors
    return Z
end

"""
$(TYPEDSIGNATURES)

Write the series impedances and shunt admittances of one frequency that its solved modes
`step` form: the modes transformed to the phase domain. With ``\\mathbf T`` the current
vectors, ``\\boldsymbol\\Lambda`` the propagation constants and ``\\mathbf N`` the residues
of the modes,

```math
\\mathbf Z = \\mathbf T^{-\\mathsf T} \\mathbf N \\boldsymbol\\Lambda \\mathbf T^{-1}, \\qquad
\\mathbf Y = \\mathbf T \\boldsymbol\\Lambda \\mathbf N^{-1} \\mathbf T^{\\mathsf T}, \\qquad
N_{ab} = -\\frac{1}{2} \\mathbf q_a^{\\mathsf T}
\\frac{\\partial \\mathbf M}{\\partial \\Gamma}(\\Gamma_a) \\mathbf q_b,
```

symmetrized, for modes ``a`` and ``b`` whose ``\\Gamma^2`` agree within ``\\sqrt{\\mathrm{rtol}}``,
and zero otherwise. Distinct roots have no entry between them, by the orthogonality of their
modes, ``\\mathbf q_a^{\\mathsf T} (\\mathbf M(\\Gamma_a) - \\mathbf M(\\Gamma_b)) \\mathbf q_b
= 0``. The vectors of a root that several modes share are any basis of their subspace. With
the block of their residues, ``\\mathbf Z`` and ``\\mathbf Y`` do not depend on that basis.
Within ``\\sqrt{\\mathrm{rtol}}``, the error of such vectors, of order ``\\mathrm{rtol}`` over
the distance of the roots, exceeds that of the block, of order the distance.

where ``\\mathbf M`` is the modal matrix of [`modal!`](@ref) with ``\\Gamma_x = \\Gamma``. The
method of `modal!` with two destinations gives the derivative at the root, each medium with
the transverse wavenumber of the mode. The residue ``N_{mm}`` of a mode alone is its
characteristic impedance: series sources ``\\mathbf V_0`` at one point of the infinite line
launch the current ``\\mathbf q_m (\\mathbf q_m^{\\mathsf T} \\mathbf V_0)
e^{-\\Gamma_m x} / (2 N_{mm})`` in it.

The method writes the root of each accepted mode into the roots of the frequency. A mode that
the loop did not accept has NaN there. The modes do not form a pair where:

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
``\\Gamma^2 / \\gamma_2^2 \\approx 1 - \\mathrm{j} R / \\omega L``, and the condition
compares ``R / \\omega L``, the resistance over the reactance, with 2.5.

At low frequency the resistance exceeds the reactance, and the current flows out radially
along the line. A mode with net current then returns through remote earth, and its decay
rate changes along the line. Its root is not a propagation constant of the line. A mode
without net current, such as the odd mode of a symmetric pair, keeps its field between the
conductors and stays a mode.

The modulus of ``\\Gamma^2 / \\gamma_2^2`` is also large for a mode slower than the wave of
the earth. The coaxial mode of a cable is one, above the relaxation frequency of an earth
whose permittivity is below that of the insulation. The imaginary part of its ratio is
positive or small, so that the condition does not hold and the mode forms its pair.

# Arguments

- `Z`: destination series-impedance matrix \\[Ω/m\\]. Before the pair, it stores the modal
  matrix at a root.
- `Y`: destination shunt-admittance matrix \\[S/m\\]. Before the pair, it stores the
  derivative of the modal matrix.
- `Γ`: destination of the root of each mode \\[1/m\\].
- `Ti`: destination of the current vectors, by conductor and mode.
- `()`: none prescribed.
- `step`: the modes of the frequency. Its `modes` is the `Eigen` of ``\\Gamma^2`` and the
  current vectors, and its `κ` the transverse wavenumbers of the modes. Its `accepted` tells
  whether the loop accepted each.
- `formulation`: formulas and formulation controls.
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls.

# Returns

- `Z`, with computed entries \\[Ω/m\\], and `Y` filled. Where the modes do not form a pair,
  `nothing`. The method also fills `Γ` and `Ti`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}}, Γ, Ti,
        ::Tuple{}, step, formulation::Union{CoaxialFormulation, FEM}, buffers, input,
        media, s, options)::Union{Nothing, AbstractMatrix{Complex{T}}} where {T <: Real}
    (; earth) = buffers
    Γ .= ifelse.(step.accepted, sqrt.(step.modes.values), Complex{T}(NaN))
    Ti .= ifelse.(transpose(step.accepted), step.modes.vectors, Complex{T}(NaN))
    (all(step.accepted) && all(g -> real(g) > 0 && imag(g) > 0, Γ)) || return nothing
    γ₂² = earth.ẑ[2] * earth.ŷ[2]
    for mode in eachindex(Γ)
        q = view(Ti, :, mode)
        -imag(Γ[mode]^2 / γ₂²) > 2.5 && abs(sum(q)) > 1e-6 * norm(q) && return nothing
    end
    w = step.modes.values
    N = zeros(Complex{T}, length(Γ), length(Γ))
    for mode in eachindex(Γ)
        # Where the modal matrix is not available, the modes do not form a pair.
        modal!(formulation, Z, Y,
            to_buffer!(formulation, buffers, w[mode], view(step.κ, :, mode)), input, media,
            s, options) === nothing && return nothing
        # The residues of the modes that share its root, within √rtol, form one block.
        for other in eachindex(Γ)
            other == mode || isapprox(w[other], w[mode]; rtol = sqrt(options.rtol)) ||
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

Follow the modes of the line along the frequencies of `problem`. The method writes the roots
of the modal equation into `roots`, and `Z` and `Y` where the modes form the pair. The
prescription of the earth formulas sets the modal condition. Under a value or a medium, `Z`
and `Y` are those of [`solve!`](@ref) at the point of the prescription. The modes are then the
eigenpairs of `Y Z`.

Where the earth formulas prescribe none, the loop solves ``\\Gamma_x``. At each frequency the
loop writes the pair at the point of the prescription, or at zero,
into the frequency's own `Z` and `Y`.

Each mode is then a root of the modal equation of [`modal!`](@ref) with
``\\Gamma_x = \\Gamma``. Where the solved modes form a pair, their transformation to the phase
domain gives `Z` and `Y`. The method of [`solve!`](@ref) on the solved modes lists where they
form none, as for a bare conductor in the earth at low frequency.

Where the loop solves ``\\Gamma_x``, a root of the modal equation can lie near the TM pole of
the air-earth interface, at ``b = \\gamma_1^2 \\gamma_2^2 / (\\gamma_1^2 + \\gamma_2^2)``. The
loop seeks it under the control `tm_pole`. Near `b` the modal matrix grows as ``1/v`` with
``v = \\sqrt{b - \\Gamma^2}`` [Olsen1978](@cite).

After the last step at a frequency, the [`secant`](@ref) method in ``v`` seeks a zero of
``v \\det \\mathbf M / \\prod_i (b - v^2 - t_i)`` over the roots ``t_i`` of the modes that the
loop accepted there.
It starts from ``v = \\sqrt b / 100``. Near `b` that function is linear and odd in ``v``.
The search ends where ``|v|`` leaves the interval from ``10^{-3} |\\sqrt b|`` to
``2 |\\sqrt b|``. Closer to `b`, the TM pole of the Sommerfeld integrals lies on their path
closer than the quadrature resolves.

The loop keeps the root where its attenuation and phase constants are positive and where it
is no root of a mode.
`Z` and `Y` do not read that root.

The loop follows each mode along the frequencies by its own accepted points, the last two.
Each point has the frequency, ``\\Gamma^2``, the current vector, the transverse wavenumbers
of the media and the classical eigenvalue of the mode. A point enters on acceptance alone. A
mode that the loop does not accept at a frequency keeps its points, and the other modes go
on.

At every frequency that it evaluates, the loop writes the pair at the point of the
prescription, or at zero. The formula of the slot `modes` continues the classical eigenpairs
of `Y Z` there. At the first frequency they are in the order of the modulus of their
eigenvalue. Under a prescription they are the modes. The [`predictor`](@ref) of each mode
reads its accepted points and its classical eigenpair. After a frequency without acceptance,
the mode keeps its last point alone.

From two points, the loop predicts no further than
``\\log(f / f_2) \\le \\log(f_2 / f_1) \\min\\left(2, \\sqrt{\\mathrm{step\\_rtol} / d_2}\\right)``,
with ``d_2`` the distance of the mode at ``f_2`` from its predictor there. For a frequency
beyond, the mode takes a middle frequency first.

The search of a mode from its predictor has a radius, `step_rtol` of the distance below (see
[`modes`](@ref)). The search from a classical eigenpair has the distance itself as its
radius. The loop accepts a candidate where its search converged and where each
of these holds.

- The residual of the modal equation on its current vector is at most `rtol`. It is relative
  to the sizes of ``\\mathbf Z`` and ``\\Gamma^2 \\mathbf Y^{-1}`` at the point of the
  prescription, or at zero.
- Where another mode shares both its root and its current vector, the candidate lies nearer
  to its predictor than the other to its own.
- A mode with an accepted point keeps ``\\Gamma^2`` within the radius of its search. Its
  current vector keeps within `step_rtol` of the span of the predicted vectors of its
  cluster, its own alone outside a cluster. The vector tells the modes apart, since the
  root of another mode can lie within the radius of one.
- Without an accepted point, or after a frequency without acceptance, the mode keeps to its
  classical eigenpair. The classical vector nearest to the current vector is the mode's own,
  or its eigenvalue lies within ``10^{-3}`` of the mode's.

The distance of ``\\Gamma^2`` is relative to the distance of the predicted value from
``\\gamma_1^2``, at least a thousandth of ``|\\gamma_1^2|``, with ``\\gamma_1`` the propagation
constant of the air. A current vector differs from its projection on a span. The largest
entry of that difference, relative to the largest entry of the vector, is its distance. A cluster
is a set of modes whose ``\\Gamma^2`` lie within ``10^{-3}`` of each other.

A mode that fails takes the middle frequency between its last accepted point and the
frequency, at most `max_halvings` times. The modes that passed keep their candidates for the
second visit. The loop leaves a mode without a root at the frequency where it has no halvings
left or no accepted point. It does the same after a frequency without acceptance. Such a mode
restarts at the next frequency. The media of a middle frequency are the air and the
equivalent earth of its own frequency.

The transverse wavenumbers of the air and of the earth follow each solved mode. At the start
of each search, each medium takes the root of ``\\kappa^2 = \\gamma^2 - \\Gamma^2`` nearer to
the mode's at its last accepted point. Without one, and for the root from the TM pole, the
roots are nearer to ``1 - \\mathrm{j}`` for the air and to ``1 + \\mathrm{j}`` for the earth.
That is the sheet of a bound mode. Each evaluation of the search takes the sheet of its start
(see [`to_buffer!`](@ref)).

The current vectors of the modes of a transposed line start from the real basis of the
discrete Fourier transform.

# Arguments

- `Z`: destination series impedances \\[Ω/m\\], by row, column, and frequency.
- `Y`: destination shunt admittances \\[S/m\\], in the same order.
- `roots`: destinations of the roots in two sets, each with `Γ` \\[1/m\\] and the current
  vectors `Ti`. On entry, the second set is NaN.
- `trace`: destinations of the steps of the loop by mode and frequency, or empty arrays.
  `relative_step` is the relative step of the search at the candidate of each mode, and
  `evaluations` the evaluations of the modal matrix spent on it. `halvings` counts its
  halvings, and `accepted` tells whether the loop accepted it.
- `problem`: cable system, earth, temperature, and frequencies.
- `input`: numerical input of the formulation.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: preallocated material, matrix, and formula arrays, with the destinations `M`
  and `∂M` of the modal matrix and its derivative.
- `options`: computation controls, with `max_evals`, `rtol`, `step_rtol`, `max_halvings` and
  `tm_pole`.

# Returns

- The indices of the frequencies where the modes form the pair. `Z` and `Y` hold the pair
  there, and `roots` every frequency.
"""
function solve!(
        Z::AbstractArray{Complex{T}, 3}, Y::AbstractArray{Complex{T}, 3},
        roots::NTuple{2, NamedTuple{(:Γ, :Ti)}}, trace::NamedTuple,
        problem::LineParametersProblem{T}, input,
        formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}},
        buffers, options::ComputationOptions
) where {T <: Real}
    (; earth, M) = buffers
    (; rtol, step_rtol, max_halvings, tm_pole, max_evals) = options
    (; Γ, Ti) = roots[1]
    Γb, Tb = roots[2].Γ, roots[2].Ti
    C = Complex{T}
    m = size(Z, 1)
    air = first(problem.earth.layers)
    # What the formulation or its earth formulas prescribe for the longitudinal wavenumber:
    # none, one value, or a medium.
    prescription = source_wavenumber(formulation)
    # The real basis of the discrete Fourier transform, the cosines and the sines: the current
    # vectors of the modes of a transposed line.
    # Each order j has its cosine, and its sine where that is not zero.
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
    # The classical eigenpairs of Y Z at the point of the prescription, or at zero, at the
    # first frequency.
    media = (air, earth.equivalent[1])
    s = C(im * (2 * π * first(problem.frequencies)))
    to_buffer!(formulation, buffers, input, media, first(problem.frequencies),
        problem.temperature)
    solve!(view(Z,:,:,1), view(Y,:,:,1), formulation, buffers, input, media, s, options)
    A = view(Y,:,:,1) * view(Z,:,:,1)
    E = formulation.options.transposition ?
        Eigen(diag(transpose(basis) * A * basis), C.(basis)) : eigen(A)
    order = formulation.options.transposition ? (1:m) : sortperm(E.values; by = abs)
    classical = Eigen(E.values[order], E.vectors[:, order])
    # The last accepted points of each mode, a tuple of at most two. A point has the frequency,
    # Γ², the current vector and the transverse wavenumbers of the air and the earth. It also
    # has the classical eigenvalue of the mode and the distance of Γ² from its predictor.
    P = @NamedTuple{f::T, w::C, q::Vector{C}, κ::Vector{C}, λ::C, d::T}
    history = Union{Tuple{}, Tuple{P}, NTuple{2, P}}[() for _ in 1:m]
    # A mode that the loop did not accept at a frequency restarts at the next.
    gap = falses(m)
    formed = Int[]
    for (k, f) in enumerate(problem.frequencies)
        Zk, Yk = view(Z,:,:,k), view(Y,:,:,k)
        halvings = zeros(Int, m)
        evaluations = zeros(Int, m)
        # A mode that fails with no halving left has no root at f.
        unresolved = falses(m)
        # A target is a frequency on the way to f, with its media and the candidates of its
        # modes. It keeps the candidates that passed while the loop halved the step of another
        # mode.
        targets = [(f = f, media = (air, earth.equivalent[k]), passed = falses(m),
            w = zeros(C, m), q = zeros(C, m, m), κ = zeros(C, 2, m), λ = zeros(C, m),
            d = zeros(T, m), relative_step = fill(T(Inf), m))]
        local candidate
        while !isempty(targets)
            target = targets[end]
            g = target.f
            # The loop seeks a mode that restarts after a frequency without acceptance at f alone.
            pending = .!(unresolved .| target.passed .| (gap .& (g != f)))
            halvable = [!gap[mode] && !isempty(history[mode]) &&
                        halvings[mode] < max_halvings for mode in 1:m]
            # A frequency further than the last spacing and correction of a mode allow is no
            # trial: the mode takes a middle frequency first.
            failed = [pending[mode] && length(history[mode]) == 2 &&
                      log(g / history[mode][2].f) >
                      log(history[mode][2].f / history[mode][1].f) *
                      min(2, sqrt(step_rtol / max(history[mode][2].d, eps(T))))
                      for mode in 1:m]
            if !any(failed .& halvable)
                unresolved .|= failed
                pending .&= .!failed
                media = target.media
                s = C(im * (2 * π * g))
                to_buffer!(formulation, buffers, input, media, g, problem.temperature)
                # The pair at the point of the prescription, or at zero.
                solve!(Zk, Yk, formulation, buffers, input, media, s, options)
                classical = formulation.modes(Yk * Zk, classical, s)
                γ² = (earth.ẑ[1] * earth.ŷ[1], earth.ẑ[2] * earth.ŷ[2])
                # The predictor of each mode.
                values = copy(target.w)
                vectors = copy(target.q)
                near = copy(target.κ)
                for mode in 1:m
                    target.passed[mode] && continue
                    w, q, κ = predictor(history[mode], classical, mode, g, γ²)
                    values[mode] = w
                    vectors[:, mode] .= q
                    near[:, mode] .= κ
                end
                # The distance of each predicted Γ² from that of the air, at least a thousandth
                # of the latter. The search of a mode from a predictor goes no further than
                # `step_rtol` of that distance from it. From the classical eigenpairs, a search
                # goes no further from its start than the Γ² of the air.
                reach = [max(abs(x - γ²[1]), abs(γ²[1]) / 1000) for x in values]
                radius = [gap[mode] || isempty(history[mode]) ? reach[mode] :
                          step_rtol * reach[mode] for mode in 1:m]
                found = modes(prescription, formulation, Zk, Yk, buffers, input, media, s,
                    Eigen(values, vectors), near, pending, radius, options)
                evaluations .+= found.evaluations
                # The sizes of the two terms of the modal equation, Z and Γ² Y⁻¹, per Γ².
                sizes = (opnorm(Zk, Inf), opnorm(inv(Yk), Inf))
                for mode in 1:m
                    target.passed[mode] && continue
                    w = found.modes.values[mode]
                    q = view(found.modes.vectors, :, mode)
                    target.w[mode] = w
                    target.q[:, mode] .= q
                    target.κ[:, mode] .= view(found.κ, :, mode)
                    target.λ[mode] = classical.values[mode]
                    target.d[mode] = abs(w - values[mode]) / reach[mode]
                    target.relative_step[mode] = found.relative_step[mode]
                    pending[mode] || continue
                    # A mode with an accepted point keeps its root within the radius of its
                    # search. Its vector lies in the span of the predicted vectors of its
                    # cluster, its own alone where it has none. Without a point, or after a
                    # frequency without acceptance, the classical vector nearest to its own is
                    # the mode's, or within 1e-3 of it.
                    Q = vectors[:, [other
                                               for other in 1:m
                                               if other == mode ||
                                                  abs(found.modes.values[other] - w) <=
                                                  abs(w) / 1000]]
                    nearest = (zero(T), mode)
                    for other in 1:m
                        c = view(classical.vectors, :, other)
                        overlap = abs(dot(c, q)) / norm(c)
                        overlap > nearest[1] && (nearest = (overlap, other))
                    end
                    target.passed[mode] = target.relative_step[mode] <= rtol &&
                                          norm(view(found.residual, :, mode), Inf) <=
                                          rtol * (sizes[1] + abs(w) * sizes[2]) *
                                          norm(q, Inf) &&
                                          (gap[mode] || isempty(history[mode]) ?
                                           abs(classical.values[nearest[2]] -
                                               classical.values[mode]) <=
                                           abs(classical.values[mode]) / 1000 :
                                           abs(w - values[mode]) <= radius[mode] &&
                                           isapprox(Q * (Q \ q), q; rtol = step_rtol,
                                              norm = x -> norm(x, Inf)))
                end
                # Of two modes that share both a root and a current vector, the one further
                # from its predictor fails.
                for a in 1:m, b in 1:m

                    a != b && target.passed[a] && target.passed[b] &&
                        isapprox(target.w[a], target.w[b]; rtol = sqrt(rtol)) &&
                        abs(dot(view(target.q, :, a), view(target.q, :, b))) >
                        0.999 * norm(view(target.q, :, a)) * norm(view(target.q, :, b)) &&
                        (target.passed[target.d[a] < target.d[b] ? b : a] = false)
                end
                failed .= pending .& .!target.passed
            end
            # A mode that fails with halvings left takes the middle frequency from its last
            # accepted point. Without halvings, it has no root at f.
            unresolved .|= failed .& .!halvable
            halvings .+= failed .& halvable
            if any(failed .& halvable)
                h = (maximum(last(history[mode]).f
                for mode in 1:m
                if failed[mode] && halvable[mode]) + g) / 2
                push!(targets,
                    (f = h,
                        media = (air,
                            formulation.equivalent_earth(
                                map(layer -> formulation.earth_properties(layer, h),
                                    Base.tail(problem.earth.layers)), h)),
                        passed = falses(m), w = zeros(C, m), q = zeros(C, m, m),
                        κ = zeros(C, 2, m), λ = zeros(C, m), d = zeros(T, m),
                        relative_step = fill(T(Inf), m)))
                continue
            end
            pop!(targets)
            # Each mode that passed enters its point beside its last, or alone where it has
            # none or restarts.
            for mode in 1:m
                target.passed[mode] || continue
                point = P((g, target.w[mode], target.q[:, mode], target.κ[:, mode],
                    target.λ[mode], target.d[mode]))
                history[mode] = gap[mode] || isempty(history[mode]) ? (point,) :
                                (history[mode][end], point)
            end
            candidate = target
        end
        accepted = candidate.passed
        # A mode left without a root keeps its last accepted point alone, from which it
        # restarts.
        gap .= .!accepted
        for mode in 1:m
            gap[mode] && !isempty(history[mode]) && (history[mode] = (history[mode][end],))
        end
        # Under the control `tm_pole` the secant method in v = √(b − Γ²) seeks a root from the
        # TM pole, over the roots of the modes. `validate` refuses the control under a
        # prescription. The loop keeps the root where its attenuation and phase constants
        # are positive and where it is no root of a mode.
        qb = fill(C(NaN), m, 1)
        if tm_pole
            b = let γ² = earth.ẑ .* earth.ŷ
                prod(γ²) / sum(γ²)
            end
            v = sqrt(b) / 100
            taken = candidate.w[accepted]
            pole = zeros(C, m)
            # The frequency and its media, as the last target left them. The transverse
            # wavenumbers of the start continue the directions of a bound mode.
            rb = let s = s, media = media,
                κb = copy(to_buffer!(buffers, b - v^2, (1 - im, 1 + im)).earth.κ)

                secant(
                    x -> modal!(formulation, M,
                        to_buffer!(formulation, buffers, b - x^2, κb), input,
                        media, s, options) === nothing ? nothing :
                         x * objective(taken, pole, M, qb, b - x^2, formulation, s),
                    v, v + v / 10,
                    (x, y) -> abs(sqrt(b)) / 1000 < abs(y) < 2 * abs(sqrt(b)) ? y : nothing;
                    rtol, max_evals)
            end
            γb = sqrt(b - rb.x^2)
            rb.miss <= rtol && real(γb) > 0 && imag(γb) > 0 &&
                all(t -> abs(b - rb.x^2 - t) > sqrt(rtol) * abs(t), taken) &&
                (Γb[1, k] = γb; qb .= pole)
        end
        # Each current vector takes a largest entry of one. Where entries share the largest
        # modulus, as on a symmetric line, the first of them is the one.
        for vector in Iterators.flatten((eachcol(candidate.q), eachcol(qb)))
            largest = maximum(abs, vector)
            vector ./= vector[something(
                findfirst(x -> abs(x) >= (1 - 1e-10) * largest, vector),
                argmax(abs.(vector)))]
        end
        Tb[:, :, k] .= qb
        # Under a prescription, `Zk` and `Yk` hold the pair of the point, the pair of the
        # frequency. The solved modes form theirs, or none.
        solve!(Zk, Yk, view(Γ, :, k), view(Ti,:,:,k), prescription,
            (modes = Eigen(candidate.w, candidate.q), κ = candidate.κ, accepted),
            formulation, buffers, input, media, s, options) === nothing || push!(formed, k)
        if options.trace
            trace.relative_step[:, k] .= candidate.relative_step
            trace.evaluations[:, k] .= evaluations
            trace.halvings[:, k] .= halvings
            trace.accepted[:, k] .= accepted
        end
    end
    return formed
end

"""
$(TYPEDSIGNATURES)

Check the controls of the loop of the modes in the options of a computation by a formulation
with modes. The caps `max_evals` and `max_halvings` count evaluations of the modal matrix in
one search and halvings of one frequency step. The tolerances `rtol` and `step_rtol` are
relative, of a solved root and of a frequency step. Where the formulation prescribes no
``\\Gamma``, the method also checks that the formula of its slot `modes` serves the loop that
solves it (see [`Modes`](@ref)).

# Arguments

- `options`: computation options of the backend, with the controls of the loop.
- `formulation`: formulation with a formula of [`Modes`](@ref) in its slot `modes`.

# Returns

- `options`, unchanged.

# Errors

- Throws `ArgumentError` for `max_evals` below 1 or `max_halvings` below 0.
- Throws `ArgumentError` for an `rtol` or a `step_rtol` that is not finite and positive.
- Throws `ArgumentError` for `tm_pole` under a prescription of the formulation.
- Throws `DomainError` for a formula other than `:fan2009` in the slot `modes` where the
  formulation prescribes no ``\\Gamma``.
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
    # The root from the TM pole belongs to the solved modal equation. Under a prescription the
    # modal matrix has no such pole.
    source_wavenumber(formulation) === () || !options.tm_pole ||
        throw(ArgumentError(
            "tm_pole seeks a root where the loop solves Γx, and the formulation prescribes Γ"))
    source_wavenumber(formulation) === () && validate(formulation.modes, ())
    return options
end

"""
$(TYPEDSIGNATURES)

Return the line parameters of `problem` with its modes, the last step of [`compute`](@ref) on
either backend. The slot `modes` of `formulation` stores the formula that continues the modes
from one frequency to the next. The method checks the controls of the loop, and the loop of
[`solve!`](@ref) over the frequencies finds the roots and writes `Z` and `Y`. The terminals of
the record are those that the reductions of the formulation keep.

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `input`: numerical input of the formulation.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: preallocated arrays of the formulation, with the modal matrix `M`.
- `options`: backend controls, of which the loop of the modes reads six.
  - `max_evals`: the largest number of evaluations of the modal matrix in one search.
  - `rtol`: the largest relative step of a solved ``\\Gamma^2`` at its root, or of
    ``v = \\sqrt{b - \\Gamma^2}`` for the root from the TM pole. The step at ``\\Gamma^2`` is
    relative to its distance from the nearer of the ``\\gamma^2`` of the air and of the earth.
    It is also the largest
    residual of the modal equation at an accepted mode, relative to its terms.
  - `step_rtol`: the largest distance of a mode from its predictor in an accepted step.
  - `max_halvings`: the largest number of halvings of the step of a mode.
  - `tm_pole`: whether the loop also seeks the root that issues from the TM pole of the
    interface. `Z`, `Y`, `Yc` and `H` do not read that root.
  - `trace`: whether the record keeps the steps of the loop.

# Returns

- A [`PropagationParameters`](@ref) record. Its `roots` cover every frequency of
  `problem`, with the roots that the loop accepted, and NaN for a mode that it did not.
  Under a prescription every mode is an eigenpair of `Y Z`, accepted or not. Its
  `parameters`, `Yc` and `H` cover the frequencies where the modes form the pair. Under a
  prescription, those are all the frequencies. The arrays of the trace of `parameters` are
  empty. Under the option `trace`, its own trace keeps the steps of the loop.

# Errors

- Throws the errors of [`validate`](@ref) on the controls of the loop.
"""
function solve(problem::LineParametersProblem{T}, input,
        formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}},
        buffers, options::ComputationOptions) where {T <: Real}
    validate(options, formulation)
    C = Complex{T}
    m = size(buffers.M, 1)
    nf = length(problem.frequencies)
    Z = Array{C, 3}(undef, m, m, nf)
    Y = Array{C, 3}(undef, m, m, nf)
    # The modes, and the root from the TM pole of the interface with its current vector, NaN
    # where none.
    roots = ((Γ = Matrix{C}(undef, m, nf), Ti = Array{C, 3}(undef, m, m, nf)),
        (Γ = fill(C(NaN), 1, nf), Ti = fill(C(NaN), m, 1, nf)))
    # The steps of the loop, mode × frequency, where the computation keeps them.
    order = options.trace ? (m, nf) : (0, 0)
    trace = (relative_step = Matrix{T}(undef, order), evaluations = zeros(Int, order),
        halvings = zeros(Int, order), accepted = falses(order))
    formed = solve!(Z, Y, roots, trace, problem, input, formulation, buffers, options)
    empty = Array{C, 3}(undef, 0, 0, 0)
    parameters = LineParameters{T}(Z[:, :, formed], Y[:, :, formed],
        problem.frequencies[formed], reductions(problem.system, formulation.options).terminals,
        convert(T, problem.system.line_length), formulation,
        (Z = empty, P = empty, Zin = empty, Pin = empty, Zg = empty, Pg = empty))
    return PropagationParameters(parameters, problem.frequencies, roots, trace)
end
