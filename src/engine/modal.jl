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

where ``M_g`` is the earth-return term of the cables and ``c_i`` the cable of conductor
``i``. No voltage of the earth enters. Any other line takes `Z` and `Y` of
[`solve!`](@ref) at the point.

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

- `M`, with computed entries \\[Ω/m\\].
"""
function modal!(formulation::CoaxialFormulation, M::AbstractMatrix, buffers,
        input::CoaxialInput, media, s, options)
    (; Zin, Pin, Zg) = buffers
    w = buffers.Γx[]^2
    places = (Tuple(formulation.earth_impedance)..., Tuple(formulation.earth_admittance)...)
    if isempty(input.bundles) && isempty(input.eliminated) &&
       !formulation.options.transposition && allequal(places)
        modal!(first(places), Zg, buffers, input, media, s)
        for j in eachindex(input.cable), i in eachindex(input.cable)

            M[i, j] = Zin[i, j] - w / s * Pin[i, j] + Zg[input.cable[i], input.cable[j]]
        end
    else
        Y = similar(M)
        solve!(M, Y, formulation, buffers, input, media, s, options)
        M .-= w .* inv(Y)
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`, and its derivative
in ``\\Gamma_x`` into `∂M`. The derivative is the central difference

```math
\\frac{\\partial \\mathbf M}{\\partial \\Gamma_x} \\approx
\\frac{\\mathbf M(\\Gamma_x + h) - \\mathbf M(\\Gamma_x - h)}{2h}, \\qquad
h = \\frac{\\Gamma_x}{10^4}.
```

At each of the two points, each medium takes the root of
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
- `options`: computation controls, of which the coaxial formulas read none.

# Returns

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`.
"""
function modal!(formulation::CoaxialFormulation, M::AbstractMatrix, ∂M::AbstractMatrix,
        buffers, input::CoaxialInput, media, s, options)
    (; earth) = buffers
    Γ = buffers.Γx[]
    near = (earth.κ[1], earth.κ[2])
    h = Γ / 10000
    for (D, point) in ((∂M, Γ + h), (M, Γ - h))
        buffers.Γx[] = point
        for t in 1:2
            κ = sqrt(earth.ẑ[t] * earth.ŷ[t] - point^2)
            earth.κ[t] = real(nominal(κ) * conj(nominal(near[t]))) < 0 ? -κ : κ
        end
        modal!(formulation, D, buffers, input, media, s, options)
    end
    ∂M .= (∂M .- M) ./ (2 * h)
    buffers.Γx[] = Γ
    earth.κ .= near
    return modal!(formulation, M, buffers, input, media, s, options)
end

"""
    modes(prescription, formulation, buffers, input, media, s, predicted, κ, options)

Return the modes of the line at one frequency, continued from the predicted ones. The modes
are the roots ``\\Gamma^2`` of the modal equation

```math
\\det\\left(\\mathbf Z(\\Gamma_x) - \\Gamma^2 \\mathbf Y(\\Gamma_x)^{-1}\\right) = 0
```

with their current vectors, in the order of the predicted ones. The prescription of the
earth formulas gives ``\\Gamma_x``. Under a value or a medium, `Z` and `Y` do not depend on
``\\Gamma``. The modes are then the eigenpairs of `Y Z` at the point, and the formula of the
slot `modes` continues them. Where the earth formulas prescribe none, ``\\Gamma_x = \\Gamma``,
and [`root`](@ref) seeks each mode from its predictor.

# Arguments

- `prescription`: `()` for none, a number \\[1/m\\], or the [`EarthLayer`](@ref) of a medium.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled
  and the point of the prescription set.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `predicted`: the `LinearAlgebra.Eigen` of the predicted ``\\Gamma^2`` \\[1/m²\\] and current
  vectors.
- `κ`: the predicted transverse wavenumbers \\[1/m\\], medium × mode.
- `options`: computation controls, with `max_evals`, `rtol` and `step_rtol`.

# Returns

- A named tuple of the modes of the frequency, with these entries.
  - `modes`: the `Eigen` of ``\\Gamma^2`` and the current vectors.
  - `miss`: the backward error of each eigenpair of `Y Z`, or the distance of each
    ``\\Gamma^2`` from its root that the last step of its search estimates.
  - `κ`: the transverse wavenumbers of each mode.
  - Under a value or a medium, `Z` \\[Ω/m\\] and `Y` \\[S/m\\] of the point.
"""
function modes end

# Γ prescribed: the formula of the slot continues the eigenpairs of Y Z at the point. It can
# leave a mode above `rtol`, or give one eigenpair to two modes. Each mode then takes the
# free eigenpair of Y Z nearest to its predictor, the nearest first. The modes of a cluster take
# the vectors of its eigenvalues by their predicted vectors.
function modes(::Union{Number, EarthLayer}, formulation::Union{CoaxialFormulation, FEM},
        buffers, input, media, s, predicted::Eigen{Complex{T}}, κ,
        options) where {T <: Real}
    (; rtol) = options
    m = length(predicted.values)
    C = Complex{T}
    Zx = Matrix{C}(undef, m, m)
    Yx = Matrix{C}(undef, m, m)
    solve!(Zx, Yx, formulation, buffers, input, media, s, options)
    A = Yx * Zx
    scale = opnorm(A, Inf)
    E = formulation.modes(A, predicted, s)
    miss = [norm(A * q .- λ .* q, Inf) / ((scale + abs(λ)) * norm(q, Inf))
            for (λ, q) in zip(E.values, eachcol(E.vectors))]
    miss[.!isfinite.(miss)] .= T(Inf)
    shared = any(a < b &&
                 abs(E.values[a] - E.values[b]) <= sqrt(rtol) * abs(E.values[b]) &&
                 abs(dot(view(E.vectors, :, a), view(E.vectors, :, b))) >
                 0.999 * norm(view(E.vectors, :, a)) * norm(view(E.vectors, :, b))
    for a in 1:m, b in 1:m)
    (shared || any(>(rtol), miss)) || return (modes = E, miss, κ, Z = Zx, Y = Yx)
    F = eigen(A)
    γ₁² = buffers.earth.ẑ[1] * buffers.earth.ŷ[1]
    chosen = zeros(Int, m)
    for _ in 1:m
        nearest = (T(Inf), 0, 0)
        for mode in 1:m, c in 1:m

            (iszero(chosen[mode]) && !(c in chosen)) || continue
            d = abs(F.values[c] / γ₁² - predicted.values[mode] / γ₁²) /
                max(abs(predicted.values[mode] / γ₁² - 1), 1e-3)
            d < nearest[1] && (nearest = (d, mode, c))
        end
        chosen[nearest[2]] = nearest[3]
    end
    values = F.values[chosen]
    seen = falses(m)
    for mode in 1:m
        seen[mode] && continue
        members = [other
                   for other in mode:m
                   if other == mode ||
                      abs(values[other] - values[mode]) <= abs(values[mode]) / 1000]
        seen[members] .= true
        length(members) > 1 || continue
        free = chosen[members]
        for member in members
            p = view(predicted.vectors, :, member)
            c = argmax([abs(dot(p, view(F.vectors, :, i))) / norm(view(F.vectors, :, i))
                        for i in free])
            chosen[member] = popat!(free, c)
        end
    end
    return (modes = Eigen(F.values[chosen], F.vectors[:, chosen]),
        miss = [norm(A * q .- λ .* q, Inf) / ((scale + abs(λ)) * norm(q, Inf))
                for (λ, q) in zip(F.values[chosen], eachcol(F.vectors[:, chosen]))],
        κ, Z = Zx, Y = Yx)
end

# None prescribed: Γx solved. `root` seeks each mode from its predictor, above the cut of the
# air. Where that search does not converge, or ends further than `step_rtol` from the
# predictor, a second search can cross the cut. The mode keeps the root nearer to its
# predictor. A mode within 1e-3 of one before it divides out the roots of that cluster.
#
# The modes of a cluster then take the vectors of the modal matrix at their root. The formula
# of the slot matches those vectors to their predicted ones. Last, a mode that did not
# converge, or that shares its root and vector with another, divides out the roots of all
# others. Its search runs above the cut and then across it, and the mode keeps a root that it
# finds.
function modes(::Tuple{}, formulation::Union{CoaxialFormulation, FEM}, buffers, input,
        media, s, predicted::Eigen{Complex{T}}, κp, options) where {T <: Real}
    (; earth) = buffers
    (; rtol, step_rtol) = options
    m = length(predicted.values)
    C = Complex{T}
    wp = predicted.values
    γ₁² = earth.ẑ[1] * earth.ŷ[1]
    M = Matrix{C}(undef, m, m)
    w = copy(wp)
    q = copy(predicted.vectors)
    miss = fill(T(Inf), m)
    κ = copy(κp)
    for mode in 1:m
        taken = C[w[other]
                  for other in 1:(mode - 1)
                  if miss[other] <= rtol &&
                     abs(wp[other] - wp[mode]) <= abs(wp[mode]) / 1000]
        # A search that stays above the cut of the air starts above it.
        above = imag(wp[mode]) > 0 ? wp[mode] :
                complex(real(wp[mode]), max(abs(imag(wp[mode])), eps(T) * abs(wp[mode])))
        near = view(κp, :, mode)
        found = root(formulation, M, buffers, input, media, s, predicted, mode, above,
            T(Inf), taken, near, options)
        if found.miss > rtol ||
           abs(found.w / γ₁² - wp[mode] / γ₁²) / max(abs(wp[mode] / γ₁² - 1), 1e-3) >
           step_rtol
            across = root(formulation, M, buffers, input, media, s, predicted, mode,
                wp[mode], real(nominal(γ₁²)), taken, near, options)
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
        buffers.Γx[] = sqrt(w[mode])
        earth.κ .= view(κ, :, mode)
        # A root where the Sommerfeld integrals have no path keeps the vectors of its search.
        try
            modal!(formulation, M, buffers, input, media, s, options)
        catch err
            err isa DomainError || rethrow()
            continue
        end
        E = formulation.modes(M, Eigen(zeros(C, m), q), s)
        q[:, members] .= E.vectors[:, members]
    end
    for mode in 1:m
        miss[mode] <= rtol &&
            !any(
                other -> miss[other] <= rtol &&
                         abs(w[other] - w[mode]) <= sqrt(rtol) * abs(w[mode]) &&
                         abs(dot(view(q, :, other), view(q, :, mode))) >
                         0.999 * norm(view(q, :, other)) * norm(view(q, :, mode)),
                1:(mode - 1)) && continue
        others = C[w[other] for other in 1:m if other != mode && miss[other] <= rtol]
        above = imag(wp[mode]) > 0 ? wp[mode] :
                complex(real(wp[mode]), max(abs(imag(wp[mode])), eps(T) * abs(wp[mode])))
        near = view(κp, :, mode)
        found = root(formulation, M, buffers, input, media, s, predicted, mode, above,
            T(Inf), others, near, options)
        found.miss <= rtol ||
            (found = root(formulation, M, buffers, input, media, s, predicted, mode,
                wp[mode], real(nominal(γ₁²)), others, near, options))
        found.miss <= rtol || continue
        w[mode], miss[mode] = found.w, found.miss
        q[:, mode] .= found.q
        κ[:, mode] .= found.κ
    end
    return (modes = Eigen(w, q), miss, κ)
end

"""
    root(formulation, M, buffers, input, media, s, predicted, mode, start, crossing, taken,
        near, options)

Return the root ``\\Gamma^2`` of the modal equation for one mode of `predicted`, with its
current vector. The secant method seeks it from `start`. At each evaluation the point is
``\\Gamma_x = \\Gamma``. Each medium takes the transverse wavenumber nearer to `near` of the two
roots of ``\\kappa^2 = \\gamma^2 - \\Gamma^2``. Then [`modal!`](@ref) writes the modal matrix
into `M`.

With no root `taken`, the search follows the eigenvalue of `M` whose vector the formula of
the slot `modes` matches to the mode's. The predicted vectors of the other modes
take part in that match. With roots taken, the search follows ``\\det \\mathbf M`` with those
roots divided out. Its vector is then the one of the eigenvalue of `M` nearest to zero.

The secant step estimates the distance of ``\\Gamma^2`` from the root, relative to
``\\Gamma^2``. A step is at most half of ``|\\Gamma^2|``. The search keeps ``\\Gamma^2`` above
the real axis, the cut of the air, where a bound mode lies. Where
``\\operatorname{Re} \\Gamma^2`` exceeds `crossing`, it continues the root of the air across
the cut. Elsewhere a step that would go below the axis halves the imaginary part of
``\\Gamma^2``. The search ends at a point where the Sommerfeld integrals of the earth do not
have a path.

# Arguments

- `formulation`: coaxial formulation, with a formula of [`Modes`](@ref) in its slot `modes`.
- `M`: destination of the modal matrix, of the order of the kept conductors \\[Ω/m\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `predicted`: the `LinearAlgebra.Eigen` of the predicted ``\\Gamma^2`` \\[1/m²\\] and current
  vectors of every mode.
- `mode`: index of the mode.
- `start`: the ``\\Gamma^2`` that the search starts from \\[1/m²\\].
- `crossing`: the real part of ``\\Gamma^2`` above which the search crosses the cut of the
  air \\[1/m²\\], or `Inf` where the search stays above the cut.
- `taken`: roots ``\\Gamma^2`` of other modes to divide out \\[1/m²\\].
- `near`: the transverse wavenumbers of the mode at its predictor \\[1/m\\], one per medium.
- `options`: computation controls, with `max_evals` and `rtol`.

# Returns

- A named tuple of the best point that the search evaluated, with these entries. The search
  makes at most `max_evals` evaluations.
  - `w`: the root ``\\Gamma^2`` \\[1/m²\\].
  - `q`: its current vector.
  - `miss`: its distance from the root.
  - `κ`: its transverse wavenumbers \\[1/m\\].
"""
function root(formulation::CoaxialFormulation,
        M::AbstractMatrix{Complex{T}}, buffers, input, media, s, predicted::Eigen,
        mode::Integer, start::Complex, crossing::Real, taken, near,
        options) where {T <: Real}
    (; earth) = buffers
    (; max_evals, rtol) = options
    C = Complex{T}
    vectors = copy(predicted.vectors)
    q = vectors[:, mode]
    wa, μa, wb = start, C(NaN, NaN), start
    found = (w = start, q, miss = T(Inf), κ = collect(near))
    used = 0
    while used < max_evals
        buffers.Γx[] = sqrt(wb)
        for t in 1:2
            κ = sqrt(earth.ẑ[t] * earth.ŷ[t] - wb)
            earth.κ[t] = real(nominal(κ) * conj(nominal(near[t]))) < 0 ? -κ : κ
        end
        try
            modal!(formulation, M, buffers, input, media, s, options)
        catch err
            err isa DomainError || rethrow()
            break
        end
        used += 1
        μb = if isempty(taken)
            vectors[:, mode] .= q
            E = formulation.modes(M, Eigen(zeros(C, length(predicted.values)), vectors), s)
            q = E.vectors[:, mode]
            E.values[mode]
        else
            E = eigen(M)
            q = E.vectors[:, argmin(abs.(E.values))]
            prod(E.values) / prod(wb .- taken)
        end
        slope = (μb - μa) / (wb - wa)
        known = isfinite(slope) && !iszero(slope)
        Δ = known ? -μb / slope : wb / 1000
        miss = iszero(μb) ? zero(T) : known ? T(abs(Δ) / abs(wb)) : T(Inf)
        miss < found.miss && (found = (w = wb, q, miss, κ = copy(earth.κ)))
        miss <= rtol && break
        abs(Δ) > abs(wb) / 2 && (Δ *= abs(wb) / (2 * abs(Δ)))
        next = wb + Δ
        imag(next) > 0 || real(next) > crossing ||
            (next = complex(real(next), imag(wb) / 2))
        wa, μa, wb = wb, μb, next
    end
    return found
end

"""
    root(formulation, M, buffers, input, media, s, b, start, taken, near, options)

Return the root ``\\Gamma^2`` of the modal equation that issues from the branch point `b` of
the modal matrix, with its current vector. At the TM pole of the interface,
``b = \\gamma_1^2 \\gamma_2^2 / (\\gamma_1^2 + \\gamma_2^2)``, the matrix grows as ``1/v`` with
``v = \\sqrt{b - \\Gamma^2}`` [Olsen1978](@cite).

The secant method seeks the root in ``v`` from `start`, on ``v \\det \\mathbf M`` with the
roots `taken` divided out. Near `b` that function is linear and odd in ``v``. Each evaluation
sets ``\\Gamma_x = \\Gamma``. Each medium then takes the root of
``\\kappa^2 = \\gamma^2 - \\Gamma^2`` nearer to `near`. Then [`modal!`](@ref) writes the modal
matrix into `M`. The vector is the one of the eigenvalue of `M` nearest to zero.

The search ends where ``|v|`` leaves the interval from ``10^{-3} |\\sqrt b|`` to
``2 |\\sqrt b|``. Closer to `b`, the TM pole of the Sommerfeld integrals lies on their path
closer than the quadrature resolves. The search also ends at a point where the Sommerfeld
integrals of the earth do not have a path.

# Arguments

- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `M`: destination of the modal matrix, of the order of the kept conductors \\[Ω/m\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `b`: the branch point \\[1/m²\\].
- `start`: the ``v`` that the search starts from \\[1/m\\].
- `taken`: roots ``\\Gamma^2`` of the modes to divide out \\[1/m²\\].
- `near`: the transverse wavenumbers at the start \\[1/m\\], one per medium.
- `options`: computation controls, with `max_evals` and `rtol`.

# Returns

- A named tuple of the best point that the search evaluated, with these entries. The search
  makes at most `max_evals` evaluations.
  - `w`: the root ``\\Gamma^2`` \\[1/m²\\].
  - `q`: its current vector.
  - `miss`: its distance from the root, relative to ``\\Gamma^2``.
  - `κ`: its transverse wavenumbers \\[1/m\\].
"""
function root(formulation::Union{CoaxialFormulation, FEM},
        M::AbstractMatrix{Complex{T}}, buffers, input, media, s, b::Complex, start::Complex,
        taken, near, options) where {T <: Real}
    (; earth) = buffers
    (; max_evals, rtol) = options
    C = Complex{T}
    reach = abs(sqrt(b))
    va, ha, vb = start, C(NaN, NaN), start
    found = (w = b - start^2, q = zeros(C, size(M, 1)), miss = T(Inf), κ = collect(near))
    used = 0
    while used < max_evals && reach / 1000 < abs(vb) < 2 * reach
        w = b - vb^2
        buffers.Γx[] = sqrt(w)
        for t in 1:2
            κ = sqrt(earth.ẑ[t] * earth.ŷ[t] - w)
            earth.κ[t] = real(nominal(κ) * conj(nominal(near[t]))) < 0 ? -κ : κ
        end
        try
            modal!(formulation, M, buffers, input, media, s, options)
        catch err
            err isa DomainError || rethrow()
            break
        end
        used += 1
        E = eigen(M)
        q = E.vectors[:, argmin(abs.(E.values))]
        hb = vb * prod(E.values) / prod(w .- taken)
        slope = (hb - ha) / (vb - va)
        known = isfinite(slope) && !iszero(slope)
        Δ = known ? -hb / slope : vb / 10
        # The step in v is the step 2 v dv in Γ².
        miss = iszero(hb) ? zero(T) : known ? T(2 * abs(vb * Δ) / abs(w)) : T(Inf)
        miss < found.miss && (found = (w = w, q, miss, κ = copy(earth.κ)))
        miss <= rtol && break
        va, ha, vb = vb, hb, vb + Δ
    end
    return found
end

"""
$(TYPEDSIGNATURES)

Write the series impedances and shunt admittances of one frequency that its modes `step`
belong to. Under a value or a medium prescribed, they are the pair of the point, which
[`modes`](@ref) used and returned.

# Arguments

- `Z`: destination series-impedance matrix \\[Ω/m\\].
- `Y`: destination shunt-admittance matrix \\[S/m\\].
- `prescription`: a number \\[1/m\\] or the [`EarthLayer`](@ref) of a medium.
- `step`: the modes of the frequency, as [`modes`](@ref) returns them.
- `formulation`: formulas and formulation controls.
- `buffers`: computation arrays of the frequency.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls.

# Returns

- `Z`, with computed entries \\[Ω/m\\]. The method also fills `Y`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}},
        ::Union{Number, EarthLayer}, step, formulation::Union{CoaxialFormulation, FEM},
        buffers, input, media, s, options) where {T <: Real}
    copyto!(Y, step.Y)
    return copyto!(Z, step.Z)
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
n_m = -\\frac{1}{2} \\mathbf q_m^{\\mathsf T}
\\frac{\\partial \\mathbf M}{\\partial \\Gamma}(\\Gamma_m) \\mathbf q_m,
```

where ``\\mathbf M`` is the modal matrix of [`modal!`](@ref) with ``\\Gamma_x = \\Gamma``. The
method of `modal!` with two destinations gives the derivative at the root, each medium with
the transverse wavenumber of the mode. The residue ``n_m`` is the characteristic
impedance of mode ``m``: series sources ``\\mathbf V_0`` at one point of the infinite line
launch the current ``\\mathbf q_m (\\mathbf q_m^{\\mathsf T} \\mathbf V_0)
e^{-\\Gamma_m x} / (2 n_m)`` in it.

The modes do not form a pair where:

- a mode did not converge,
- the real or the imaginary part of a ``\\Gamma_m`` is not positive,
- the condition number of ``\\mathbf T`` is ``10^8`` or more,
- a mode has net current, and
  ``-\\operatorname{Im}(\\Gamma_m^2 / \\gamma_2^2) > 2.5``,
- a residue is zero or not finite.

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
- `()`: none prescribed.
- `step`: the modes of the frequency, as [`modes`](@ref) returns them.
- `formulation`: formulas and formulation controls.
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: computation controls, with `rtol`.

# Returns

- `Z`, with computed entries \\[Ω/m\\], and `Y` filled. Where the modes do not form a pair,
  `nothing`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}}, ::Tuple{},
        step, formulation::Union{CoaxialFormulation, FEM}, buffers, input, media, s,
        options)::Union{Nothing, AbstractMatrix{Complex{T}}} where {T <: Real}
    (; earth) = buffers
    Ti = step.modes.vectors
    Γ = sqrt.(step.modes.values)
    (all(<=(options.rtol), step.miss) && all(g -> real(g) > 0 && imag(g) > 0, Γ) &&
     cond(Ti) < 1e8) || return nothing
    γ₂² = earth.ẑ[2] * earth.ŷ[2]
    for mode in eachindex(Γ)
        q = view(Ti, :, mode)
        -imag(Γ[mode]^2 / γ₂²) > 2.5 && abs(sum(q)) > 1e-6 * norm(q) && return nothing
    end
    n = similar(Γ)
    for mode in eachindex(Γ)
        buffers.Γx[] = Γ[mode]
        earth.κ .= view(step.κ, :, mode)
        # Where the Sommerfeld integrals do not have a path, the modes do not form a pair.
        try
            modal!(formulation, Z, Y, buffers, input, media, s, options)
        catch err
            err isa DomainError || rethrow()
            return nothing
        end
        q = view(Ti, :, mode)
        n[mode] = -transpose(q) * Y * q / 2
    end
    all(x -> isfinite(x) && !iszero(x), n) || return nothing
    V = transpose(inv(Ti)) * Diagonal(n)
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
eigenpairs of `Y Z`. Where the earth formulas prescribe none, the loop solves ``\\Gamma_x``.

Each mode is then a root of the modal equation of [`modal!`](@ref) with
``\\Gamma_x = \\Gamma``. Where the solved modes form a pair, their transformation to the phase
domain gives `Z` and `Y`. The method of [`solve!`](@ref) on the solved modes lists where they
form none, as for a bare conductor in the earth at low frequency.

Where the loop solves ``\\Gamma_x``, a root of the modal equation can lie near the TM pole of
the air-earth interface, at ``b = \\gamma_1^2 \\gamma_2^2 / (\\gamma_1^2 + \\gamma_2^2)``. The
loop seeks it under the control `tm_pole`. Once the loop accepts the modes of a frequency,
[`root`](@ref) then seeks that root from `b` and divides out the roots of the modes. The
loop keeps the root where its attenuation and phase constants are positive and where it is
no root of a mode. `Z` and `Y` do not read that root.

The loop follows the modes along the frequencies. At the first frequency, the modes take the
eigenpairs of `Y Z` at the point of the prescription, or at zero. Their order is that of the
modulus of their eigenvalue. At a later frequency, the last accepted points predict each
mode. From one point, ``\\Gamma^2`` grows as the trace of `Y Z` at the point of the
prescription. From two, ``\\Gamma^2`` follows the power law of the frequency through them.

Each current vector follows the line through the two points, at most as far again as they
are apart. The loop accepts a step where:

- all modes converged,
- two modes never share both a root and a current vector,
- each ``\\Gamma^2`` lies within `step_rtol` of its predicted value,
- each current vector outside a cluster lies within `step_rtol` of its predicted one.

The distance of a current vector is the largest entry of its difference from the predicted
one. Both vectors have a largest entry of one. The distance of ``\\Gamma^2`` is that of
``\\Gamma^2 / \\gamma_1^2 - 1``, relative to the predicted value, with ``\\gamma_1`` the
propagation constant of the air. A cluster is a set of modes whose ``\\Gamma^2`` lie within
``10^{-3}`` of each other.

Where the loop does not accept a step, it halves the step, at most `max_halvings` times.
After `max_halvings` halvings, it takes the step without acceptance. A middle step that the
loop takes so leaves the rest of the interval to one step. The media of a middle step are
the air and the equivalent earth of its own frequency.

The transverse wavenumbers of the air and of the earth follow each solved mode. At each
evaluation of the modal matrix, each medium takes the root of
``\\kappa^2 = \\gamma^2 - \\Gamma^2`` nearer to the mode's at its predictor. At the first
frequency, the roots have a positive real part for a bound mode.

The current vectors of the modes of a transposed line start from the real basis of the
discrete Fourier transform.

# Arguments

- `Z`: destination series impedances \\[Ω/m\\], by row, column, and frequency. A frequency
  where the modes do not form the pair is NaN.
- `Y`: destination shunt admittances \\[S/m\\], in the same order.
- `roots`: destinations of the roots in two sets, each with `Γ` \\[1/m\\] and the current
  vectors `Ti`. On entry, the second set is NaN.
- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: coaxial or finite-element formulation, with a formula of [`Modes`](@ref) in
  its slot `modes`.
- `buffers`: preallocated material, matrix, and formula arrays.
- `input`: numerical input of the formulation.
- `options`: computation controls, with `max_evals`, `rtol`, `step_rtol`, `max_halvings` and
  `tm_pole`.

# Returns

- `Z`, with computed entries \\[Ω/m\\]. The method also fills `Y` and `roots`.
"""
function solve!(
        Z::AbstractArray{Complex{T}, 3}, Y::AbstractArray{Complex{T}, 3},
        roots::NTuple{2, NamedTuple{(:Γ, :Ti)}}, problem::LineParametersProblem{T},
        formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}},
        buffers, input, options::ComputationOptions
) where {T <: Real}
    (; earth) = buffers
    (; rtol, step_rtol, max_halvings, tm_pole) = options
    (; Γ, Ti) = roots[1]
    Γb, Tb = roots[2].Γ, roots[2].Ti
    C = Complex{T}
    m = size(Z, 1)
    # What the formulation or its earth formulas prescribe for the longitudinal wavenumber:
    # none, one value, or a medium.
    prescription = foldl((a, b) -> a === () ? b : a,
        map(options -> hasproperty(options, :Γ) ? options.Γ : (),
            (formulation.options, map(formula -> formula.options, formulation.formulas)...)))
    # The root from the TM pole belongs to the solved modal equation. Under a prescription the
    # modal matrix has no such pole.
    prescription === () || !tm_pole ||
        throw(ArgumentError(
            "tm_pole seeks a root where the loop solves Γx, and the formulation prescribes Γ"))
    M = Matrix{C}(undef, m, m)
    Zx = Matrix{C}(undef, m, m)
    Yx = Matrix{C}(undef, m, m)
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
    # Each accepted point stores its frequency, Γ² and current vectors, and the transverse
    # wavenumbers of the media, medium × mode. The loop keeps the last two.
    points = Tuple{T, Eigen{C, C, Matrix{C}, Vector{C}}, Matrix{C}}[]
    for (k, f) in enumerate(problem.frequencies)
        # A target is a frequency on the way to f with the number of halvings that led to it.
        targets = [(f, isempty(points) ? max_halvings : 0)]
        local s, step, media
        while !isempty(targets)
            g, level = targets[end]
            s = C(im * (2 * π * g))
            # The media of a target are the air and the equivalent earth of its own frequency.
            media = (first(problem.earth.layers),
                formulation.equivalent_earth(
                    map(layer -> formulation.earth_properties(layer, g),
                        Base.tail(problem.earth.layers)), g))
            to_buffer!(formulation, buffers, input, media, g, problem.temperature)
            buffers.Γx[] = Γx(prescription, s)
            earth.κ .= sqrt.(earth.ẑ .* earth.ŷ .- buffers.Γx[]^2)
            γ² = earth.ẑ .* earth.ŷ
            length(points) < 2 &&
                solve!(Zx, Yx, formulation, buffers, input, media, s, options)
            # The predictor, its vectors scaled to a largest entry of one below.
            values, vectors,
            near = if isempty(points)
                E = formulation.options.transposition ?
                    Eigen(diag(transpose(basis) * (Yx * Zx) * basis), C.(basis)) :
                    eigen(Yx * Zx)
                order = formulation.options.transposition ? (1:m) :
                        sortperm(E.values; by = abs)
                # The cut of the root of κ² lies on the positive imaginary axis for the air, and
                # on the negative one for the earth. Both roots have a positive real part for a
                # bound mode.
                E.values[order], E.vectors[:, order],
                [c * sqrt(j * (g - λ) / 2)
                 for (c, j, g) in ((1 - im, im, γ²[1]), (1 + im, -im, γ²[2])),
                λ in E.values[order]]
            elseif length(points) == 1
                (_, E1, κ1) = only(points)
                E1.values .* (tr(Yx * Zx) / sum(E1.values)), copy(E1.vectors), κ1
            else
                (f1, E1, _), (f2, E2, κ2) = points
                e = log(g / f2) / log(f2 / f1)
                a = clamp((g - f2) / (f2 - f1), -one(T), one(T))
                line = copy(E2.vectors)
                for mode in 1:m
                    # A vector at a right angle to the one before, as a member of a cluster
                    # can turn, keeps its last.
                    q1, q2 = view(E1.vectors, :, mode), view(E2.vectors, :, mode)
                    back = q1 .* (dot(q2, q2) / dot(q2, q1))
                    all(isfinite, back) && (line[:, mode] .= q2 .+ a .* (q2 .- back))
                end
                E2.values .* (E2.values ./ E1.values) .^ e, line, κ2
            end
            for vector in eachcol(vectors)
                largest = maximum(abs, vector)
                vector ./= vector[something(
                    findfirst(x -> abs(x) >= (1 - 1e-10) * largest, vector),
                    argmax(abs.(vector)))]
            end
            # Of the two roots of each κ² at the predicted Γ², the one nearer to the last.
            κp = similar(near)
            for mode in 1:m, t in 1:2

                κ = sqrt(γ²[t] - values[mode])
                κp[t, mode] = real(nominal(κ) * conj(nominal(near[t, mode]))) < 0 ? -κ : κ
            end
            predicted = Eigen(values, vectors)
            step = modes(
                prescription, formulation, buffers, input, media, s, predicted, κp,
                options)
            w, q, miss = step.modes.values, step.modes.vectors, step.miss
            accepted = all(<=(rtol), miss)
            for mode in 1:m
                accepted || break
                clustered = false
                for other in 1:m
                    other == mode && continue
                    clustered |= abs(w[other] - w[mode]) <= abs(w[mode]) / 1000
                    # A mode shares its root and its current vector with one before it.
                    other < mode &&
                        abs(w[other] - w[mode]) <= sqrt(rtol) * abs(w[mode]) &&
                        abs(dot(view(q, :, other), view(q, :, mode))) >
                        0.999 * norm(view(q, :, other)) * norm(view(q, :, mode)) &&
                        (accepted = false)
                end
                accepted &= abs(w[mode] / γ²[1] - values[mode] / γ²[1]) /
                            max(abs(values[mode] / γ²[1] - 1), 1e-3) <= step_rtol
                # Inside a cluster the vectors turn freely among themselves.
                p = view(vectors, :, mode)
                clustered || (accepted &= maximum(abs,
                    view(q, :, mode) .* (dot(p, p) / dot(p, view(q, :, mode))) .- p) <=
                             step_rtol)
            end
            if !accepted && level < max_halvings
                targets[end] = (g, level + 1)
                push!(targets, ((first(points[end]) + g) / 2, level + 1))
                continue
            end
            pop!(targets)
            # A middle step taken without acceptance leaves the rest of the interval to one step.
            accepted || isempty(targets) ||
                (targets[end] = (first(targets[end]), max_halvings))
            # A mode not found keeps its predictor.
            kept = miss .<= rtol
            push!(points,
                (g,
                    Eigen(ifelse.(kept, w, values), ifelse.(transpose(kept), q, vectors)),
                    ifelse.(transpose(kept), step.κ, κp)))
            length(points) > 2 && popfirst!(points)
        end
        # Under the control `tm_pole`, where the loop solves Γx, `root` seeks a root from the TM
        # pole and divides out the roots of the modes. The loop keeps the root where its
        # attenuation and phase constants are positive and where it is no root of a mode.
        qb = fill(C(NaN), m, 1)
        if prescription === () && tm_pole
            γ² = earth.ẑ .* earth.ŷ
            b = prod(γ²) / sum(γ²)
            v = sqrt(b) / 100
            κb = ((1 - im) * sqrt(im * (γ²[1] - b + v^2) / 2),
                (1 + im) * sqrt(-im * (γ²[2] - b + v^2) / 2))
            taken = step.modes.values[step.miss .<= rtol]
            rb = root(formulation, M, buffers, input, media, s, b, v, taken, κb, options)
            γb = sqrt(rb.w)
            rb.miss <= rtol && real(γb) > 0 && imag(γb) > 0 &&
                all(t -> abs(rb.w - t) > sqrt(rtol) * abs(t), taken) &&
                (Γb[1, k] = γb; qb .= rb.q)
        end
        # Each current vector takes a largest entry of one. Where entries share the largest
        # modulus, as on a symmetric line, the first of them is the one.
        for vector in Iterators.flatten((eachcol(step.modes.vectors), eachcol(qb)))
            largest = maximum(abs, vector)
            vector ./= vector[something(
                findfirst(x -> abs(x) >= (1 - 1e-10) * largest, vector),
                argmax(abs.(vector)))]
        end
        # A mode whose search did not find a root is NaN.
        found = step.miss .<= rtol
        Γ[:, k] .= ifelse.(found, sqrt.(step.modes.values), C(NaN))
        Ti[:, :, k] .= ifelse.(transpose(found), step.modes.vectors, C(NaN))
        Tb[:, :, k] .= qb
        # A frequency whose modes do not form the pair is NaN.
        if solve!(view(Z,:,:,k), view(Y,:,:,k), prescription, step, formulation, buffers,
            input, media, s, options) === nothing
            Z[:, :, k] .= C(NaN)
            Y[:, :, k] .= C(NaN)
        end
    end
    return Z
end

"""
$(TYPEDSIGNATURES)

Check the controls of the loop of the modes in the options of a computation by a formulation
with modes. The caps `max_evals` and `max_halvings` count evaluations of the modal matrix in
one search and halvings of one frequency step. The tolerances `rtol` and `step_rtol` are
relative, of a solved root and of a frequency step.

# Arguments

- `options`: computation options of the backend, with the controls of the loop.
- `formulation`: formulation with a formula of [`Modes`](@ref) in its slot `modes`.

# Returns

- `options`, unchanged.

# Errors

- Throws `ArgumentError` for `max_evals` below 1 or `max_halvings` below 0.
- Throws `ArgumentError` for an `rtol` or a `step_rtol` that is not finite and positive.
"""
function validate(options::ComputationOptions,
        ::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}})
    options.max_evals >= 1 || throw(ArgumentError(
        "max_evals must be at least 1; received $(options.max_evals)"))
    options.max_halvings >= 0 || throw(ArgumentError(
        "max_halvings must be at least 0; received $(options.max_halvings)"))
    isfinite(options.rtol) && options.rtol > 0 || throw(ArgumentError(
        "rtol must be finite and positive; received $(options.rtol)"))
    isfinite(options.step_rtol) && options.step_rtol > 0 || throw(ArgumentError(
        "step_rtol must be finite and positive; received $(options.step_rtol)"))
    return options
end

"""
$(TYPEDSIGNATURES)

Compute the line parameters of `problem` with its modes. The slot `modes` of `formulation`
stores the formula that continues them from one frequency to the next. The method validates
the problem for the formulation and builds the numerical input and the buffers. The loop of
[`solve!`](@ref) over the frequencies then finds the roots and writes `Z` and `Y`.

# Arguments

- `LCMBackend`: backend that executes the coaxial formulas.
- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: coaxial formulas, with a formula of [`Modes`](@ref) in its slot `modes`.
- `options`: backend controls, of which the loop of the modes reads five.
  - `max_evals`: the largest number of evaluations of the modal matrix in one search.
  - `rtol`: the largest relative distance of a solved ``\\Gamma^2`` from its root,
    which the last secant step estimates. It is also the largest backward error of an
    eigenpair of `Y Z`.
  - `step_rtol`: the largest distance of a mode from its predictor in an accepted step.
  - `max_halvings`: the largest number of halvings of a step.
  - `tm_pole`: whether the loop also seeks the root that issues from the TM pole of the
    interface. `Z`, `Y`, `Yc` and `H` do not read that root.

# Returns

- A [`PropagationParameters`](@ref) record. Its `roots` cover every frequency of
  `problem`, with the roots that the searches found, and NaN where a search did not find
  one. Its `parameters`, `Yc` and `H` cover the frequencies where the modes form the pair.
  Under a prescription, those are all the frequencies. The arrays of the trace of
  `parameters` are empty.

# Errors

- Throws the errors of [`compute`](@ref) on the coaxial formulation.
"""
function compute(
        ::LCMBackend, problem::LineParametersProblem{T},
        formulation::CoaxialFormulation{<:Modes.Formula},
        options::ComputationOptions{LCMBackend}
) where {T <: Real}
    validate(options, formulation)
    validate(problem, formulation)
    input = CoaxialInput(problem, formulation.options)
    validate(input, formulation)
    validate(input, formulation, problem)
    validate(merge(domain(problem, formulation.options), domain(input, problem)), formulation)
    buffers = initialize_buffers(formulation, problem, input)
    validate(buffers.earth.equivalent, formulation.equivalent_earth, problem.frequencies)
    C = Complex{T}
    m = length(input.kept)
    nf = length(problem.frequencies)
    Z = Array{C, 3}(undef, m, m, nf)
    Y = Array{C, 3}(undef, m, m, nf)
    # The modes, and the root from the TM pole of the interface with its current vector, NaN
    # where none.
    roots = ((Γ = Matrix{C}(undef, m, nf), Ti = Array{C, 3}(undef, m, m, nf)),
        (Γ = fill(C(NaN), 1, nf), Ti = fill(C(NaN), m, 1, nf)))
    solve!(Z, Y, roots, problem, formulation, buffers, input, options)
    K = findall(k -> !isnan(Z[1, 1, k]), 1:nf)
    empty = Array{C, 3}(undef, 0, 0, 0)
    parameters = LineParameters{T}(Z[:, :, K], Y[:, :, K], problem.frequencies[K],
        input.terminals, convert(T, problem.system.line_length), formulation,
        (Z = empty, P = empty, Zin = empty, Pin = empty, Zg = empty, Pg = empty))
    return PropagationParameters(parameters, problem.frequencies, roots)
end
