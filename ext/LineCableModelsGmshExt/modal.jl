"""
$(TYPEDSIGNATURES)

Compute the line parameters of `problem` with its modes by finite elements. The slot `modes`
of `formulation` stores the formula that continues them from one frequency to the next. The
loop of [`solve!`](@ref) over the frequencies finds the roots and writes `Z` and `Y`, as for
the coaxial formulation. The model of the computation is the input of that loop. Each
evaluation of the loop is one sample on the run directory of the computation. For any number type of
`problem`, the backend computes the nominal problem with each number replaced by the
`Float64` value of its `nominal`.

# Arguments

- `GmshBackend`: backend that runs Gmsh and GetDP.
- `problem`: cables, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
- `formulation`: finite-element material laws, with a formula of `Modes` in its slot `modes`.
- `options`: mesh, solver and run-directory controls, and the controls of the loop of the
  modes.

# Returns

- A [`PropagationParameters`](@ref) record without uncertainty. The arrays of the trace of
  its `parameters` are empty.

# Errors

- Throws for invalid problem data or unavailable native executables.
- Retains the run directory of a computation that fails.
"""
function compute(::GmshBackend, problem::LineParametersProblem,
        formulation::FEM{<:Modes.Formula}, options::ComputationOptions{GmshBackend})
    validate(options, formulation)
    mapped = map(x -> Float64(nominal(x)), problem)
    validate(mapped, formulation)
    validate(domain(mapped, formulation.options), formulation)
    model = FieldModel(mapped, formulation)
    plan = reductions(mapped.system, formulation.options)
    validate(formulation.equivalent_earth(mapped, formulation.earth_properties),
        formulation.equivalent_earth, mapped.frequencies)
    C = ComplexF64
    n = length(plan.label)
    m = length(plan.kept)
    nf = length(mapped.frequencies)
    Z = Array{C, 3}(undef, m, m, nf)
    Y = Array{C, 3}(undef, m, m, nf)
    roots = ((Γ = Matrix{C}(undef, m, nf), Ti = Array{C, 3}(undef, m, m, nf)),
        (Γ = fill(C(NaN), 1, nf), Ti = fill(C(NaN), m, 1, nf)))
    directory(model, options) do path
        # The arrays of the reductions, the media and the point of the loop, and the run
        # directory. `primitives` and `trace` are the primitive matrices of one run and
        # their copy. `dual` has the arrays of the reduction of a matrix beside its
        # derivative, on the rows of both. Its `M` is the block matrix that the reduction
        # reads. `runs` keeps what each run of the modal matrix returned, by its point: the
        # complex frequency, Γx, and the transverse wavenumbers of the two media.
        rows = (kept = [plan.kept; n .+ plan.kept],
            eliminated = [plan.eliminated; n .+ plan.eliminated])
        buffers = merge(
            initialize_buffers(eliminate!, Float64, plan.kept, plan.eliminated),
            (
                earth = (ŷ = Vector{C}(undef, 2), ẑ = Vector{C}(undef, 2),
                    κ = Vector{C}(undef, 2)),
                Γx = Ref(zero(C)),
                ∂M = Matrix{C}(undef, m, m),
                primitives = (Z = Array{C, 3}(undef, n, n, 1),
                    P = Array{C, 3}(undef, n, n, 1)),
                trace = (Z = Array{C, 3}(undef, n, n, 1), P = Array{C, 3}(undef, n, n, 1)),
                dual = merge(
                    initialize_buffers(eliminate!, Float64, rows.kept, rows.eliminated),
                    (bundles = plan.bundles, kept = rows.kept,
                        eliminated = rows.eliminated, M = zeros(C, 2n, 2n))),
                directory = path,
                runs = Dict{NTuple{4, C},
                    @NamedTuple{Z::Array{C, 3}, P::Array{C, 3}, ∂Z::Array{C, 3},
                        ∂P::Array{C, 3}}}()))
        return solve!(Z, Y, roots, mapped, formulation, buffers, model, options)
    end
    K = findall(k -> !isnan(Z[1, 1, k]), 1:nf)
    empty = Array{C, 3}(undef, 0, 0, 0)
    parameters = LineParameters{Float64}(Z[:, :, K], Y[:, :, K], mapped.frequencies[K],
        plan.terminals, mapped.system.line_length, formulation,
        (Z = empty, P = empty, Zin = empty, Pin = empty, Zg = empty, Pg = empty))
    return PropagationParameters(parameters, mapped.frequencies, roots)
end

"""
$(TYPEDSIGNATURES)

Write the admittivity and the impedivity of the air and the equivalent earth at one frequency
into the buffers of the loop of the modes.

# Arguments

- `formulation`: finite-element formulation.
- `buffers`: computation arrays, with the record `earth`.
- `input`: the model of the computation.
- `media`: the air and the equivalent earth at the frequency.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- `buffers`, with `earth.ŷ` \\[S/m\\] and `earth.ẑ` \\[Ω/m\\] filled.
"""
function to_buffer!(formulation::FEM, buffers, input::FieldModel{T}, media, f,
        θ) where {T <: Real}
    s = Complex{T}(im * (2 * π * f))
    buffers.earth.ŷ .= map(medium -> admittivity(medium, s), media)
    buffers.earth.ẑ .= map(medium -> s * (μ₀ * medium.mu_r), media)
    return buffers
end

"""
$(TYPEDSIGNATURES)

Write the series impedances and shunt admittances of one frequency at the longitudinal
wavenumber in the buffers. They are those of the regular finite-element computation of the
frequency at that wavenumber. It is one sample on the run directory in the buffers, with the
earth of `media`. The native files compute the transverse wavenumbers of that sample.

# Arguments

- `Z`: destination series-impedance matrix \\[Ω/m\\].
- `Y`: destination shunt-admittance matrix \\[S/m\\].
- `formulation`: finite-element material laws and reduction controls.
- `buffers`: computation arrays. They have the arrays of the reductions and the point set.
  They also have the destinations of the primitive matrices with their trace, and the run
  directory.
- `input`: the model of the computation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: mesh, solver and run-directory controls.

# Returns

- `Z`, with computed entries \\[Ω/m\\]. The method also fills `Y`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}},
        formulation::FEM, buffers, input::FieldModel{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    sample = (f = imag(s) / (2 * π), Γ = buffers.Γx[], earth = last(media), κ = ())
    solve!(reshape(Z, size(Z)..., 1), reshape(Y, size(Y)..., 1), buffers.trace,
        buffers.primitives, buffers.directory, [sample], input, formulation, buffers,
        options)
    return Z
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`, and its derivative
in ``\\Gamma_x`` into `∂M`, from one finite-element run. The run is one sample on the run
directory in the buffers. The sample has the longitudinal and the transverse wavenumbers of
the point in the buffers and the earth of `media`. The buffers keep what
each run returned. A point that the loop evaluates again takes the matrices of its run, and
the method does not run it a second time.

The run returns the primitive matrices ``\\mathbf Z`` and ``\\mathbf P`` of the terminals
and their derivatives in ``\\Gamma_x^2``. With ``\\mathbf Z_r`` and ``\\mathbf P_r`` their
bundle and Kron reductions,

```math
\\mathbf M = \\mathbf Z_r - \\Gamma_x^2 \\mathbf P_r, \\qquad
\\frac{\\partial \\mathbf M}{\\partial \\Gamma_x} = 2 \\Gamma_x \\left(
\\frac{\\partial \\mathbf Z_r}{\\partial \\Gamma_x^2} - \\mathbf P_r -
\\Gamma_x^2 \\frac{\\partial \\mathbf P_r}{\\partial \\Gamma_x^2}\\right).
```

A matrix reduces beside its derivative. The Kron reduction of the block matrix
``\\begin{bmatrix} \\mathbf A & \\partial\\mathbf A \\\\ \\mathbf 0 & \\mathbf A \\end{bmatrix}``
is the same block matrix of the reduced ``\\mathbf A`` and its derivative. Under the ideal
transposition, ``\\mathbf P_r`` is the inverse of the transposed ``\\mathbf P_r^{-1}``, as
in the regular computation.

# Arguments

- `formulation`: finite-element material laws and reduction controls.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `∂M`: destination of the derivative \\[Ω\\].
- `buffers`: computation arrays, with the point set and the run directory. Its `runs` keep
  what each run returned, and its `dual` has the arrays of the reduction of a matrix
  beside its derivative.
- `input`: the model of the computation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: mesh, solver and run-directory controls.

# Returns

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`.

# Errors

- Throws `DomainError` where the run returns a nonfinite matrix, as at a point where a
  transverse wavenumber of a medium is close to zero. The loop of the modes ends a search
  there.
"""
function modal!(formulation::FEM, M::AbstractMatrix{Complex{T}},
        ∂M::AbstractMatrix{Complex{T}}, buffers, input::FieldModel{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    Γ = buffers.Γx[]
    κ = buffers.earth.κ
    n = length(input.label)
    m = size(M, 1)
    primitives = get!(buffers.runs, (s, Γ, κ[1], κ[2])) do
        sample = (f = imag(s) / (2 * π), Γ = Γ, earth = last(media), κ = (κ[1], κ[2]))
        meshes = run_gmsh(buffers.directory, input, [sample], options)
        run_getdp(buffers.directory, meshes, options)
        return post_process!(
            (Z = Array{Complex{T}, 3}(undef, n, n, 1),
                P = Array{Complex{T}, 3}(undef, n, n, 1),
                ∂Z = Array{Complex{T}, 3}(undef, n, n, 1),
                ∂P = Array{Complex{T}, 3}(undef, n, n, 1)),
            buffers.directory, input, meshes, options)
    end
    (; bundles, kept, eliminated, M_r, M_ee, M_ke, M_ek, pivots) = buffers.dual
    # The block matrix of a matrix A beside its derivative ∂A. Its lower left block is zero
    # from its allocation.
    block = buffers.dual.M
    A = view(block, 1:n, 1:n)
    ∂A = view(block, 1:n, (n + 1):(2n))
    # The kept matrices of the run stay as the run returned them. The reduced Z and its
    # derivative stay in the destinations while P reduces.
    A .= view(primitives.Z,:,:,1)
    ∂A .= view(primitives.∂Z,:,:,1)
    bundle!(A, bundles)
    bundle!(∂A, bundles)
    block[(n + 1):(2n), (n + 1):(2n)] .= A
    eliminate!(M_r, block, kept, eliminated, M_ee, M_ke, M_ek, pivots)
    M .= view(M_r, 1:m, 1:m)
    ∂M .= view(M_r, 1:m, (m + 1):(2m))
    A .= view(primitives.P,:,:,1)
    ∂A .= view(primitives.∂P,:,:,1)
    bundle!(A, bundles)
    bundle!(∂A, bundles)
    block[(n + 1):(2n), (n + 1):(2n)] .= A
    eliminate!(M_r, block, kept, eliminated, M_ee, M_ke, M_ek, pivots)
    P = view(M_r, 1:m, 1:m)
    ∂P = view(M_r, 1:m, (m + 1):(2m))
    if formulation.options.transposition
        Y = inv(P)
        ∂Y = -Y * ∂P * Y
        map(transposition!, (M, ∂M, Y, ∂Y))
        P .= inv(Y)
        ∂P .= -P * ∂Y * P
    end
    M .= M .- Γ^2 .* P
    ∂M .= (2 * Γ) .* (∂M .- P .- Γ^2 .* ∂P)
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`, from one
finite-element run. The run also gives the derivative, which this method leaves in the
buffers.

# Arguments

- `formulation`: finite-element material laws and reduction controls.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `buffers`: computation arrays, with the point set and the run directory.
- `input`: the model of the computation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: mesh, solver and run-directory controls.

# Returns

- `M`, with computed entries \\[Ω/m\\].
"""
function modal!(formulation::FEM, M::AbstractMatrix{Complex{T}}, buffers,
        input::FieldModel{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    return modal!(formulation, M, buffers.∂M, buffers, input, media, s, options)
end

"""
$(TYPEDSIGNATURES)

Return the root ``\\Gamma^2`` of the modal equation for one mode of `predicted`, with its
current vector. Newton's method seeks it from `start`. Each evaluation is one
finite-element run at the point ``\\Gamma_x = \\Gamma``. Each medium takes the transverse
wavenumber nearer to `near` of the two roots of ``\\kappa^2 = \\gamma^2 - \\Gamma^2``. The run
gives the modal matrix ``\\mathbf M`` and its derivative on one mesh.

With no root `taken`, the search follows the eigenvalue ``\\mu`` of ``\\mathbf M`` whose
vector ``\\mathbf q`` the formula of the slot `modes` matches to the mode's. The matrix is
symmetric, and the step in ``\\Gamma^2`` is

```math
\\Delta = -\\mu \\left(\\frac{\\mathbf q^{\\mathsf T}
\\dfrac{\\partial \\mathbf M}{\\partial \\Gamma^2} \\mathbf q}
{\\mathbf q^{\\mathsf T} \\mathbf q}\\right)^{-1}, \\qquad
\\frac{\\partial \\mathbf M}{\\partial \\Gamma^2} =
\\frac{1}{2 \\Gamma_x} \\frac{\\partial \\mathbf M}{\\partial \\Gamma_x}.
```

With roots ``t_i`` taken, the search follows ``\\det \\mathbf M`` with those roots divided
out. Its vector is then the one of the eigenvalue of ``\\mathbf M`` nearest to zero, and

```math
\\Delta = -\\left(\\operatorname{tr}\\left(\\mathbf M^{-1}
\\frac{\\partial \\mathbf M}{\\partial \\Gamma^2}\\right) -
\\sum_i \\frac{1}{\\Gamma^2 - t_i}\\right)^{-1}.
```

The modulus of the step, relative to ``\\Gamma^2``, estimates the distance of the point from
the root. A step is at most half of ``|\\Gamma^2|``. The search keeps ``\\Gamma^2`` above
the real axis, the cut of the air, as the method of the coaxial formulation does. Where
``\\operatorname{Re} \\Gamma^2`` exceeds `crossing`, it continues the root of the air across
the cut. The search ends at a point where the run returns a nonfinite matrix.

# Arguments

- `formulation`: finite-element formulation, with a formula of `Modes` in its slot `modes`.
- `M`: destination of the modal matrix, of the order of the kept conductors \\[Ω/m\\].
- `buffers`: computation arrays of the frequency, with the destination `∂M` of the
  derivative.
- `input`: the model of the computation.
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
function root(formulation::FEM, M::AbstractMatrix{Complex{T}}, buffers,
        input::FieldModel{T}, media, s, predicted::Eigen, mode::Integer,
        start::Complex, crossing::Real, taken, near,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    (; earth, ∂M) = buffers
    (; max_evals, rtol) = options
    C = Complex{T}
    vectors = copy(predicted.vectors)
    q = vectors[:, mode]
    w = start
    found = (w = start, q, miss = T(Inf), κ = collect(near))
    used = 0
    while used < max_evals
        buffers.Γx[] = sqrt(w)
        for t in 1:2
            κ = sqrt(earth.ẑ[t] * earth.ŷ[t] - w)
            earth.κ[t] = real(κ * conj(near[t])) < 0 ? -κ : κ
        end
        try
            modal!(formulation, M, ∂M, buffers, input, media, s, options)
        catch err
            err isa DomainError || rethrow()
            break
        end
        used += 1
        Δ = if isempty(taken)
            vectors[:, mode] .= q
            E = formulation.modes(M, Eigen(zeros(C, length(predicted.values)), vectors), s)
            q = E.vectors[:, mode]
            -E.values[mode] * (transpose(q) * q) * 2 * buffers.Γx[] /
            (transpose(q) * ∂M * q)
        else
            E = eigen(M)
            q = E.vectors[:, argmin(abs.(E.values))]
            -1 / (tr(M \ ∂M) / (2 * buffers.Γx[]) - sum(inv, w .- taken))
        end
        miss = isfinite(Δ) ? T(abs(Δ) / abs(w)) : T(Inf)
        miss < found.miss && (found = (w = w, q, miss, κ = copy(earth.κ)))
        miss <= rtol && break
        abs(Δ) > abs(w) / 2 && (Δ *= abs(w) / (2 * abs(Δ)))
        next = w + Δ
        imag(next) > 0 || real(next) > crossing ||
            (next = complex(real(next), imag(w) / 2))
        w = next
    end
    return found
end
