"""
$(TYPEDSIGNATURES)

Compute the line parameters of `problem` with its modes by finite elements. The slot `modes`
of `formulation` stores the formula that continues them from one frequency to the next.
[`solve`](@ref), as for the coaxial formulation, returns the record that the loop of
[`solve!`](@ref) over the frequencies writes. The model of the computation is the input of that loop. Each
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

- A [`PropagationParameters`](@ref LineCableModels.Engine.PropagationParameters) record without
  uncertainty. The arrays of the trace of its `parameters` are empty. Under the option
  `trace`, its own trace keeps the steps of the loop.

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
    equivalent = formulation.equivalent_earth(mapped, formulation.earth_properties)
    validate(equivalent, formulation.equivalent_earth, mapped.frequencies)
    C = ComplexF64
    n = length(plan.label)
    m = length(plan.kept)
    return directory(model, options) do path
        # The arrays of the reductions, the media and the point of the loop, the modal matrix
        # and its derivative, and the run directory. `primitives` and `trace` are the
        # primitive matrices of one run and their copy. `dual` has the arrays of the reduction
        # of a matrix beside its derivative, on the rows of both. Its `M` is the block matrix that the reduction
        # reads. `runs` keeps what each run of the modal matrix returned, by its point: the
        # complex frequency, Γx, and the transverse wavenumbers of the two media.
        rows = (kept = [plan.kept; n .+ plan.kept],
            eliminated = [plan.eliminated; n .+ plan.eliminated])
        buffers = merge(
            initialize_buffers(eliminate!, Float64, plan.kept, plan.eliminated),
            (
                earth = (ŷ = Vector{C}(undef, 2), ẑ = Vector{C}(undef, 2),
                    κ = Vector{C}(undef, 2), equivalent),
                Γx = Ref(zero(C)),
                M = Matrix{C}(undef, m, m),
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
        return solve(mapped, model, formulation, buffers, options)
    end
end

"""
$(TYPEDSIGNATURES)

Write the admittivity and the impedivity of the air and the equivalent earth at one frequency
into the buffers of the loop of the modes. The method of `to_buffer!` on the media writes
them, with the point of the prescribed wave.

# Arguments

- `formulation`: finite-element formulation.
- `buffers`: computation arrays, with the record `earth`.
- `input`: the model of the computation.
- `media`: the air and the equivalent earth at the frequency.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- `buffers`, with `earth.ŷ` \\[S/m\\], `earth.ẑ` \\[Ω/m\\], `Γx` \\[1/m\\] and `earth.κ`
  \\[1/m\\] set.
"""
function to_buffer!(formulation::FEM, buffers, input::FieldModel{T}, media, f,
        θ) where {T <: Real}
    return to_buffer!(formulation, buffers, media, Complex{T}(im * (2 * π * f)))
end

function to_buffer!(::FEM, buffers, w::Complex, κ)
    buffers.Γx[] = sqrt(w)
    buffers.earth.κ .= κ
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
the point in the buffers and the earth of `media`. The run solves the derivative at constant
transverse wavenumbers, and the evaluations of one search share those of its start (see
`to_buffer!`). The buffers keep what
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

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`. Where the run returns a
  nonfinite matrix, at a point that the model does not solve, the method returns `nothing`.
  It also returns `nothing` where the native files refuse the mesh of the point, whose
  estimate of elements exceeds `max_elements`.
  Near the TM pole of the interface the transverse wavenumber of the air is close to zero,
  and the run gives such a matrix.

# Errors

- Throws the error of GetDP where its run fails, as where its solver does not solve.
"""
function modal!(formulation::FEM, M::AbstractMatrix{Complex{T}},
        ∂M::AbstractMatrix{Complex{T}}, buffers, input::FieldModel{T}, media, s,
        options::ComputationOptions{GmshBackend})::Union{
        Nothing, AbstractMatrix} where {T <: Real}
    Γ = buffers.Γx[]
    κ = buffers.earth.κ
    n = length(input.label)
    m = size(M, 1)
    primitives = try
        get!(buffers.runs, (s, Γ, κ[1], κ[2])) do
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
    catch err
        err isa DomainError || rethrow()
        return nothing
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

- `M`, with computed entries \\[Ω/m\\], or `nothing` where the run returns a nonfinite
  matrix or the native files refuse the mesh of the point.
"""
function modal!(formulation::FEM, M::AbstractMatrix{Complex{T}}, buffers,
        input::FieldModel{T}, media, s,
        options::ComputationOptions{GmshBackend})::Union{
        Nothing, AbstractMatrix} where {T <: Real}
    return modal!(formulation, M, buffers.∂M, buffers, input, media, s, options)
end
