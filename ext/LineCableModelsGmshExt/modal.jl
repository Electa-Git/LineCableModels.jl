"""
$(TYPEDSIGNATURES)

Compute the line parameters of `problem` with its modes by finite elements. The slot `modes`
of `formulation` contains the formula with which they are continued from one frequency to
the next.
As for the coaxial formulation, [`solve!`](@ref) on its computation returns the record that
the loop of the modes writes. The model of the computation is its input. Each evaluation of
the loop is one sample on the run directory of the computation. For any number type of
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
  `trace`, its own trace stores the steps of the loop.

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
    equivalent = formulation.equivalent_earth(mapped, formulation.earth_properties)
    validate(equivalent, formulation.equivalent_earth, mapped.frequencies)
    C = ComplexF64
    n = length(model.label)
    connection = [row.connection for row in mapped.system.terminals]
    reductions = initialize_buffers(Float64, connection, model.label, formulation.options)
    (; bundle, kron) = reductions
    m = length(kron.kept)
    b = length(bundle.kron.kept)
    return directory(model, options) do path
        # The reductions with the arrays of the inversions after them, the media of the loop,
        # the modal matrix and its derivative, and the run directory. `primitives` and
        # `trace` are the primitive matrices of one run and their copy. `dual` has the
        # reductions of a matrix beside its derivative, on the rows of both. Its `M` is the
        # block matrix that the reductions read. `runs` keeps what each run of the modal
        # matrix returned, by its point: the complex frequency, Γx, and the transverse
        # wavenumbers of the two media.
        buffers = merge(
            reductions,
            (
                earth = (ŷ = Vector{C}(undef, 2), ẑ = Vector{C}(undef, 2),
                    γ² = Vector{C}(undef, 2), equivalent),
                M = Matrix{C}(undef, m, m),
                ∂M = Matrix{C}(undef, m, m),
                primitives = (Z = Array{C, 3}(undef, n, n, 1),
                    P = Array{C, 3}(undef, n, n, 1)),
                trace = (Z = Array{C, 3}(undef, n, n, 1), P = Array{C, 3}(undef, n, n, 1)),
                dual = (M = zeros(C, 2n, 2n),
                    bundle = BundleReduction{Float64}(
                        [bundle.bundles; [n .+ rows for rows in bundle.bundles]],
                        KronReduction{Float64}([bundle.kron.kept; n .+ bundle.kron.kept],
                            [bundle.kron.eliminated; n .+ bundle.kron.eliminated],
                            repeat(bundle.kron.terminals, 2))),
                    kron = KronReduction{Float64}([kron.kept; b .+ kron.kept],
                        [kron.eliminated; b .+ kron.eliminated],
                        repeat(kron.terminals, 2))),
                directory = path,
                runs = Dict{NTuple{4, C},
                    @NamedTuple{Z::Array{C, 3}, P::Array{C, 3}, ∂Z::Array{C, 3},
                        ∂P::Array{C, 3}}}()))
        return solve!(Computation(mapped, model, formulation, buffers, options))
    end
end

"""
$(TYPEDSIGNATURES)

Set the frequency of a computation by finite elements, and write the admittivity, the
impedivity and ``\\gamma^2`` of the air and the equivalent earth at that frequency into the
buffers of the loop of the modes, by the method of [`evaluate!`](@ref) on the media.

# Arguments

- `state`: computation by finite elements, with the record `earth` in its buffers.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at the frequency.

# Returns

- `state`, at the frequency `f` and the `media`. Its buffers have `earth.ŷ` \\[S/m\\],
  `earth.ẑ` \\[Ω/m\\] and `earth.γ²` \\[1/m²\\] set.
"""
function stepfrequency!(state::Computation{<:FEM, T}, f::Real,
        media::Tuple) where {T <: Real}
    state.f = f
    state.media = media
    evaluate!(state.formulation, state.buffers, state.input, media,
        Complex{T}(im * (2 * π * f)))
    return state
end

# The call of the state on one sample, documented with the call on `samples`. A sample of
# another frequency sets that frequency first.
function (state::Computation{<:FEM, T})(Z::AbstractMatrix{Complex{T}},
        Y::AbstractMatrix{Complex{T}}, sample::NamedTuple) where {T <: Real}
    sample.f == state.f || stepfrequency!(state, sample.f, sample.media)
    state(reshape(Z, size(Z)..., 1), reshape(Y, size(Y)..., 1), [sample])
    return Z
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the `sample` into `M`, and its derivative in
``\\Gamma_x`` into `∂M`, from one finite-element run of the sample on the run directory in
the buffers. The run solves the derivative at constant transverse wavenumbers, and the
evaluations of one search share those of its start (see `atsheet`). The output of each run is stored in the buffers. For a point evaluated again
by the loop, the matrices of its run are reused, and the run is not repeated.

The run returns the primitive matrices ``\\mathbf Z`` and ``\\mathbf P`` of the terminals
and their derivatives in ``\\Gamma_x^2``. With ``\\mathbf Z_r`` and ``\\mathbf P_r`` their
bundle and Kron reductions,

```math
\\mathbf M = \\mathbf Z_r - \\Gamma_x^2 \\mathbf P_r, \\qquad
\\frac{\\partial \\mathbf M}{\\partial \\Gamma_x} = 2 \\Gamma_x \\left(
\\frac{\\partial \\mathbf Z_r}{\\partial \\Gamma_x^2} - \\mathbf P_r -
\\Gamma_x^2 \\frac{\\partial \\mathbf P_r}{\\partial \\Gamma_x^2}\\right).
```

The reductions are applied to a matrix and its derivative together. The Kron reduction of
the block matrix
``\\begin{bmatrix} \\mathbf A & \\partial\\mathbf A \\\\ \\mathbf 0 & \\mathbf A \\end{bmatrix}``
is the same block matrix of the reduced ``\\mathbf A`` and its derivative. Under the ideal
transposition, ``\\mathbf P_r`` is the inverse of the transposed ``\\mathbf P_r^{-1}``, as
in the regular computation.

# Arguments

- `state`: computation by finite elements. Its buffers have the run directory, the output of
  each run in `runs`, and in `dual` the reductions of a matrix beside its derivative.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `∂M`: destination of the derivative \\[Ω\\].
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.

# Returns

- `M`, with computed entries \\[Ω/m\\]. The method also fills `∂M`. Where the run returns a
  nonfinite matrix, at a point where the model has no solution, the method returns
  `nothing`. It also returns `nothing` where the native files refuse the mesh of the point,
  whose estimate of elements exceeds `max_elements`.

# Errors

- Throws the error of GetDP where its run fails, as where its solver fails.
"""
function modal!(state::Computation{<:FEM, T}, M::AbstractMatrix{Complex{T}},
        ∂M::AbstractMatrix{Complex{T}},
        sample::NamedTuple)::Union{Nothing, AbstractMatrix} where {T <: Real}
    sample.f == state.f || stepfrequency!(state, sample.f, sample.media)
    (; formulation, buffers, input, options) = state
    s = Complex{T}(im * (2 * π * sample.f))
    (; Γ, κ) = sample
    n = length(input.label)
    m = size(M, 1)
    primitives = try
        get!(buffers.runs, (s, Γ, κ[1], κ[2])) do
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
    (; bundle, kron) = buffers.dual
    # The block matrix of a matrix A beside its derivative ∂A. Its lower left block is zero
    # from its allocation.
    block = buffers.dual.M
    A = view(block, 1:n, 1:n)
    ∂A = view(block, 1:n, (n + 1):(2n))
    # The kept matrices of the run stay as the run returned them. The reduced Z and its
    # derivative stay in the destinations while P reduces.
    A .= view(primitives.Z,:,:,1)
    ∂A .= view(primitives.∂Z,:,:,1)
    block[(n + 1):(2n), (n + 1):(2n)] .= A
    M_r = evaluate!(kron, evaluate!(bundle, block))
    M .= view(M_r, 1:m, 1:m)
    ∂M .= view(M_r, 1:m, (m + 1):(2m))
    A .= view(primitives.P,:,:,1)
    ∂A .= view(primitives.∂P,:,:,1)
    block[(n + 1):(2n), (n + 1):(2n)] .= A
    M_r = evaluate!(kron, evaluate!(bundle, block))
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

Write the modal matrix of the line at the `sample` into `M`, from one finite-element run.
The run also returns the derivative, which is left in the buffers.

# Arguments

- `state`: computation by finite elements, with the run directory in its buffers.
- `M`: destination of the modal matrix \\[Ω/m\\].
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and the transverse wavenumbers `κ` \\[1/m\\] of the two media.

# Returns

- `M`, with computed entries \\[Ω/m\\], or `nothing` where the run returns a nonfinite
  matrix or the native files refuse the mesh of the point.
"""
function modal!(state::Computation{<:FEM, T}, M::AbstractMatrix{Complex{T}},
        sample::NamedTuple)::Union{Nothing, AbstractMatrix} where {T <: Real}
    return modal!(state, M, state.buffers.∂M, sample)
end
