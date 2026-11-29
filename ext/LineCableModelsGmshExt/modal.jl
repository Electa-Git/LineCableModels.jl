"""
$(TYPEDSIGNATURES)

Compute the line parameters of `problem` with its modes by finite elements. The slot `modes`
of `formulation` stores the formula that continues them from one frequency to the next. The
loop of [`solve!`](@ref) over the frequencies finds the roots and writes `Z` and `Y`, as for
the coaxial formulation. Each evaluation of that loop is one finite-element run at one
frequency. For any number type of `problem`, the backend computes the nominal problem with
each number replaced by the `Float64` value of its `nominal`.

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
- Retains the run directory of a run that fails.
"""
function compute(::GmshBackend, problem::LineParametersProblem,
        formulation::FEM{<:Modes.Formula}, options::ComputationOptions{GmshBackend})
    mapped = map(x -> Float64(nominal(x)), problem)
    validate(mapped, formulation)
    validate(domain(mapped, formulation.options), formulation)
    plan = reductions(mapped.system, formulation.options)
    equivalent = formulation.equivalent_earth(mapped, formulation.earth_properties)
    validate(equivalent, formulation.equivalent_earth, mapped.frequencies)
    C = ComplexF64
    n = length(plan.label)
    m = length(plan.kept)
    nf = length(mapped.frequencies)
    # The arrays of the reductions, the media and the point of the loop, and the primitive
    # matrices of one run.
    buffers = merge(initialize_buffers(eliminate!, Float64, plan.kept, plan.eliminated),
        (
            earth = (ŷ = Vector{C}(undef, 2), ẑ = Vector{C}(undef, 2),
                κ = Vector{C}(undef, 2), equivalent = equivalent),
            Γx = Ref(zero(C)),
            ∂M = Matrix{C}(undef, m, m),
            trace = (Z = Array{C, 3}(undef, n, n, 1), P = Array{C, 3}(undef, n, n, 1))))
    Z = Array{C, 3}(undef, m, m, nf)
    Y = Array{C, 3}(undef, m, m, nf)
    roots = ((Γ = Matrix{C}(undef, m, nf), Ti = Array{C, 3}(undef, m, m, nf)),
        (Γ = fill(C(NaN), 1, nf), Ti = fill(C(NaN), m, 1, nf)))
    solve!(Z, Y, roots, mapped, formulation, buffers, mapped, options)
    K = findall(k -> !isnan(Z[1, 1, k]), 1:nf)
    empty = Array{C, 3}(undef, 0, 0, 0)
    parameters = LineParameters{Float64}(Z[:, :, K], Y[:, :, K], mapped.frequencies[K],
        plan.terminals, mapped.system.line_length, formulation, (Z = empty, P = empty))
    return PropagationParameters(parameters, mapped.frequencies, roots)
end

"""
$(TYPEDSIGNATURES)

Write the admittivity and the impedivity of the air and the equivalent earth at one frequency
into the buffers of the loop of the modes.

# Arguments

- `formulation`: finite-element formulation.
- `buffers`: computation arrays, with the record `earth`.
- `input`: the problem.
- `media`: the air and the equivalent earth at the frequency.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- `buffers`, with `earth.ŷ` \\[S/m\\] and `earth.ẑ` \\[Ω/m\\] filled.
"""
function to_buffer!(formulation::FEM, buffers, input::LineParametersProblem{T}, media, f,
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
frequency at that wavenumber: one run, in which the native files compute the transverse
wavenumbers.

# Arguments

- `Z`: destination series-impedance matrix \\[Ω/m\\].
- `Y`: destination shunt-admittance matrix \\[S/m\\].
- `formulation`: finite-element material laws and reduction controls.
- `buffers`: computation arrays, with the arrays of the reductions and the point set.
- `input`: the problem.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: mesh, solver and run-directory controls.

# Returns

- `Z`, with computed entries \\[Ω/m\\]. The method also fills `Y`.
"""
function solve!(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}},
        formulation::FEM, buffers, input::LineParametersProblem{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    point = LineParametersProblem(input.system, input.earth;
        temperature = input.temperature, frequencies = [imag(s) / (2 * π)])
    model = FieldModel(point, formulation, buffers.Γx[], ())
    solve!(reshape(Z, size(Z)..., 1), reshape(Y, size(Y)..., 1), buffers.trace, model,
        formulation, buffers, options)
    return Z
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`, and its derivative
in ``\\Gamma_x`` into `∂M`, from one finite-element run. The model of the run has the
longitudinal wavenumber and the transverse wavenumbers of the point. The run returns the
primitive matrices ``\\mathbf Z`` and ``\\mathbf P`` of the terminals and their derivatives
in ``\\Gamma_x^2``. With ``\\mathbf Z_r`` and ``\\mathbf P_r`` their bundle and Kron
reductions,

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
- `buffers`: computation arrays, with the point set.
- `input`: the problem.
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
        ∂M::AbstractMatrix{Complex{T}}, buffers, input::LineParametersProblem{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    Γ = buffers.Γx[]
    point = LineParametersProblem(input.system, input.earth;
        temperature = input.temperature, frequencies = [imag(s) / (2 * π)])
    model = FieldModel(point, formulation, Γ, reshape(copy(buffers.earth.κ), 2, 1))
    primitives = scan(model, options)
    (; bundles, kept, eliminated) = reductions(input.system, formulation.options)
    n = length(model.label)
    m = length(kept)
    rows = (kept = [kept; n .+ kept], eliminated = [eliminated; n .+ eliminated])
    (; M_ee, M_ke, M_ek,
        pivots) = initialize_buffers(
        eliminate!, T, rows.kept, rows.eliminated)
    block = zeros(Complex{T}, 2n, 2n)
    Zr = Matrix{Complex{T}}(undef, 2m, 2m)
    Pr = similar(Zr)
    for (reduced, A, ∂A) in
        ((Zr, primitives.Z, primitives.∂Z), (Pr, primitives.P, primitives.∂P))
        block[1:n, 1:n] .= bundle!(view(A,:,:,1), bundles)
        block[1:n, (n + 1):(2n)] .= bundle!(view(∂A,:,:,1), bundles)
        block[(n + 1):(2n), (n + 1):(2n)] .= view(block, 1:n, 1:n)
        eliminate!(reduced, block, rows.kept, rows.eliminated, M_ee, M_ke, M_ek, pivots)
    end
    Z, ∂Z = Zr[1:m, 1:m], Zr[1:m, (m + 1):(2m)]
    P, ∂P = Pr[1:m, 1:m], Pr[1:m, (m + 1):(2m)]
    if formulation.options.transposition
        Y = inv(P)
        ∂Y = -Y * ∂P * Y
        map(transposition!, (Z, ∂Z, Y, ∂Y))
        P = inv(Y)
        ∂P = -P * ∂Y * P
    end
    M .= Z .- Γ^2 .* P
    ∂M .= (2 * Γ) .* (∂Z .- P .- Γ^2 .* ∂P)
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
- `buffers`: computation arrays, with the point set.
- `input`: the problem.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].
- `options`: mesh, solver and run-directory controls.

# Returns

- `M`, with computed entries \\[Ω/m\\].
"""
function modal!(formulation::FEM, M::AbstractMatrix{Complex{T}}, buffers,
        input::LineParametersProblem{T}, media, s,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    return modal!(formulation, M, buffers.∂M, buffers, input, media, s, options)
end
