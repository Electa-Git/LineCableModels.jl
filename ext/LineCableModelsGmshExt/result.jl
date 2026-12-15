"""
$(TYPEDSIGNATURES)

Return the run directory of `problem` under `.linecablemodels/fem` in the current directory,
without creating it. Replace each character outside `[A-Za-z0-9_-]` in the system identifier
with `_`, and append the local time and four random lower-case letters or digits.
"""
function directory(problem::LineParametersProblem)
    id = replace(problem.system.id, r"[^A-Za-z0-9_-]" => "_")
    stamp = Libc.strftime("%Y%m%d-%H%M%S", time())
    suffix = String(rand(['a':'z'; '0':'9'], 4))
    return joinpath(pwd(), ".linecablemodels", "fem", id, stamp * "-" * suffix)
end

"""
    (state::Computation)(Z, Y, samples)
    (state::Computation)(Z, Y)

Compute the series impedances and shunt admittances of the model of `state` at `samples` on
its run directory, which `directory` prepares, in its Gmsh session. Mesh the samples with
`run_gmsh`, solve them with `run_getdp`, and read their primitive matrices with
`post_process!`. Then apply the bundle and Kron reductions to the primitive matrices of each
sample. Compute the shunt admittance from the reduced potential coefficient:

```math
Y = P_{\\mathrm{r}}^{-1},
```

where ``P_{\\mathrm{r}}`` is the reduced potential coefficient \\[Ω·m\\]. Apply the ideal
transposition to both result matrices when selected.

Called with the matrices of one frequency, the state computes one sample: the regular
finite-element computation of its frequency at the longitudinal wavenumber in its buffers,
with the earth of its media. The native files compute the transverse wavenumbers of that
sample.

# Arguments

- `state`: computation by finite elements. Its buffers have:
  - `trace`: destinations for the primitive `Z` \\[Ω/m\\] and `P` \\[m/F\\] by terminal. The
    traced `P` is ``s`` times the `P` of `primitives`, with ``s = \\mathrm{j} 2 \\pi f``.
  - `primitives`: destinations for the primitive matrices `Z` \\[Ω/m\\] and `P` \\[Ω·m\\] of
    the run, by terminal and by sample. The reductions overwrite them.
  - `directory`: the run directory of the computation.
  - `M_r`, `M_ee`, `M_ke`, `M_ek`, `identity`, and `pivots`: the arrays of
    [`eliminate!`](@ref) and the inversion of ``P_{\\mathrm{r}}``.
- `Z`: destination for the series impedances in \\[Ω/m\\], by row, column, and sample, or
  of the one frequency.
- `Y`: destination shunt admittances \\[S/m\\], in the same order.
- `samples`: the samples of the run. A sample has the frequency `f` \\[Hz\\], the `media`,
  the air and the equivalent earth at it, the longitudinal wavenumber `Γ` \\[1/m\\], and the
  transverse wavenumbers `κ` \\[1/m\\], `()` for those of the native files.

# Returns

- `Z`, with computed entries. Also fill `Y` and the selected trace arrays.
"""
function (state::Computation{<:FEM, T})(Z::AbstractArray{Complex{T}, 3},
        Y::AbstractArray{Complex{T}, 3}, samples) where {T <: Real}
    (; formulation, buffers, options) = state
    (; trace, primitives) = buffers
    model = state.input
    path = buffers.directory
    meshes = run_gmsh(path, model, samples, options)
    run_getdp(path, meshes, options)
    post_process!(primitives, path, model, meshes, options)
    if options.trace
        copyto!(trace.Z, primitives.Z)
        # The trace has the potential coefficients in [m/F], with Y = s P⁻¹, on every backend.
        # The native files return them divided by s = j 2π f.
        for (k, sample) in enumerate(samples)
            view(trace.P,:,:,k) .= Complex{T}(im * (2 * π * sample.f)) .*
                                   view(primitives.P,:,:,k)
        end
    end
    (; bundles, kept, eliminated) = reductions(model.problem.system, formulation.options)
    (; M_ee, M_ke, M_ek, M_r, identity, pivots) = buffers
    for k in axes(primitives.Z, 3)
        Zk = view(Z,:,:,k)
        Yk = view(Y,:,:,k)
        primitive_Z = view(primitives.Z,:,:,k)
        primitive_P = view(primitives.P,:,:,k)
        bundle!(primitive_Z, bundles)
        bundle!(primitive_P, bundles)
        eliminate!(Zk, primitive_Z, kept, eliminated, M_ee, M_ke, M_ek, pivots)
        eliminate!(M_r, primitive_P, kept, eliminated, M_ee, M_ke, M_ek, pivots)
        ldiv!(Yk, factorize!(M_r, pivots), identity)
        if formulation.options.transposition
            transposition!(Zk)
            transposition!(Yk)
        end
    end
    return Z
end
