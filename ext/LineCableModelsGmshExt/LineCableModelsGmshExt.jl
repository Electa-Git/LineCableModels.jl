"""
    LineCableModelsGmshExt

Compute finite-element series impedances and shunt admittances with Gmsh and GetDP.
Build and mesh the cross-section, solve every frequency, and reduce the terminal matrices.

Gmsh comes from Gmsh.jl and the `gmsh_jll` that it loads, GetDP from `GetDP_jll`, and the BLAS
libraries of GetDP from `OpenBLAS_jll` and `OpenBLAS32_jll`. A build of GetDP of your own is
selected through `GetDP_jll`'s `getdp_path` preference. A run writes its inputs, meshes, logs
and results under `.linecablemodels/fem` of the current directory. The extension decodes
the native outputs of its runs, and no module under `src/` reads a file.
"""
module LineCableModelsGmshExt

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using Gmsh: Gmsh, gmsh
using IntervalSets: Interval
using Printf: @sprintf
using LinearAlgebra: ldiv!
using OpenBLAS32_jll: OpenBLAS32_jll
using OpenBLAS_jll: OpenBLAS_jll
using GetDP_jll: GetDP_jll
import LineCableModels.Commons: build, compute, defaults, validate
using LineCableModels.Commons: ComputationOptions, resolve, nominal, tolerance
using LineCableModels.Materials: Material
import LineCableModels.BaseGeometry: direction, draw
using LineCableModels.DataModel: AbstractShape, Circular, Tubular,
                                 Rectangular, Offset, SectorShaped, Elliptic, Polygonal,
                                 ArcPolygon,
                                 PerforatedShape
using LineCableModels.BaseGeometry: Placement, support, Segment, Arc, EllipticArc, Curve,
                                    Contour,
                                    turn, parallel,
                                    dimension, lowest, area, apsides, istangent
import LineCableModels.Engine: solve!
import LineCableModels.Engine: modal!, to_buffer!
using LineCableModels.Engine: GmshBackend, FEM, LineParametersProblem, LineParameters,
                              Modes, source_wavenumber,
                              bundle!, eliminate!, factorize!, transposition!,
                              domain, initialize_buffers, reductions, solve, ε₀, μ₀

include("options.jl")
include("model.jl")
include("geometry.jl")
include("mesh.jl")
include("getdp.jl")
include("result.jl")
include("modal.jl")

"""
$(TYPEDSIGNATURES)

Return the declared computation options of the Gmsh backend for a finite-element
formulation.

# Arguments

- `GmshBackend`: backend type.
- `FEM`: formulation type.

# Returns

- `mesh_size_factor`: factor that scales every native resolution target
  \\[dimensionless\\]. Larger values coarsen the mesh.
- `domain_size_factor`: multiplier of the earth length scale for the domain's half-width
  \\[dimensionless\\].
- `pml_reflection`: nominal attenuation target of the PML in the open interval (0, 1)
  \\[dimensionless\\].
- `max_elements`: largest number of elements that the native files estimate for the mesh
  of a sample. The native files refuse a sample above it before meshing.
- `workers`: number of Gmsh and GetDP processes at once.
- `solver_threads`: number of BLAS and OpenMP threads of each GetDP process.
- `keep_run_directory`: whether to keep the run directory.
- `trace`: whether the result keeps `Z` \\[Ω/m\\] and `P` \\[m/F\\] by terminal, as they
  are before the reductions.
- `gmsh_verbosity`: Gmsh's `-v` level, from 0 to 5.
- `getdp_verbosity`: GetDP's `-v` level, from 0 to 5.
- `overrides`: native expert controls by native name, each at its default in
  [`OVERRIDES`](@ref).
"""
function defaults(::Type{GmshBackend}, ::Type{<:FEM})
    return (mesh_size_factor = 1.0,
        domain_size_factor = 2.0,
        pml_reflection = 1e-3,
        max_elements = 10^7,
        workers = clamp(Sys.CPU_THREADS ÷ 4, 1, 8),
        solver_threads = 1,
        keep_run_directory = false,
        trace = false,
        gmsh_verbosity = 2,
        getdp_verbosity = 2,
        overrides = map(entry -> entry.default, OVERRIDES))
end

"""
$(TYPEDSIGNATURES)

Return the declared computation options of the Gmsh backend for a finite-element
formulation with a formula of `Modes` in its slot `modes`. They are the options of the
formulation without modes and the controls of the loop of the modes.

# Arguments

- `GmshBackend`: backend type.
- `FEM`: formulation type, with modes.

# Returns

- The options of `defaults(GmshBackend, FEM)` and these controls.
- `max_evals`: the largest number of evaluations of the modal matrix in one search of the
  loop of the modes. Each evaluation is a finite-element run.
- `rtol`: the relative tolerance of a solved root, the largest relative step of Newton's
  method at a solved ``\\Gamma^2``. The step is relative to the distance of ``\\Gamma^2`` from
  the nearest of zero and the ``\\gamma^2`` of each medium.
- `step_rtol`: the relative tolerance of a frequency step, the largest distance of a mode
  from its predictor in an accepted step.
- `max_halvings`: the largest number of halvings of a frequency step.
- `tm_pole`: whether the loop of the modes also seeks the root that issues from the TM pole
  of the interface. Each evaluation of that search is one more finite-element run.
"""
function defaults(::Type{GmshBackend}, ::Type{<:FEM{<:Modes.Formula}})
    return merge(defaults(GmshBackend, FEM),
        (max_evals = 40, rtol = 1e-5, step_rtol = 0.25, max_halvings = 4, tm_pole = false))
end

"""
$(TYPEDSIGNATURES)

Validate the problem for the formulation and its formulas. Build and mesh its cross-section,
solve the finite-element problem at every frequency, and apply the selected conductor
reductions. For any number type of `problem`, the backend computes the nominal problem with
each number replaced by the `Float64` value of its `nominal`. Before the mesh, warn once for
each quantity that the computation presents outside the `domain` of a formula of the
formulation.

# Arguments

- `GmshBackend`: backend that runs Gmsh and GetDP.
- `problem`: cables, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
- `formulation`: finite-element material laws and reduction controls.
- `options`: mesh, solver, trace, and run-directory controls.

# Returns

- A `LineParameters{Float64}` record without uncertainty, with series impedances
  \\[Ω/m\\], shunt admittances \\[S/m\\], terminal labels, and primitive matrices when
  traced.

# Errors

- Throws for invalid problem data or unavailable native executables.
- Retains the run directory on failure. Native process errors identify the frequency and
  log, with its last twenty lines.
"""
function compute(::GmshBackend, problem::LineParametersProblem, formulation::FEM,
        options::ComputationOptions{GmshBackend})
    mapped = map(x -> Float64(nominal(x)), problem)
    validate(mapped, formulation)
    validate(domain(mapped, formulation.options), formulation)
    model = FieldModel(mapped, formulation)
    earth = formulation.equivalent_earth(mapped, formulation.earth_properties)
    validate(earth, formulation.equivalent_earth, mapped.frequencies)
    samples = [(f = f,
                   Γ = source_wavenumber(formulation.options.Γ, complex(0.0, 2π * f)),
                   earth = earth[k], κ = ())
               for (k, f) in enumerate(mapped.frequencies)]
    plan = reductions(mapped.system, formulation.options)
    n = length(model.label)
    m = length(plan.kept)
    nf = length(mapped.frequencies)
    Z = Array{ComplexF64, 3}(undef, m, m, nf)
    Y = Array{ComplexF64, 3}(undef, m, m, nf)
    # Of the six arrays of the trace, the backend fills the terminal matrices before the
    # reductions. The other four are empty, since one field solution gives the terminal
    # matrices whole.
    sizes = options.trace ? (n, n, 0, 0, 0, 0) : (0, 0, 0, 0, 0, 0)
    trace = NamedTuple{(:Z, :P, :Zin, :Pin, :Zg, :Pg)}(map(
        order -> Array{ComplexF64, 3}(undef, order, order, order == 0 ? 0 : nf), sizes))
    primitives = (Z = Array{ComplexF64, 3}(undef, n, n, nf),
        P = Array{ComplexF64, 3}(undef, n, n, nf))
    buffers = initialize_buffers(eliminate!, Float64, plan.kept, plan.eliminated)
    directory(model, options) do path
        return solve!(Z, Y, trace, primitives, path, samples, model, formulation, buffers,
            options)
    end
    return LineParameters{Float64}(Z, Y, mapped.frequencies, plan.terminals,
        mapped.system.line_length, formulation, trace)
end

end
