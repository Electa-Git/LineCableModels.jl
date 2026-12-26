"""
    LineCableModelsGmshExt

Compute finite-element series impedances and shunt admittances with Gmsh and GetDP.
Build and mesh the cross-section, solve every frequency, and reduce the terminal matrices.

Gmsh is supplied by Gmsh.jl and the `gmsh_jll` that it loads, GetDP by `GetDP_jll`, and the
BLAS libraries of GetDP by `OpenBLAS_jll` and `OpenBLAS32_jll`. A build of GetDP of your own
is selected through `GetDP_jll`'s `getdp_path` preference. A run writes its inputs, meshes,
logs and results under `.linecablemodels/fem` of the current directory. The native outputs
of its runs are decoded in the extension, and no module under `src/` reads a file.
"""
module LineCableModelsGmshExt

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using Gmsh: Gmsh, gmsh
using IntervalSets: Interval, OpenInterval
using Printf: @sprintf
using LinearAlgebra: ldiv!
using OpenBLAS32_jll: OpenBLAS32_jll
using OpenBLAS_jll: OpenBLAS_jll
using GetDP_jll: GetDP_jll
import LineCableModels.Commons: build, compute, defaults, validate
using LineCableModels.Commons: ComputationOptions, resolve, nominal, tolerance
using LineCableModels.Materials: Material
import LineCableModels.BaseGeometry: direction, draw
using LineCableModels.DataModel: AbstractShape, Circular, Tubular, Rectangular,
                                 SectorShaped, Elliptic, Polygonal, ArcPolygon, PackedShape,
                                 PerforatedShape, CONDUCTOR, regions, terminals, boundary
using LineCableModels.DataModel: Solid as Region
using LineCableModels.BaseGeometry: Placement, support, far, Segment, Arc, EllipticArc,
                                    Curve, Contour,
                                    turn, perimeter, parallel, centroid,
                                    dimension, area, apsides, distance, istangent,
                                    stationary, winding,
                                    parameter
import LineCableModels.Engine: Computation, solve!
import LineCableModels.Engine: modal!, stepfrequency!, meshreport
using LineCableModels.Engine: GmshBackend, FEM, LineParametersProblem, LineParameters,
                              Medium, Modes, Γx,
                              BundleReduction, KronReduction, factorize!, transposition!,
                              domain, evaluate!, initialize_buffers, ε₀, μ₀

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

- `mesh_size_factor`: factor that scales every native element size
  \\[dimensionless\\]. Larger values coarsen the mesh.
- `domain_size_factor`: multiplier of the earth length scale for the domain's half-width
  \\[dimensionless\\].
- `pml_reflection`: nominal reflection of the PML in the open interval (0, 1)
  \\[dimensionless\\].
- `max_elements`: largest number of elements that the native files estimate for the mesh
  of a sample. The native files refuse a sample above it before meshing.
- `workers`: number of Gmsh and GetDP processes at once.
- `solver_threads`: number of BLAS and OpenMP threads of each GetDP process.
- `keep_run_directory`: whether to keep the run directory.
- `trace`: whether the result stores `Z` \\[Ω/m\\] and `P` \\[m/F\\] by terminal, as they
  are before the reductions.
- `gmsh_verbosity`: Gmsh's `-v` level, from 0 to 5.
- `getdp_verbosity`: GetDP's `-v` level, from 0 to 5.
- `overrides`: native expert controls by native name, each at its default in
  [`OVERRIDES`](@ref).
"""
function defaults(::Type{GmshBackend}, ::Type{<:FEM})
    return (mesh_size_factor = (default = 1.0, range = OpenInterval(0.0, Inf)),
        domain_size_factor = (default = 2.0, range = OpenInterval(0.0, Inf)),
        pml_reflection = (default = 1e-3, range = OpenInterval(0.0, 1.0)),
        max_elements = (default = 10^7, range = 1:typemax(Int)),
        workers = (default = clamp(Sys.CPU_THREADS ÷ 4, 1, 8), range = 1:typemax(Int)),
        solver_threads = (default = 1, range = 1:typemax(Int)),
        keep_run_directory = false,
        trace = false,
        gmsh_verbosity = (default = 2, range = 0:5),
        getdp_verbosity = (default = 2, range = 0:5),
        overrides = OVERRIDES)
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
- `rtol`: the relative tolerance of a solved root, the largest step of Newton's method at an
  accepted ``\\Gamma``, relative to ``|\\Gamma|``, and the largest relative residual of the
  modal equation there.
- `step_rtol`: the relative tolerance of a frequency step, the largest distance of a mode
  from its predictor in an accepted step. The distance in ``\\Gamma^2`` is relative to that of
  the predictor from the nearer of the ``\\gamma^2`` of the air and of the earth.
- `max_halvings`: the largest number of halvings of a frequency step.
"""
function defaults(::Type{GmshBackend}, ::Type{<:FEM{<:Modes.Formula}})
    return merge(defaults(GmshBackend, FEM),
        (max_evals = (default = 40, range = 1:typemax(Int)),
            rtol = (default = 1e-5, range = OpenInterval(0.0, Inf)),
            step_rtol = (default = 0.25, range = OpenInterval(0.0, Inf)),
            max_halvings = (default = 4, range = 0:typemax(Int))))
end

"""
$(TYPEDSIGNATURES)

Validate the problem for the formulation and its formulas. Build and mesh its cross-section,
solve the finite-element problem at every frequency, and apply the selected conductor
reductions. For any number type of `problem`, the backend computes the nominal problem with
each number replaced by the `Float64` value of its `nominal`. Before the mesh, warn once for
each quantity of the computation that lies outside the `domain` of a formula of the
formulation.

# Arguments

- `GmshBackend`: backend that runs Gmsh and GetDP.
- `problem`: cables, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
- `formulation`: finite-element constitutive relations and reduction controls.
- `options`: mesh, solver, trace, and run-directory controls.

# Returns

- A `LineParameters{Float64}` record without uncertainty, with series impedances
  \\[Ω/m\\], shunt admittances \\[S/m\\], terminal labels, and primitive matrices when
  traced.

# Errors

- Throws for invalid problem data or unavailable native executables.
- Retains the run directory on failure. The error of a native process contains the
  frequency and the log, with its last twenty lines.
"""
function compute(::GmshBackend, problem::LineParametersProblem, formulation::FEM,
        options::ComputationOptions{GmshBackend})
    mapped = map(x -> Float64(nominal(x)), problem)
    validate(mapped, formulation)
    validate(domain(mapped, formulation.options), formulation)
    model = FieldModel(mapped, formulation)
    media = [formulation.equivalent_earth(mapped.earth, formulation.earth_properties, f)
             for f in mapped.frequencies]
    validate(media, formulation.equivalent_earth, mapped.frequencies)
    buffers = initialize_buffers(Float64, mapped.system, formulation.options)
    return directory(model, options) do path
        return solve!(Computation(mapped, model, formulation,
            merge(buffers, (directory = path,)), options))
    end
end

"""
$(TYPEDSIGNATURES)

Return the computation of `problem` by finite elements without modes, with the destinations
of its record allocated: the arrays of `Z` and `Y` and those of the trace. Its buffers also
have the primitive matrices of the run. Of the six arrays of the trace, the backend fills the terminal
matrices before the reductions. The other four are empty, since one field solution gives the
terminal matrices whole.

# Arguments

- `problem`: cables, earth, temperature \\[°C\\], and frequencies \\[Hz\\], in `Float64`.
- `model`: the field model of the computation.
- `formulation`: finite-element constitutive relations and reduction controls.
- `buffers`: the reductions and the arrays of the inversions after them, and the run
  directory.
- `options`: mesh, solver, trace, and run-directory controls.

# Returns

- A `Computation` with `k = 0`, whose buffers also have the primitive matrices and the
  trace.
"""
function Computation(problem::LineParametersProblem{T}, model::FieldModel{T},
        formulation::FEM{Tuple{}}, buffers,
        options::ComputationOptions{GmshBackend}) where {T <: Real}
    n = length(problem.system.terminals)
    m = length(buffers.kron.kept)
    nf = length(problem.frequencies)
    Z = Array{Complex{T}, 3}(undef, m, m, nf)
    Y = Array{Complex{T}, 3}(undef, m, m, nf)
    sizes = options.trace ? (n, n, 0, 0, 0, 0) : (0, 0, 0, 0, 0, 0)
    trace = NamedTuple{(:Z, :P, :Zin, :Pin, :Zg, :Pg)}(map(
        order -> Array{Complex{T}, 3}(undef, order, order, order == 0 ? 0 : nf), sizes))
    primitives = (Z = Array{Complex{T}, 3}(undef, n, n, nf),
        P = Array{Complex{T}, 3}(undef, n, n, nf))
    return Computation(formulation, problem, options, model,
        merge(buffers, (; primitives, trace)), Z, Y, trace, (), (), (), 0, zero(T),
        formulation.equivalent_earth(problem.earth, formulation.earth_properties,
            first(problem.frequencies)))
end

"""
$(TYPEDSIGNATURES)

Compute every frequency of the problem in one run of samples, and return the record of the
computation. A sample has the frequency, the longitudinal wavenumber prescribed by the
formulation and the air and the equivalent earth of the frequency.

# Arguments

- `state`: computation by finite elements without modes.

# Returns

- A `LineParameters{Float64}` record without uncertainty, with series impedances
  \\[Ω/m\\], shunt admittances \\[S/m\\], terminal labels, and primitive matrices when
  traced.
"""
function solve!(state::Computation{<:FEM{Tuple{}}, T}) where {T <: Real}
    (; problem, formulation, buffers, Z, Y, trace) = state
    samples = [(f = f,
                   media = formulation.equivalent_earth(
                       problem.earth, formulation.earth_properties, f),
                   Γ = Γx(formulation.options.Γ, complex(0.0, 2π * f)), κ = ())
               for f in problem.frequencies]
    state(Z, Y, samples)
    state.k = length(problem.frequencies)
    return LineParameters{T}(Z, Y, problem.frequencies,
        buffers.kron.terminals, problem.system.line_length,
        formulation, trace)
end

end
