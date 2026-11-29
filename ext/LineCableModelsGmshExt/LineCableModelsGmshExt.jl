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
using LineCableModels.DataModel: AbstractShape, Circle, Annulus,
                                 Rectangle, Offset, Sector, Ellipse, Polygon, ArcPolygon,
                                 PerforatedShape
using LineCableModels.BaseGeometry: Placement, support, Segment, Arc, EllipticArc, Curve,
                                    Contour,
                                    turn, parallel,
                                    dimension, lowest, area, apsides, istangent
import LineCableModels.Engine: solve!
import LineCableModels.Engine: modal!, to_buffer!
using LineCableModels.Engine: GmshBackend, FEM, LineParametersProblem, LineParameters,
                              PropagationParameters, Modes, Γx,
                              bundle!, eliminate!, factorize!, transposition!, admittivity,
                              domain, initialize_buffers, reductions,
                              μ₀

include("options.jl")
include("model.jl")
include("geometry.jl")
include("mesh.jl")
include("getdp.jl")
include("result.jl")
include("modal.jl")

"""
$(TYPEDSIGNATURES)

Return the declared computation options of the Gmsh backend.

# Arguments

- `GmshBackend`: backend type.

# Returns

- `mesh_size_factor`: factor that scales every native resolution target
  \\[dimensionless\\]. Larger values coarsen the mesh.
- `domain_size_factor`: multiplier of the earth length scale for the domain's half-width
  \\[dimensionless\\].
- `pml_reflection`: nominal attenuation target of the PML in the open interval (0, 1)
  \\[dimensionless\\].
- `workers`: number of Gmsh and GetDP processes at once.
- `solver_threads`: number of BLAS and OpenMP threads of each GetDP process.
- `keep_run_directory`: whether to keep the run directory.
- `trace`: whether to keep the primitive matrices `Z` \\[Ω/m\\] and `P` \\[Ω·m\\] by
  terminal in the result.
- `gmsh_verbosity`: Gmsh's `-v` level, from 0 to 5.
- `getdp_verbosity`: GetDP's `-v` level, from 0 to 5.
- `overrides`: native expert controls by native name, each at its default in
  [`OVERRIDES`](@ref).
- `evaluations`: the largest number of evaluations of the modal matrix in one search of the
  loop of the modes. Each evaluation is a finite-element run.
- `convergence`: the largest relative distance of a solved ``\\Gamma^2`` from its root.
- `theta`: the largest distance of a mode from its predictor in an accepted step.
- `depth`: the largest number of halvings of a step.
"""
function defaults(::Type{GmshBackend})
    return (mesh_size_factor = 1.0,
        domain_size_factor = 2.0,
        pml_reflection = 1e-3,
        workers = clamp(Sys.CPU_THREADS ÷ 4, 1, 8),
        solver_threads = 1,
        keep_run_directory = false,
        trace = false,
        gmsh_verbosity = 2,
        getdp_verbosity = 2,
        overrides = map(entry -> entry.default, OVERRIDES),
        evaluations = 40,
        convergence = 1e-5,
        theta = 0.25,
        depth = 4)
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
    plan = reductions(mapped.system, formulation.options)
    n = length(model.label)
    m = length(plan.kept)
    nf = length(mapped.frequencies)
    Z = Array{ComplexF64, 3}(undef, m, m, nf)
    Y = Array{ComplexF64, 3}(undef, m, m, nf)
    trace = options.trace ?
            (Z = Array{ComplexF64, 3}(undef, n, n, nf),
        P = Array{ComplexF64, 3}(undef, n, n, nf)) :
            (Z = Array{ComplexF64, 3}(undef, 0, 0, 0),
        P = Array{ComplexF64, 3}(undef, 0, 0, 0))
    buffers = initialize_buffers(eliminate!, Float64, plan.kept, plan.eliminated)
    solve!(Z, Y, trace, model, formulation, buffers, options)
    return LineParameters{Float64}(Z, Y, mapped.frequencies, plan.terminals,
        mapped.system.line_length, formulation, trace)
end

"""
$(TYPEDSIGNATURES)

Run the finite-element computation of `model` and return its primitive matrices. Create
the run directory and write the native inputs. Build the geometry of the cross-section and
mesh it at every frequency. Then scan the frequencies with GetDP by the method on the run
directory. Remove the run directory after the scan, or keep it where
`options.keep_run_directory` is set.

# Arguments

- `model`: field model with the problem, the materials and the wavenumbers.
- `options`: mesh, solver, and run-directory controls.

# Returns

- The primitive matrices of the terminals at every frequency, as the method on the run
  directory returns them.

# Errors

- Throws for unavailable native executables.
- Retains the run directory on failure. Native process errors identify the frequency and
  log, with its last twenty lines.
"""
function scan(model::FieldModel, options::ComputationOptions{GmshBackend})
    path = directory(model.problem)
    for name in (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
        "logs", "work")
        mkpath(joinpath(path, name))
    end
    for source in readdir(joinpath(@__DIR__, "getdp"); join = true)
        cp(source, joinpath(path, "input", "getdp", basename(source)))
    end
    write(joinpath(path, "input", "model_data.pro"), model, options)
    entry = "Include \"model_data.pro\";\n" *
            "Include \"getdp/parameters.pro\";\n" *
            "Include \"physical.geo\";\n" *
            "Include \"getdp/geometry.geo\";\n" *
            "Include \"getdp/mesh.geo\";\n"
    write(joinpath(path, "input", "model.geo"), entry)
    owned = !Bool(gmsh.isInitialized())
    owned && gmsh.initialize(String[], false, false)
    current = gmsh.model.getCurrent()
    models = Set(gmsh.model.list())
    terminal = gmsh.option.getNumber("General.Terminal")
    verbosity = gmsh.option.getNumber("General.Verbosity")
    primitives = try
        gmsh.option.setNumber("General.Terminal", options.gmsh_verbosity > 0 ? 1 : 0)
        gmsh.option.setNumber("General.Verbosity", options.gmsh_verbosity)
        geometry = build(Geometry, model, options)
        write(joinpath(path, "input", "physical.geo"), geometry)
        mesh(path, model, options)
        scan(path, model, options)
    finally
        if owned
            gmsh.finalize()
        else
            for name in setdiff(Set(gmsh.model.list()), models)
                gmsh.model.setCurrent(name)
                gmsh.model.remove()
            end
            isempty(current) || gmsh.model.setCurrent(current)
            gmsh.option.setNumber("General.Terminal", terminal)
            gmsh.option.setNumber("General.Verbosity", verbosity)
        end
    end
    if options.keep_run_directory
        @info "FEM run directory" directory=path
    else
        rm(path; recursive = true)
        isempty(readdir(dirname(path))) && rm(dirname(path))
    end
    return primitives
end

end
