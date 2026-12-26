"""
$(TYPEDEF)

Represent the backend by which the coaxial formulation is evaluated in process.
"""
struct LCMBackend <: AbstractBackend end

"""
$(TYPEDEF)

Represent the backend by which [`FEM`](@ref) is evaluated through the Gmsh extension.
"""
struct GmshBackend <: AbstractBackend end

"""
    backend(F)

Return the default backend of a formulation type. Pass a backend first to
[`compute`](@ref) to choose another.

# Arguments

- `F`: formulation type.

# Returns

- A backend singleton.
"""
function backend end

backend(::Type{<:CoaxialFormulation}) = LCMBackend()
backend(::Type{<:FEM}) = GmshBackend()

"""
    meshreport(path)

Return the measurements of the mesh written at `path` by a run of [`GmshBackend`](@ref):
its connected parts and holes, the elements, area and quality of each surface, and the
name, entities and measure of each physical group. The method is defined in the Gmsh
extension. A run keeps its meshes under `mesh/` of its directory when
`keep_run_directory = true`.
"""
function meshreport end

# `trace` keeps the stage matrices of the scan. A formulation with modes adds the controls of
# the loop of the modes.
defaults(::Type{LCMBackend}, ::Type{<:CoaxialFormulation}) = (trace = false,)
function defaults(::Type{LCMBackend}, ::Type{<:CoaxialFormulation{<:Modes.Formula}})
    return merge(defaults(LCMBackend, CoaxialFormulation),
        (max_evals = (default = 40, range = 1:typemax(Int)),
            rtol = (default = 1e-10, range = OpenInterval(0.0, Inf)),
            step_rtol = (default = 0.25, range = OpenInterval(0.0, Inf)),
            max_halvings = (default = 12, range = 0:typemax(Int))))
end

"""
$(TYPEDSIGNATURES)

Compute line parameters with the default backend from [`backend`](@ref).

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: formulas and formulation controls.

# Keywords

- `kw...`: computation options of the default backend.

# Returns

- A [`LineParameters`](@ref) record, or a [`PropagationParameters`](@ref) record for a
  formulation with a formula in the slot `modes`.

# Errors

- Throws `ArgumentError` for an unknown computation option or an unavailable backend
  implementation.
"""
function compute(problem::LineParametersProblem, formulation::AbstractFormulation; kw...)
    return compute(backend(typeof(formulation)), problem, formulation; kw...)
end

"""
$(TYPEDSIGNATURES)

Build the computation options once and compute line parameters on the supplied backend.

# Arguments

- `backend`: backend singleton by which the computation is executed.
- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: formulas and formulation controls.

# Keywords

- `kw...`: computation options of `backend`.

# Returns

- A [`LineParameters`](@ref) record, or a [`PropagationParameters`](@ref) record for a
  formulation with a formula in the slot `modes`.

# Errors

- Throws `ArgumentError` for an unknown computation option or an unsupported formulation.
"""
function compute(backend::AbstractBackend, problem::LineParametersProblem,
        formulation::AbstractFormulation; kw...)
    return compute(backend, problem, formulation,
        ComputationOptions(typeof(backend), typeof(formulation); kw...))
end

# The Gmsh extension declares the options on Type{GmshBackend}, more specific than this method.
function defaults(::Type{<:GmshBackend}, ::Type{<:FEM})
    throw(ArgumentError("the Gmsh backend runs in the Gmsh extension, which `using Gmsh, GetDP_jll` loads"))
end
