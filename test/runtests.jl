using Test
using Aqua
using LineCableModels
using Measurements
using ForwardDiff

# Each design that a test builds joins `DESIGNS` once, in the order of its first build.
# `datamodel/invariants.jl` checks the invariants of a design and of its blueprint on each.
# Each method calls the package's own and returns its design. The second keeps a design of
# one assembly from an ambiguity between the first and the package's method.
const DESIGNS = Pair{UInt, CableDesign}[]
function LineCableModels.Commons.build(
        ::Type{CableDesign}, id::String, parts::AbstractCablePart...)
    design = invoke(
        build, Tuple{Type{CableDesign}, AbstractString, Vararg{AbstractCablePart}},
        CableDesign, id, parts...)
    key = hash(typeof(design), hash(design.tree, hash(id)))
    any(entry -> entry.first == key, DESIGNS) || push!(DESIGNS, key => design)
    return design
end
function LineCableModels.Commons.build(::Type{CableDesign}, id::String, assembly::Assembly)
    return invoke(build, Tuple{Type{CableDesign}, AbstractString, Assembly},
        CableDesign, id, assembly)
end

@testset "LineCableModels" begin
    # The FEM workflow sets LINECABLEMODELS_FEM to run the tests that mesh and solve, and
    # those alone. They take the reference problems. The plain run has every other file.
    if haskey(ENV, "LINECABLEMODELS_FEM")
        include("references/problems.jl")
        include("gmsh/mesh.jl")
        include("gmsh/compute.jl")
        include("gmsh/modes.jl")
    else
        @testset "Aqua" begin
            Aqua.test_all(LineCableModels)
        end
        include("workload.jl")
        include("commons/commons.jl")
        include("materials/materials.jl")
        include("earth/earth.jl")
        include("datamodel/geometry.jl")
        include("datamodel/rotated_contours.jl")
        include("datamodel/derivatives.jl")
        include("datamodel/design.jl")
        include("datamodel/system.jl")
        include("references/problems.jl")
        include("datamodel/builders.jl")
        include("engine/problem.jl")
        include("engine/laws.jl")
        include("engine/impedance.jl")
        include("engine/input.jl")
        include("engine/designs.jl")
        include("basegeometry/basegeometry.jl")
        include("basegeometry/gmd.jl")
        include("datamodel/gmd.jl")
        include("datamodel/make_blueprint.jl")
        include("engine/stages.jl")
        include("references/input.jl")
        include("engine/reductions.jl")
        include("engine/integral.jl")
        include("engine/martins2026.jl")
        include("engine/ideal.jl")
        include("engine/gary1976.jl")
        include("engine/wedepohl1973.jl")
        include("engine/saad1996.jl")
        include("engine/lucca1994.jl")
        include("engine/martins2024.jl")
        include("engine/pettersson1999.jl")
        include("engine/ametani2009.jl")
        include("engine/carson1926.jl")
        include("engine/pollaczek1926.jl")
        include("engine/papadopoulos2010.jl")
        include("engine/wise1934.jl")
        include("engine/wise1948.jl")
        include("engine/xue2018.jl")
        include("engine/formulation.jl")
        include("engine/compute.jl")
        include("engine/modes.jl")
        include("engine/interior.jl")
        include("engine/result.jl")
        include("measurements/extension.jl")
        include("measurements/propagation.jl")
        include("forwarddiff/extension.jl")
        include("forwarddiff/compute.jl")
        include("forwarddiff/gmd.jl")
        include("measurements/gmd.jl")
        include("intervals/extension.jl")
        include("makie/extension.jl")
        include("gmsh/options.jl")
        include("gmsh/model.jl")
        include("gmsh/geometry.jl")
        include("gmsh/rotated_pieces.jl")
        include("architecture/architecture.jl")
    end
    include("datamodel/invariants.jl")
end
