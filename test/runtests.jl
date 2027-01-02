using Test
using Aqua
using ExplicitImports: test_explicit_imports
using LineCableModels
using Measurements
using ForwardDiff
using Random: Xoshiro
using Statistics: cor, mean, quantile, std

# Each design that a test builds joins `DESIGNS` once, in the order of its first build.
# `datamodel/invariants.jl` checks the invariants of a design and of its data on each.
# The method calls the package's own and returns its design.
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

# The data of a cable and of its members, each after its own members, as the rows of its
# matrices.
nodes(data) = [mapreduce(nodes, vcat, data.members; init = empty(data.members)); data]
# The tubes of a cable without those of its members: the radii of the circle or the annulus of each, its
# material and the helices of its current.
function annuli(data)
    return [(r_in = r_in(tube.shape), r_ex = r_ex(tube.shape), tube.material, tube.helices)
            for tube in data.tubes]
end
tubes(data) = mapreduce(annuli, vcat, nodes(data))
function conductors(data)
    filter(tube -> tube.material isa Material{<:Any, :conductor}, tubes(data))
end
function dielectrics(data)
    filter(tube -> !(tube.material isa Material{<:Any, :conductor}), tubes(data))
end
# The turns of the current of a tube, the area over π that they enclose, each turn that of its
# circle, and the linkage of its axial field with itself.
function axial(tube)
    (; helices) = tube
    return (turns = sum(last, helices; init = 0.0),
        flux = sum(N * circle.r^2 for (circle, N) in helices; init = 0.0),
        linkage = LineCableModels.DataModel.solenoid_correction(helices, helices))
end

# The circle or the annulus about the origin that a formula takes.
function ring(r_in, r_ex)
    T = promote_type(typeof(r_in), typeof(r_ex))
    at = Placement{T}(zero(T), zero(T), zero(T))
    return iszero(LineCableModels.nominal(r_in)) ? Circular{T}(r_ex, at) :
           Tubular{T}(r_in, r_ex, at)
end

@testset "LineCableModels" begin
    include("accuracy.jl")
    # The FEM workflow sets LINECABLEMODELS_FEM to run the tests that mesh and solve, and
    # those alone. With `small` they are four of the reference systems, which every system
    # solves. The plain run has every other file.
    if haskey(ENV, "LINECABLEMODELS_FEM")
        include("references/problems.jl")
        include("gmsh/references.jl")
        if ENV["LINECABLEMODELS_FEM"] != "small"
            include("gmsh/mesh.jl")
            include("gmsh/compute.jl")
            include("gmsh/modes.jl")
        end
    elseif haskey(ENV, "LINECABLEMODELS_ACCURACY")
        # The tests with a row in `references/accuracy.tsv`, alone, which write the file.
        include("references/problems.jl")
        include("engine/references.jl")
        include("engine/interior.jl")
        write_accuracy()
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
        include("parametricinputs/points.jl")
        include("parametricinputs/builder.jl")
        include("engine/problem.jl")
        include("engine/relations.jl")
        include("engine/impedance.jl")
        include("engine/input.jl")
        include("engine/designs.jl")
        include("basegeometry/basegeometry.jl")
        include("basegeometry/gmd.jl")
        include("datamodel/gmd.jl")
        include("datamodel/data.jl")
        include("engine/references.jl")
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
        include("engine/parametric.jl")
        include("engine/sensitivity.jl")
        include("engine/rejection.jl")
        include("engine/modes.jl")
        include("engine/eigentracking.jl")
        include("engine/interior.jl")
        include("engine/fortescue.jl")
        include("engine/linemodels.jl")
        include("atpdraw/atpdraw.jl")
        include("measurements/extension.jl")
        include("measurements/propagation.jl")
        include("forwarddiff/extension.jl")
        include("forwarddiff/compute.jl")
        include("forwarddiff/gmd.jl")
        include("measurements/gmd.jl")
        include("intervals/extension.jl")
        include("arblib/extension.jl")
        include("makie/extension.jl")
        include("gmsh/options.jl")
        include("gmsh/model.jl")
        include("gmsh/geometry.jl")
        include("gmsh/rotated_pieces.jl")
        @testset "explicit imports" begin
            checks = (no_implicit_imports = (; skip = (Base, Core)),
                all_explicit_imports_via_owners = (; allow_internal_imports = false),
                all_explicit_imports_are_public = (;
                    from = (LineCableModels,), allow_internal_imports = false),
                all_qualified_accesses_via_owners = (; allow_internal_accesses = false),
                all_qualified_accesses_are_public = (;
                    from = (LineCableModels,), allow_internal_accesses = false))
            test_explicit_imports(LineCableModels; checks...)
            # An extension is one file `ext/<name>.jl` or a folder `ext/<name>/<name>.jl`.
            for name in (:LineCableModelsGmshExt, :LineCableModelsMeasurementsExt,
                :LineCableModelsForwardDiffExt, :LineCableModelsIntervalArithmeticExt,
                :LineCableModelsArblibExt, :LineCableModelsMakieExt)
                E = Base.get_extension(LineCableModels, name)
                E isa Module || continue
                path = joinpath(pkgdir(LineCableModels), "ext", string(name))
                test_explicit_imports(
                    E, isfile(path * ".jl") ? path * ".jl" :
                       joinpath(path, string(name, ".jl"));
                    checks...)
            end
        end
    end
    include("datamodel/invariants.jl")
end
