using LineCableModels: CableBlueprint, CablePart
using LineCableModels.DataModel: CONDUCTOR, PerforatedShape

# `DESIGNS`, of `runtests.jl`, lists each design that the tests before this file built. A
# failure lists the names of the designs that break the invariant.
@testset "Each design that the suite builds satisfies the invariants of a design and of its blueprint" begin
    designs = last.(DESIGNS)
    @test !isempty(designs)
    blueprints = map(designs) do design
        try
            make_blueprint(design)
        catch err
            err
        end
    end
    built = [(design, blueprint)
             for (design, blueprint) in zip(designs, blueprints)
             if blueprint isa CableBlueprint]

    @testset "make_blueprint returns a blueprint or throws an ArgumentError or a DomainError" begin
        @test [design.id
               for (design, blueprint) in zip(designs, blueprints)
               if !(blueprint isa Union{CableBlueprint, ArgumentError, DomainError})] ==
              String[]
    end

    @testset "The regions of a blueprint cover the outline of its design" begin
        # The tolerance is the one with which a design checks its own regions.
        @test [design.id
               for (design, blueprint) in built
               if !isapprox(sum(placed -> area(placed.shape), blueprint.regions),
            area(design.outer); rtol = sqrt(eps(float(area(design.outer)))))] ==
              String[]
    end

    @testset "The conductors of a blueprint are the terminals of its design, in their order" begin
        @test [design.id
               for (design, blueprint) in built
               if length(blueprint.material) != length(design.terminals) ||
                  [placed.source.tag
                   for placed in blueprint.regions
                   if placed.source.material isa CONDUCTOR] !=
                  [row.name for row in design.terminals]] == String[]
    end

    @testset "A region that a blueprint keeps is a region of its design, with its cross-section and its material" begin
        # The dielectric regions of a blueprint follow the regions of its design in their
        # order. Each is a region of the design with its tag, its cross-section and its
        # material. A dielectric group gives instead one region, in the outline of the fill
        # of the group.
        violating = String[]
        for (design, blueprint) in built
            k = 0
            for placed in blueprint.regions
                placed.source.material isa CONDUCTOR && continue
                k = findnext(
                    region -> region.source.tag == placed.source.tag &&
                              (region.shape == placed.shape &&
                               region.source.material == placed.source.material ||
                               region.shape isa PerforatedShape &&
                               region.shape.outer == placed.shape),
                    design.regions, k + 1)
                k === nothing || continue
                push!(violating, design.id)
                break
            end
        end
        @test violating == String[]
    end

    @testset "No region of a blueprint is declared by an Offset, and no field but its regions holds a part" begin
        @test [design.id
               for (design, blueprint) in built
               if any(placed -> placed.source.primitive isa Offset, blueprint.regions)] ==
              String[]
        # The types of the fields are those of the blueprints, each type once. An empty
        # vector of dielectric layers has the element type `Union{}`, a subtype of every
        # type. The check intersects each type with that of a part.
        @test [name
               for B in unique(typeof(blueprint) for (design, blueprint) in built)
               for (name, F) in zip(fieldnames(B), fieldtypes(B))
               if name !== :regions &&
                  (typeintersect(F, AbstractCablePart) !== Union{} ||
                   typeintersect(eltype(F), AbstractCablePart) !== Union{})] == Symbol[]
    end

    @testset "map(float, design) gives the design again, and foreach visits its regions once, in their order" begin
        # Two designs are the same when their number types are, and when their trees, their
        # regions, their outlines and their tables are equal by `==`.
        violating = String[]
        for design in designs
            try
                mapped = map(float, design)
                visited = CablePart[]
                foreach(placed -> push!(visited, placed), design.tree)
                eltype(mapped) == eltype(design) && mapped.tree == design.tree &&
                    mapped.regions == design.regions && mapped.outer == design.outer &&
                    mapped.terminals == design.terminals &&
                    mapped.repeats == design.repeats &&
                    [placed.source for placed in visited] ==
                    [placed.source for placed in design.regions] && continue
            catch
            end
            push!(violating, design.id)
        end
        @test violating == String[]
    end
end
