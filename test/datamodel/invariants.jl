using LineCableModels: CableData, Solid
using LineCableModels.DataModel: CONDUCTOR, PerforatedShape

# `DESIGNS`, of `runtests.jl`, lists each design that the tests before this file built. A
# failure lists the names of the designs that break the invariant.
@testset "Each design that the suite builds satisfies the invariants of a design and of its data" begin
    designs = last.(DESIGNS)
    @test !isempty(designs)
    equivalents = map(designs) do design
        try
            CableData(design)
        catch err
            err
        end
    end
    built = [(design, data)
             for (design, data) in zip(designs, equivalents)
             if data isa CableData]

    @testset "CableData returns the data of a cable or throws an ArgumentError or a DomainError" begin
        @test [design.id
               for (design, data) in zip(designs, equivalents)
               if !(data isa Union{CableData, ArgumentError, DomainError})] ==
              String[]
    end

    @testset "The regions of the data cover the outline of its design" begin
        # The tolerance is the one with which a design checks its own regions.
        @test [design.id
               for (design, data) in built
               if !isapprox(sum(placed -> area(placed.shape), regions(data)),
            area(boundary(design)); rtol = LineCableModels.tolerance(area(boundary(design))))] ==
              String[]
    end

    @testset "The conductors of the data are the terminals of its design, in their order" begin
        @test [design.id
               for (design, data) in built
               if length(conductors(data)) != length(terminals(design)) ||
                  [placed.tag
                   for placed in regions(data)
                   if placed.material isa CONDUCTOR] !=
                  [t.name for t in terminals(design)]] == String[]
    end

    @testset "A region that the data keep is a region of its design, with its cross-section and its material" begin
        # The dielectric regions of each cable of the data follow the regions of its design in
        # their order. Each is a region of the design with its tag, its cross-section and its
        # material. A stranded dielectric gives instead one region, in the outline of its
        # fill. The filler of an enclosure is one region too, in the outline of the fill. Its holes are
        # the members, or it is an annulus around a cable on its axis.
        violating = String[]
        for (design, data) in built, cable in nodes(data)

            k = 0
            for placed in cable.regions
                placed.material isa CONDUCTOR && continue
                k = findnext(
                    region -> region.tag == placed.tag &&
                              (region.shape == placed.shape &&
                               region.material == placed.material ||
                               region.shape isa PerforatedShape &&
                               boundary(region.shape) == boundary(placed.shape)),
                    regions(design), k + 1)
                k === nothing || continue
                push!(violating, design.id)
                break
            end
        end
        @test violating == String[]
    end

    @testset "No field of the data but its regions holds a part" begin
        # The types of the fields are those of the data, each type once. An empty
        # vector of dielectric layers has the element type `Union{}`, a subtype of every
        # type. The check intersects each type with that of a part.
        @test [name
               for B in unique(typeof(data) for (design, data) in built)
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
                visited = Solid[]
                foreach(placed -> push!(visited, placed), design.tree)
                eltype(mapped) == eltype(design) && mapped.tree == design.tree &&
                    regions(mapped) == regions(design) &&
                    boundary(mapped) == boundary(design) &&
                    terminals(mapped) == terminals(design) &&
                    visited == regions(design) && continue
            catch
            end
            push!(violating, design.id)
        end
        @test violating == String[]
    end
end
