"""
$(TYPEDEF)

Describe one cable by its resolved parts and the regions placed by them. The resolved parts
are stored in `tree`, where a copy of a repeat and a component of an enclosure lie in their
own frames. Its tables map the regions to terminals and to the copies of repeats. Each table
row contains resolved values in the floating type `T`, to which numbers from shapes and
materials promote. The resolved shapes of the regions are in `T`.

$(TYPEDFIELDS)
"""
struct CableDesign{T <: Real}
    "Name of the cable."
    id::String
    "Assembly of the resolved parts, from the inside out. Each terminal contains its conductor alone."
    tree::Assembly{T}
    "Placed regions, from the inside out. Together they cover the cross-section."
    regions::Vector{CablePart{T}}
    "Outline of the cable."
    outer::AbstractShape{T}
    terminals::Vector{@NamedTuple{
        name::Symbol, scope::Vector{Int},
        regions::Vector{Int}}}
    "Repeats, each as `(placements, copies)`: the placement and the regions of each copy."
    repeats::Vector{@NamedTuple{
        placements::Vector{Placement{T}}, copies::Vector{UnitRange{Int}}}}
    function CableDesign{T}(id::String, tree::Assembly{T},
            regions::Vector{CablePart{T}}, outer::AbstractShape{T},
            terminals::Vector{@NamedTuple{
                name::Symbol, scope::Vector{Int}, regions::Vector{Int}}},
            repeats::Vector{@NamedTuple{
                placements::Vector{Placement{T}}, copies::Vector{UnitRange{Int}}}}
    ) where {T <: Real}
        return new{T}(id, tree, regions, outer, terminals, repeats)
    end
end

Base.eltype(::CableDesign{T}) where {T} = T

# The regions cover the outline of the cable, and each conductive region has a terminal.
function validate(design::CableDesign{T}) where {T <: Real}
    covered = sum(placed -> area(placed.shape)::T, design.regions)
    outline = area(design.outer)::T
    isapprox(covered, outline; rtol = sqrt(eps(float(outline)))) ||
        throw(DomainError(covered,
            "the regions of the cable $(design.id) must cover its outline of " *
            "$outline m²: a gap or an overlap lies between its parts"))
    assigned = falses(length(design.regions))
    for row in design.terminals
        assigned[row.regions] .= true
    end
    loose = unique([design.regions[index].source.tag
                    for index in findall(!, assigned)
                    if design.regions[index].source.material isa CONDUCTOR])
    isempty(loose) || throw(ArgumentError(
        "the conductive regions $loose of the cable $(design.id) must lie inside a " *
        "Terminal, which names their terminal"))
    return design
end

"""
$(TYPEDSIGNATURES)

Build the cable `id` from its parts. The parts are one [`Assembly`](@ref), the unit of
cable, and they are resolved from the center of the cable outward into placed regions. The
design stores the resolved assembly, and its tables list the conductive regions of each
terminal and the copies of each repeat. The cable is the first sub-cable of its design, at
the origin. Each component of an enclosure and each copy of a repeated part other than a
region is a sub-cable inside it.

# Arguments

- `id`: name of the cable.
- `parts`: declared parts, from the inside out.

# Returns

- A [`CableDesign`](@ref).

# Errors

- Throws `ArgumentError` when no part is given or when a conductive region lies outside
  every [`Terminal`](@ref).
- Throws `ArgumentError` when a [`Terminal`](@ref) contains no conductive region, or when a
  [`Group`](@ref) contains a terminal.
- Throws `DomainError` when a part overlaps the part inside it or leaves a gap around it.
- Throws `DomainError` when a region extends beyond its group or its enclosure.
"""
function build(::Type{CableDesign}, id::AbstractString,
        parts::Vararg{AbstractCablePart, N}) where {N}
    return build(CableDesign, id, Assembly(parts...))
end
# The parts of a design have one number type, to which their numbers promote with `Float64`.
# The type of the assembly records the type that they promote to.
function build(::Type{CableDesign}, id::AbstractString, assembly::Assembly{S}) where {S <:
                                                                                      Real}
    T = promote_type(Float64, S)
    # The tables of the frame of the cable. Each region says in `outermost` whether it lies
    # inside no other, and `cables` has the numbers of the sub-cables.
    tables = (regions = CablePart{T}[], outermost = Bool[],
        terminals = @NamedTuple{
            name::Symbol, scope::Vector{Int}, regions::Vector{Int}}[],
        repeats = @NamedTuple{
            placements::Vector{Placement{T}}, copies::Vector{UnitRange{Int}}}[],
        cables = Int[])
    declared = convert(AbstractCablePart{T}, assembly)::Assembly{T}
    resolved = resolve(EmptyBoundary(), declared, tables)
    return validate(CableDesign{T}(String(id), resolved.first::Assembly{T}, tables.regions,
        resolved.second::AbstractShape{T}, tables.terminals, tables.repeats))
end

function Base.map(f::F, design::CableDesign) where {F}
    tree = map(f, design.tree)
    T = eltype(tree)
    return CableDesign{T}(design.id, tree,
        CablePart{T}[map(f, placed) for placed in design.regions], map(f, design.outer),
        copy(design.terminals),
        [(placements = Placement{T}[map(f, at) for at in row.placements],
             copies = row.copies) for row in design.repeats])
end
