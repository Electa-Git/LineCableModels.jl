"""
$(TYPEDEF)

Describe one cable by its parts, from the inside out. The parts are stored in `tree`, each
with its cross-section in the frame of the cable. The numbers are in the floating type `T`,
to which the numbers of the shapes and the materials promote.

The functions [`regions`](@ref), [`terminals`](@ref) and [`boundary`](@ref) return the
regions of the cable, its terminals and its outline.

$(TYPEDFIELDS)
"""
struct CableDesign{T <: Real}
    "Name of the cable."
    id::String
    "Parts of the cable, from the inside out."
    tree::Group{T}
    function CableDesign{T}(id::String, tree::Group{T}) where {T <: Real}
        return new{T}(id, tree)
    end
end

Base.eltype(::CableDesign{T}) where {T} = T

boundary(design::CableDesign) = boundary(design.tree)
Base.foreach(f, design::CableDesign) = foreach(f, design.tree)

"""
$(TYPEDSIGNATURES)

Return the terminals of `design`, from the inside out, each a [`Terminal`](@ref) with its
name and its part. Several terminals can have one name, such as copies of one core.
"""
function terminals(design::CableDesign{T}) where {T}
    # The walk ends at a terminal and at a stranded part, which contain no terminal.
    return Terminal{T}[node
                       for node in PreOrderDFS(
                               node -> !(node isa Union{Terminal, Stranded}), design)
                       if node isa Terminal]
end

# The regions cover the outline of the cable, and each conductive region has a terminal.
function validate(design::CableDesign{T}) where {T <: Real}
    covered = sum(region -> area(region.shape)::T, regions(design))
    outline = area(boundary(design))::T
    isapprox(covered, outline; rtol = sqrt(eps(float(outline)))) ||
        throw(DomainError(covered,
            "the regions of the cable $(design.id) must cover its outline of " *
            "$outline m²: a gap or an overlap lies between its parts"))
    metal(part) = filter(region -> region.material isa CONDUCTOR, regions(part))
    bound = mapreduce(metal, vcat, terminals(design); init = Solid{T}[])
    length(metal(design)) == length(bound) || throw(ArgumentError(
        "the conductive regions $(unique(region.tag for region in metal(design)
        if !any(===(region), bound))) of the cable $(design.id) must lie inside a " *
        "Terminal, which names their terminal"))
    return design
end

"""
$(TYPEDSIGNATURES)

Build the cable `id` from its parts, from the inside out. The parts are one
[`Group`](@ref), and each has its cross-section in the frame of the cable.

# Arguments

- `id`: name of the cable.
- `parts`: parts of the cable, from the inside out.

# Returns

- A [`CableDesign`](@ref).

# Errors

- Throws `ArgumentError` when no part is given or when a conductive region lies outside
  every [`Terminal`](@ref).
- Throws `DomainError` when the regions do not cover the outline of the cable: a part
  overlaps the part inside it or leaves a gap around it.
"""
function build(::Type{CableDesign}, id::AbstractString,
        parts::Vararg{AbstractCablePart, N}) where {N}
    tree = Group(parts...)
    # The parts of a design have one number type, to which their numbers promote with
    # `Float64`.
    T = promote_type(Float64, eltype(tree))
    return validate(CableDesign{T}(String(id), convert(AbstractCablePart{T}, tree)))
end
