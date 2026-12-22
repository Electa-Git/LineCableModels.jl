"""
$(TYPEDEF)

Describe one cable by its parts and by its regions. The parts are stored in `tree`, from the
inside out. Each region has its cross-section in the frame of the cable, and the table of
the terminals lists the conductive regions of each. The numbers are in the floating type
`T`, to which the numbers of the shapes and the materials promote.

$(TYPEDFIELDS)
"""
struct CableDesign{T <: Real}
    "Name of the cable."
    id::String
    "Parts of the cable, from the inside out."
    tree::Stack{T}
    "Regions, from the inside out. Together they cover the cross-section."
    regions::Vector{CablePart{T}}
    "Outline of the cable."
    outer::AbstractShape{T}
    "Terminals, each as `(name, regions)`: its name and its conductive regions."
    terminals::Vector{@NamedTuple{name::Symbol, regions::Vector{Int}}}
    function CableDesign{T}(id::String, tree::Stack{T},
            regions::Vector{CablePart{T}}, outer::AbstractShape{T},
            terminals::Vector{@NamedTuple{name::Symbol, regions::Vector{Int}}}
    ) where {T <: Real}
        return new{T}(id, tree, regions, outer, terminals)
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
    loose = unique([design.regions[index].tag
                    for index in findall(!, assigned)
                    if design.regions[index].material isa CONDUCTOR])
    isempty(loose) || throw(ArgumentError(
        "the conductive regions $loose of the cable $(design.id) must lie inside a " *
        "Terminal, which names their terminal"))
    return design
end

"""
$(TYPEDSIGNATURES)

Build the cable `id` from its parts, from the inside out. The parts are one
[`Stack`](@ref), and each has its cross-section in the frame of the cable. The design lists
their regions, and the conductive regions of each [`Terminal`](@ref).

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
    stack = Stack(parts...)
    # The parts of a design have one number type, to which their numbers promote with
    # `Float64`.
    T = promote_type(Float64, eltype(stack))
    tree = convert(AbstractCablePart{T}, stack)::Stack{T}
    design = CableDesign{T}(String(id), tree, CablePart{T}[], boundary(tree),
        @NamedTuple{name::Symbol, regions::Vector{Int}}[])
    return validate(push!(design, tree))
end

# The regions of a part join those of the design from the inside out, the fill of a group
# after its parts. A terminal is one row of the table, with the conductive regions inside it.
Base.push!(design::CableDesign, part::CablePart) = (push!(design.regions, part); design)
function Base.push!(design::CableDesign, stack::Stack)
    foreach(item -> push!(design, item), stack.items)
    return design
end
function Base.push!(design::CableDesign, group::Union{Group, Enclosure})
    foreach(part -> push!(design, part), group.parts)
    return push!(design, group.fill)
end
function Base.push!(design::CableDesign, terminal::Terminal)
    (; regions, terminals) = design
    start = length(regions)
    push!(design, terminal.part)
    push!(terminals,
        (name = terminal.name,
            regions = Int[k
                          for k in (start + 1):length(regions)
                          if regions[k].material isa CONDUCTOR]))
    return design
end

function Base.map(f::F, design::CableDesign) where {F}
    tree = map(f, design.tree)
    T = eltype(tree)
    return CableDesign{T}(design.id, tree,
        CablePart{T}[map(f, placed) for placed in design.regions], map(f, design.outer),
        copy(design.terminals))
end
