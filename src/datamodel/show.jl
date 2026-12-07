# A design and each of its parts print as a tree: one line for a node, and its parts
# below it. A blueprint prints as its regions below its name.

children(design::CableDesign) = design.tree.parts
children(blueprint::CableBlueprint) = blueprint.regions
children(stack::Stack) = stack.items
children(assembly::Assembly) = assembly.parts
children(node::Union{Terminal, Repeat, Lay, Packing}) = (node.part,)
children(node::Group) = (node.contents,)
function children(node::Enclosure{T, <:Union{Region{T}, CablePart{T}},
        <:Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}}}) where {T <: Real}
    return node.components
end
children(node::Enclosure) = (node.components,)
children(::Union{Region, CablePart}) = ()

printnode(io::IO, design::CableDesign) = print(io, "CableDesign \"", design.id, "\"")
function printnode(io::IO, blueprint::CableBlueprint)
    return print(io, "CableBlueprint \"", blueprint.id, "\"")
end
printnode(io::IO, ::Stack) = print(io, "Stack")
printnode(io::IO, terminal::Terminal) = print(io, "Terminal :", terminal.name)
printnode(io::IO, ::Assembly) = print(io, "Assembly")
function printnode(io::IO, member::Pair{<:Placement, <:AbstractCablePart})
    printnode(io, first(member))
end
printnode(io::IO, ::Packing{Circular}) = print(io, "Packing")
printnode(io::IO, ::Packing{L}) where {L} = print(io, "Packing  ", nameof(L))
printnode(io::IO, node::Group) = printnode(io, node.fill, "Group")
printnode(io::IO, node::Enclosure) = printnode(io, node.fill, "Enclosure")
function printnode(io::IO, node::Repeat)
    print(io, "Repeat  ")
    return printnode(io, node.pattern)
end
function printnode(io::IO, node::Lay)
    print(io, "Lay  ")
    return printnode(io, node.helix)
end

# The line of a region gives its tag, its cross-section and its material after the word of
# its node.
function printnode(io::IO, region::Region, node::String = "Region")
    print(io, node, "  :", region.tag, "  ")
    printnode(io, region.primitive)
    print(io, "  ")
    return printnode(io, region.material)
end
function printnode(io::IO, part::CablePart, node::String = "Region")
    print(io, node, "  :", part.source.tag, "  ")
    printnode(io, part.shape)
    print(io, "  ")
    return printnode(io, part.source.material)
end

function printnode(io::IO, material::CONDUCTOR)
    return print(io, "conductor, ρ = ", material.rho, ", μr = ", material.mu_r)
end
function printnode(io::IO, material::Material{<:Real, :semicon})
    return print(io, "semicon, ρ = ", material.rho, ", εr = ", material.eps_r)
end
printnode(io::IO, material::Material) = print(io, "insulator, εr = ", material.eps_r)

# A primitive prints as its constructor without the type parameters, followed by its
# placement when that lies off the origin.
function printnode(io::IO, shape::Union{
        Circular, Tubular, Rectangular, SectorShaped, Elliptic})
    print(io, nameof(typeof(shape)), "(")
    join(io, (getfield(shape, k) for k in 1:(nfields(shape) - 1)), ", ")
    print(io, ")")
    iszero(shape.at.x) && iszero(shape.at.y) && iszero(shape.at.φ) && return nothing
    print(io, " ")
    return printnode(io, shape.at)
end
function printnode(io::IO, shape::Polygonal)
    print(io, "Polygonal of ", length(shape.vertices), " vertices")
    iszero(shape.at.x) && iszero(shape.at.y) && iszero(shape.at.φ) && return nothing
    print(io, " ")
    return printnode(io, shape.at)
end
function printnode(io::IO, shape::ArcPolygon)
    print(io, "ArcPolygon of ", length(shape.outer), " curves")
end
function printnode(io::IO, shape::PerforatedShape)
    printnode(io, shape.outer)
    return print(io, " with ", length(shape.holes), length(shape.holes) == 1 ? " hole" :
                                                    " holes")
end
function printnode(io::IO, at::Placement)
    print(io, "at (", at.x, ", ", at.y, ")")
    iszero(at.φ) && return nothing
    return print(io, ", φ = ", at.φ)
end

# A declared pattern and a helix print each argument that differs from its default, an
# angle under its symbol.
function printnode(io::IO, pattern::CircularPattern)
    print(io, "CircularPattern(", pattern.n, "; r = ")
    printnode(io, pattern.r)
    iszero(pattern.start_angle) || print(io, ", φ0 = ", pattern.start_angle)
    pattern.span == 2π || print(io, ", span = ", pattern.span)
    iszero(pattern.gap_frac) || print(io, ", gap_frac = ", pattern.gap_frac)
    return print(io, ")")
end
function printnode(io::IO, pattern::LinearPattern)
    print(io, "LinearPattern(", pattern.n, ", ", pattern.pitch)
    iszero(pattern.φ) || print(io, ", ", pattern.φ)
    return print(io, ")")
end
function printnode(io::IO, placements::AbstractVector{<:Placement})
    print(io, length(placements), length(placements) == 1 ? " placement" : " placements")
end
function printnode(io::IO, helix::Helix)
    printnode(io, helix.lay)
    helix.dir == 1 || print(io, ", dir = -1")
    iszero(helix.start_angle) || print(io, ", φ0 = ", helix.start_angle)
    return nothing
end
printnode(io::IO, lay::LayRatio) = print(io, "LayRatio(", lay.q, ")")
printnode(io::IO, lay::Pitch) = print(io, "Pitch(", lay.p, ")")
printnode(io::IO, lay::LayAngle) = print(io, "LayAngle(", lay.β, ")")

"""
$(TYPEDSIGNATURES)

Show a cable design, a part of one or a blueprint as a tree: one line for each node, and its
parts below it. Lengths are in \\[m\\], angles in \\[rad\\] and resistivities in \\[Ω·m\\].
"""
function Base.show(io::IO, ::MIME"text/plain",
        part::Union{CableDesign, AbstractCablePart, CableBlueprint})
    text = sprint(; context = IOContext(io, :compact => true)) do buffer
        return print_tree(buffer, part; maxdepth = typemax(Int))
    end
    return print(io, chomp(text))
end
