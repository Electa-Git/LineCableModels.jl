# A design and each of its parts print as a tree: one line for a node, and its parts
# below it. The data of a cable print as their regions below their name.

children(design::CableDesign) = design.tree.parts
children(data::CableData) = [data.members; data.regions]
children(group::Group) = group.parts
children(node::Terminal) = (node.part,)
children(::Solid) = ()

# The parts in a filler print in their order. Consecutive regions whose lines are equal but
# for the place of their cross-section, the wires of a course, print as one line: their
# count before the line of the first.
function children(node::Union{Stranded, Enclosure})
    rows, lines = Any[], String[]
    for part in node.parts
        line = part isa Solid ?
               sprint(printnode, part; context = (:compact => true, :place => false)) : ""
        if !isempty(line) && !isempty(lines) && line == last(lines)
            row = last(rows)
            rows[end] = row isa Pair ? (row.first + 1 => row.second) : (2 => row)
        else
            push!(rows, part)
            push!(lines, line)
        end
    end
    return rows
end
children(::Pair{Int, <:Solid}) = ()
function printnode(io::IO, row::Pair{Int, <:Solid})
    print(io, row.first, " × ")
    return printnode(io, row.second)
end

printnode(io::IO, design::CableDesign) = print(io, "CableDesign \"", design.id, "\"")
function printnode(io::IO, data::CableData)
    return print(io, "CableData \"", data.id, "\"")
end
printnode(io::IO, ::Group) = print(io, "Group")
printnode(io::IO, terminal::Terminal) = print(io, "Terminal :", terminal.name)
printnode(io::IO, node::Stranded) = printnode(io, node.fill, "Stranded")
printnode(io::IO, node::Enclosure) = printnode(io, node.fill, "Enclosure")

# The line of a region gives its tag, its cross-section and its material after the word of
# its node, then its overlength and the turns per unit length of each helix that it follows.
function printnode(io::IO, part::Solid, node::String = "Solid")
    print(io, node, "  :", part.tag, "  ")
    printnode(io, part.shape)
    print(io, "  ")
    printnode(io, part.material)
    isempty(part.helices) && return nothing
    print(io, ", ℓ = ", overlength(part), ", N = ")
    return join(io, [inv(pitch(lay, circle.r)) for (circle, lay) in part.helices], " + ")
end

function printnode(io::IO, material::CONDUCTOR)
    return print(io, "conductor, ρ = ", material.electric.ρ, ", μr = ",
        material.electric.μᵣ)
end
function printnode(io::IO, material::Material{<:Real, :semicon})
    return print(io, "semicon, ρ = ", material.electric.ρ, ", εr = ",
        material.electric.εᵣ)
end
function printnode(io::IO, material::Material)
    return print(io, "insulator, εr = ", material.electric.εᵣ)
end

# A primitive prints as its constructor without the type parameters, followed by its
# placement when that lies off the origin.
function printnode(io::IO, shape::Union{
        Circular, Tubular, Rectangular, SectorShaped, Elliptic})
    print(io, nameof(typeof(shape)), "(")
    join(io, (getfield(shape, k) for k in 1:(nfields(shape) - 1)), ", ")
    print(io, ")")
    get(io, :place, true)::Bool || return nothing
    iszero(shape.at.x) && iszero(shape.at.y) && iszero(shape.at.φ) && return nothing
    print(io, " ")
    return printnode(io, shape.at)
end
function printnode(io::IO, shape::Polygonal)
    print(io, "Polygonal of ", length(shape.vertices), " vertices")
    get(io, :place, true)::Bool || return nothing
    iszero(shape.at.x) && iszero(shape.at.y) && iszero(shape.at.φ) && return nothing
    print(io, " ")
    return printnode(io, shape.at)
end
function printnode(io::IO, shape::ArcPolygon)
    print(io, "ArcPolygon of ", length(shape.outer), " curves")
end
function printnode(io::IO, shape::PackedShape)
    print(io, "PackedShape of ", length(shape.outer), " curves from ")
    return printnode(IOContext(io, :place => false), shape.primary)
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

"""
$(TYPEDSIGNATURES)

Show a cable design, a part of one or a data as a tree: one line for each node, and its
parts below it. Lengths are in \\[m\\], angles in \\[rad\\] and resistivities in \\[Ω·m\\].
"""
function Base.show(io::IO, ::MIME"text/plain",
        part::Union{CableDesign, AbstractCablePart, CableData})
    text = sprint(; context = IOContext(io, :compact => true)) do buffer
        return print_tree(buffer, part; maxdepth = typemax(Int))
    end
    return print(io, chomp(text))
end
