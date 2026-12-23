"""
$(TYPEDEF)

Describe the cables of a line in one cross-section: the design of each cable, its placement
and the conductor index of each of its terminals. With a conductor index `k ≥ 1`, a terminal
is connected to the conductor `k` of the circuit. Terminals with one index form one
conductor, and a terminal of index zero is eliminated. Cables can touch, and their placements
are stored as declared. The function [`regions`](@ref) returns the regions of the cables,
placed in the frame of the system.

$(TYPEDFIELDS)
"""
struct CableSystem{T <: Real}
    "Name of the system."
    id::String
    "Length of the line \\[m\\]."
    line_length::T
    "Designs of the cables, one per cable."
    designs::Vector{CableDesign{T}}
    "Placement of each cable in the frame of the system."
    placements::Vector{Placement{T}}
    """
    Terminals of the line, each as `(cable, label, connection)`, cable by cable in the order of
    the [`terminals`](@ref) of each design. A row contains the cable, the label
    `cable:<i>:<terminal>` with the cable and the name of the terminal, and the conductor
    index.
    """
    terminals::Vector{@NamedTuple{cable::Int, label::String, connection::Int}}
    # `build` checks a system; a system derived from a checked one, such as its map, takes no
    # check.
    function CableSystem{T}(
            id::String, line_length, designs, placements, terminals) where {
            T <: Real}
        return new{T}(id, line_length, designs, placements, terminals)
    end
end

Base.eltype(::CableSystem{T}) where {T} = T

function Base.foreach(f, system::CableSystem)
    for (at, design) in zip(system.placements, system.designs)
        foreach(region -> f(resolve(at, region)), design)
    end
end

# A connection specifies a conductor index, or zero, for each terminal name of its cable,
# once, and for no other name.
function validate(
        connection::AbstractVector{<:Pair{Symbol, <:Integer}}, design::CableDesign)
    declared = unique([terminal.name for terminal in terminals(design)])
    names = first.(connection)
    allunique(names) && issetequal(names, declared) || throw(ArgumentError(
        "the connection $connection of the cable $(design.id) must specify an index for " *
        "each of its terminals $declared, once, and for no other name"))
    all(>=(0), last.(connection)) || throw(DomainError(connection,
        "the connection of the cable $(design.id) must give each terminal a conductor " *
        "index k ≥ 1, or 0 to eliminate it"))
    return connection
end

# The line has a length, and the cables do not overlap: the circles about their placements
# that contain them can touch.
function validate(system::CableSystem{T}) where {T <: Real}
    isfinite(system.line_length) && system.line_length > zero(system.line_length) ||
        throw(DomainError(system.line_length,
            "CableSystem.line_length must be positive and finite"))
    for i in eachindex(system.designs), j in firstindex(system.designs):(i - 1)

        reach = far(boundary(system.designs[i]))::T + far(boundary(system.designs[j]))::T
        a, b = system.placements[i], system.placements[j]
        d = hypot(a.x - b.x, a.y - b.y)
        d + tolerance(reach) >= reach || throw(DomainError(d,
            "the cables $j and $i of $(system.id) overlap: their placements lie $d m " *
            "apart, closer than the $reach m that their outlines need"))
    end
    return system
end

"""
$(TYPEDSIGNATURES)

Build the system `id` of the cables of a line in one cross-section. Each cable is a design
at a placement in the frame of the system.
The connection of a cable maps each terminal name of its design to a conductor index. Each
terminal of that name is assigned the index, in each copy in which the name is declared, so
copies that share a name form one conductor. The placements are stored as declared, so
cables can touch.

# Arguments

- `designs`: designs of the cables.
- `placements`: placement of each cable in the frame of the system, its translation in
  \\[m\\] and its rotation in \\[rad\\].

# Keywords

- `connections`: one vector of pairs per cable. It maps each terminal name of its design to
  a conductor index `k ≥ 1`, or to zero to eliminate the terminal, as in
  `[:core => 1, :sheath => 2, :armour => 0]`.
- `id`: name of the system.
- `line_length`: length of the line \\[m\\].

# Returns

- A [`CableSystem`](@ref).

# Errors

- Throws `DimensionMismatch` when the designs, placements and connections differ in number.
- Throws `ArgumentError` when a connection omits a terminal name of its cable, or
  specifies a name that the cable lacks.
- Throws `DomainError` when a conductor index is negative, when the line length is not
  positive and finite, or when two cables overlap.
"""
function build(::Type{CableSystem}, designs::AbstractVector{CableDesign{D}},
        placements::AbstractVector{Placement{P}};
        connections::AbstractVector{<:AbstractVector{<:Pair{Symbol, <:Integer}}},
        id::AbstractString,
        line_length::Real) where {D <: Real, P <: Real}
    cables = eachindex(designs, placements, connections)
    T = promote_type(D, P, typeof(float(line_length)))
    own = CableDesign{T}[D === T ? designs[k] : map(Base.Fix1(convert, T), designs[k])
                         for k in cables]
    frames = Placement{T}[convert(Placement{T}, placements[k]) for k in cables]
    links = [Dict(validate(connections[k], own[k])) for k in cables]
    rows = [(cable = k, label = "cable:$k:$(terminal.name)",
                connection = Int(links[k][terminal.name]))
            for k in cables for terminal in terminals(own[k])]
    return validate(CableSystem{T}(String(id), line_length, own, frames, rows))
end
# Designs of several number types, or placements of several, are brought to the type that
# each promotes to.
function build(::Type{CableSystem}, designs::AbstractVector{<:CableDesign},
        placements::AbstractVector{<:Placement}; kwargs...)
    D = mapreduce(eltype, promote_type, designs; init = Union{})
    P = mapreduce(eltype, promote_type, placements; init = Union{})
    return build(CableSystem,
        CableDesign{D}[eltype(design) === D ? design : map(Base.Fix1(convert, D), design)
                       for design in designs],
        Placement{P}[convert(Placement{P}, at) for at in placements]; kwargs...)
end
