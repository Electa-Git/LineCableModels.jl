"""
$(TYPEDEF)

Hold a cable as a sequence of concentric tubes about one axis, each of one material. The
coaxial formulations compute this sequence. [`CableData`](@ref) computes it from a design.

Each tube is a conductor or a dielectric layer. A cable with other cables in its bore has them
as its `members`, and its first tube is the filler around them. Each member is a
`CableData` of its own. A cable system has its cables as members, and no tubes.

Each terminal of the design is one region and one tube. The region is the cross-section of the
conductor, and the tube is its [`equivalent_tubular`](@ref). The material of each gives it the
resistance and the geometric mean radius of the conductor.

The data contain cross-sections, radii and materials. The overlength and the turns of the
regions of the design are in the materials and in the tubes.

$(TYPEDFIELDS)
"""
struct CableData{T <: Real}
    "Name of the cable or of the system."
    id::String
    """
    Regions of the cable outside its members, from the inside out, in the frame of the
    outermost data. A conductor has the name of its terminal.
    """
    regions::Vector{CablePart{T}}
    """
    Tubes from the inside out, each as `(r_in, r_ex, material, turns, flux, linkage)`: its
    radii \\[m\\], its material, and the `turns` \\[1/m\\], `flux` \\[m\\] and `linkage` of
    the axial field of its current by [`solenoid_correction`](@ref), zero for a dielectric.
    """
    tubes::Vector{@NamedTuple{r_in::T, r_ex::T,
        material::Union{
            Material{T, :conductor}, Material{T, :insulator}, Material{T, :semicon}},
        turns::T, flux::T, linkage::T}}
    "Cables in the first tube, or the cables of a system."
    members::Vector{CableData{T}}
end

# The data of two cables are equal when their fields are equal, and have one hash then.
function Base.:(==)(a::CableData, b::CableData)
    return all(field -> getfield(a, field) == getfield(b, field),
        fieldnames(CableData))
end
function Base.hash(data::CableData, h::UInt)
    return foldl((seed, field) -> hash(getfield(data, field), seed),
        fieldnames(CableData); init = hash(:CableData, h))
end

# The regions are drawn as those of a design are, each through its contour, the members first.
function draw(canvas, data::CableData)
    return [draw(canvas, node) for node in PostOrderDFS(data) if node isa CablePart]
end

"""
$(TYPEDSIGNATURES)

Reduce a cable design to its [`CableData`](@ref), in one walk of its parts, from the
inside out. Each part of an [`Enclosure`](@ref) that has a conductor is a member, a cable about
the centroid of its first conductor. A part without a conductor is no member: its regions
and its own members belong to the cable around it. The overlength of a region on a helix
multiplies its resistivity.

Each terminal is represented by one region under its name. The conductive regions of the
terminal carry direct current in parallel, and [`equivalent_circuit`](@ref) returns their
lumped quantities. The cross-section of the one region is the outline declared for the
conductor, such as the container of the fill of a stranded conductor. Inside a round outline
it is a circle, or an annulus that begins where the part inside it ends. Any other outline
is the cross-section itself.

The material of the region is the [`equivalent_material`](@ref) of that cross-section for
those quantities. One conductive region that fills the cross-section is the conductor
itself, with its own material at the resistivity of its overlength. The fill of the group of a conductor lies
inside its region and is no layer.

The tube of the conductor is the [`equivalent_tubular`](@ref) of the region. Its material
gives it the resistance and the geometric mean radius of the region.

A dielectric circle or annulus is one region. So is a group of dielectric regions in a
circle or an annulus, such as a tape and its fill. The region of the group has the composite
[`Material`](@ref) of its regions, each with its fraction of the area. The cross-section of
any other dielectric region is unchanged.

Each dielectric region outside the members is one tube. The tube of a circle or an annulus has
its radii. The cross-section of a layer around an outline other than a circle is
unchanged. Its tube, dielectric or conductor, is Ametani's cylinder of its own
cross-section. For an outline with no reflex corner, that cylinder is the annulus of the
thickness of the offset outside the tube before it.

The current of a laid conductor also has an axial field, described by
[`solenoid_correction`](@ref).

An enclosure is one tube, the filler, from the axis to its container. Its
fill is a region as the design places it. A container that is not round ends at the outer
radius of Ametani's cylinder, ``l / 2\\pi`` for its perimeter ``l``.

The dielectric regions inside an enclosure that belong to no member are regions of the data
as the design places them. The filler then has the composite [`Material`](@ref) of its own
material and theirs, each with its fraction of the area. The parts around the enclosure are
the tubes after the filler.

# Returns

- A [`CableData`](@ref) in the number type of the design.

# Notes

- The one region of a terminal represents metals of one relative permeability. The method
  warns when the conductive regions of the terminal have several. The region then has their
  shares of the direct current. This representation neglects the flux of the current of one
  metal in another, and the exchange of current between the metals above DC. Magnetic metal
  with a dielectric between it and the other metal is a terminal of its own, on the same
  connection.

# Errors

- Throws `ArgumentError` when one terminal is declared by two parts of a stack.
- Throws `ArgumentError` when two terminals of a stack are in contact, with no dielectric
  of some width between them.
- Throws `ArgumentError` when the conductive regions of a terminal have different
  reference temperatures.
- Throws `ArgumentError` when several conductive regions of a terminal lie around a part,
  and their outline or the outline of that part is not a circle.
- Throws `ArgumentError` when a conductive region belongs to no terminal.
- Throws `ArgumentError` when a group without a conductor lies in a container other than a
  circle or an annulus, or an enclosure lies around a conductor of its stack.
"""
CableData(design::CableDesign) = CableData(design.id, design.tree)

"""
$(TYPEDSIGNATURES)

Return the data of a system. Its members are the cables. A cable without a conductor around
its members gives them to the system.
"""
function CableData(system::CableSystem{T}) where {T <: Real}
    return append!(CableData{T}(system.id), map(=>, system.placements, system.designs))
end

# A cable starts empty, and its parts are added from the inside out.
function CableData{T}(id::String) where {T <: Real}
    CableData{T}(id, CablePart{T}[], [], CableData{T}[])
end
CableData(::String, design::CableDesign) = CableData(design)
function CableData(id::String, part::AbstractCablePart{T}) where {T <: Real}
    data = CableData{T}(id)
    push!(data, part)
    return data
end

# The number of conductors of a cable, with those of its members.
function Base.length(data::CableData)
    n = 0
    for tube in data.tubes
        n += tube.material isa CONDUCTOR
    end
    for member in data.members
        n += length(member)
    end
    return n
end

# The axis of a cable is the centroid of its first conductor, or of its outermost region where
# it has no conductor.
function centroid(data::CableData{T}) where {T <: Real}
    core = something(
        findfirst(placed -> placed.material isa CONDUCTOR, data.regions),
        lastindex(data.regions))
    return centroid(boundary(data.regions[core].shape))::Complex{T}
end

Base.push!(data::CableData, stack::Stack) = foldl(push!, stack.items; init = data)

# A dielectric region is one region and one tube around the others.
function Base.push!(data::CableData{T}, part::CablePart{T}) where {T <: Real}
    part.material isa CONDUCTOR && throw(ArgumentError(
        "the conductive region :$(part.tag) belongs to no terminal; CableData reads each " *
        "conductor from a Terminal"))
    tube = equivalent_tubular(part.shape)
    push!(data.regions, CablePart(part.tag, part.shape, part.material))
    push!(data.tubes,
        (r_in = r_in(tube), r_ex = r_ex(tube), material = part.material,
            turns = zero(T), flux = zero(T), linkage = zero(T)))
    return data
end

# A group outside a terminal is the pieces of one dielectric layer. Its regions tile its
# container, a circle or an annulus, and are one region of their equivalent material.
function Base.push!(data::CableData{T}, group::Group{T}) where {T <: Real}
    (; fill) = group
    container = fill.shape.outer::AbstractShape{T}
    container isa Union{Circular, Tubular} || throw(ArgumentError(
        "CableData forms a dielectric tube from a region or from a group in a circle " *
        "or an annulus; the container of :$(fill.tag) is a " *
        "$(nameof(typeof(container)))"))
    pieces = CablePart{T}[]
    foreach(placed -> push!(pieces, placed), group)
    return push!(data, CablePart(fill.tag, container, equivalent_material(pieces)))
end

# An enclosure makes one tube, the filler, of every dielectric inside its container. Each
# part that has a conductor is a member. The filler reaches from the axis to the circle
# that stands for the container.
function Base.push!(data::CableData{T}, enclosure::Enclosure{T}) where {T <: Real}
    (; regions, tubes) = data
    (; fill) = enclosure
    any(tube -> tube.material isa CONDUCTOR, tubes) && throw(ArgumentError(
        "the enclosure :$(fill.tag) lies around a conductor of its own stack; CableData places the conductors inside an enclosure as its parts"))
    for part in enclosure.parts
        member = CableData(data.id, part)
        if any(tube -> tube.material isa CONDUCTOR, member.tubes)
            push!(data.members, member)
        else
            append!(regions, member.regions)
            append!(data.members, member.members)
        end
    end
    push!(regions, CablePart(fill.tag, fill.shape, fill.material))
    empty!(tubes)
    push!(tubes,
        (r_in = zero(T),
            r_ex = r_ex(equivalent_tubular(fill.shape.outer::AbstractShape{T})),
            material = equivalent_material(regions),
            turns = zero(T), flux = zero(T), linkage = zero(T)))
    return data
end

# A terminal is one region and one tube around the others. One region that fills the
# cross-section of the terminal has the material of that region, at the resistivity of its
# overlength.
#
# The one material stands for metals of one relative permeability. With several, it keeps
# their shares of the direct current. It leaves out the flux of the current of one metal in
# another, and the exchange of current between them above DC.
function Base.push!(data::CableData{T}, terminal::Terminal{T}) where {T <: Real}
    (; regions, tubes) = data
    (; name, part) = terminal
    metal = Symbol[placed.tag for placed in regions if placed.material isa CONDUCTOR]
    name in metal && throw(ArgumentError(
        "a terminal is declared in two parts of one stack, whose terminals are $([metal; name]); " *
        "CableData reads the conductor of a terminal from one Terminal"))
    any(
        tube -> tube.material isa CONDUCTOR &&
                nominal(tube.r_ex) >= nominal(last(tubes).r_ex), tubes) &&
        throw(ArgumentError(
            "the terminals :$(last(metal)) and :$name are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
    table = strands(terminal)
    media = Material{T, :conductor}[strand.material for strand in table]
    T0 = first(media).T0
    all(m -> nominal(m.T0) == nominal(T0), media) || throw(ArgumentError(
        "the materials of the terminal :$name must share one reference temperature"))
    all(m -> nominal(m.mu_r) == nominal(first(media).mu_r), media) ||
        @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another"
    S = cross_section(part, regions)::AbstractShape{T}
    (; R, g, alpha, turns, flux, linkage) = equivalent_circuit(S, table)
    m = first(media)
    region = CablePart(name, S,
        length(table) == 1 && only(table).S == S ?
        (isone(nominal(only(table).ℓ)) ? m :
         Material(Val(:conductor), only(table).ℓ * m.rho, m.eps_r, m.mu_r, m.T0, m.alpha,
            m.rho_thermal, m.theta_max, m.tan_delta, m.sigma_solar)) :
        equivalent_material(S, R, g, T0, alpha))
    tube = equivalent_tubular(S)
    push!(regions, region)
    push!(tubes,
        (r_in = r_in(tube), r_ex = r_ex(tube),
            material = equivalent_material(tube, region, g), turns, flux, linkage))
    return data
end

# The cables of a system, each at its placement. The data of a design are made once, in its
# own frame, and each copy of it is placed. A cable without a conductor is no member: its
# regions and its members join those of `data`.
function Base.append!(data::CableData{T}, components::Vector{<:Pair}) where {T <: Real}
    made = IdDict{Any, CableData{T}}()
    for (at, component) in components
        member = resolve(at, get!(() -> CableData(data.id, component), made, component))
        if any(tube -> tube.material isa CONDUCTOR, member.tubes)
            push!(data.members, member)
        else
            append!(data.regions, member.regions)
            append!(data.members, member.members)
        end
    end
    return data
end

# A copy of the data of a cable in the frame around it.
function resolve(at::Placement{T}, data::CableData{T}) where {T <: Real}
    return CableData{T}(data.id,
        CablePart{T}[resolve(at, placed) for placed in data.regions],
        copy(data.tubes),
        CableData{T}[resolve(at, member) for member in data.members])
end

# The numbers of the data under `f`, such as a conversion to another number type, promoted
# with `Float64`.
function Base.map(f, data::CableData{T}) where {T}
    S = promote_type(Float64, typeof(f(zero(T))))
    return CableData{S}(
        data.id, [map(f, placed) for placed in data.regions],
        [(r_in = convert(S, f(tube.r_in)), r_ex = convert(S, f(tube.r_ex)),
             material = map(f, tube.material), turns = convert(S, f(tube.turns)),
             flux = convert(S, f(tube.flux)), linkage = convert(S, f(tube.linkage)))
         for tube in data.tubes],
        [map(f, member) for member in data.members])
end

"""
$(TYPEDSIGNATURES)

Return the axial field of every conductor of a cable, its members' first, as `(L, Φ)`. The
field of the conductor ``i`` crosses the conductors inside it. With its turns ``N_i``, its flux
``\\Phi_i`` \\[m\\] and its linkage ``\\Lambda_i``, the matrix has the entries

```math
L_{ii} = \\Lambda_i, \\qquad L_{ij} = L_{ji} = N_i \\Phi_j
```

for each conductor ``j`` inside ``i``, dimensionless, and zero for two conductors of which
neither is inside the other. The inductance per unit length is ``\\mu_0 \\pi L``.
"""
function solenoid_correction(data::CableData{T}) where {T <: Real}
    inside = @NamedTuple{L::Matrix{T}, Φ::Vector{T}}[solenoid_correction(member)
                                                     for member in data.members]
    Φ = reduce(vcat, Vector{T}[own.Φ for own in inside]; init = T[])
    L = zeros(T, length(Φ), length(Φ))
    k = 0
    for (own, _) in inside
        block = (k + 1):(k += size(own, 1))
        L[block, block] = own
    end
    for tube in data.tubes
        tube.material isa CONDUCTOR || continue
        L = [L tube.turns .* Φ; tube.turns .* Φ' tube.linkage]
        push!(Φ, tube.flux)
    end
    return (; L, Φ)
end
