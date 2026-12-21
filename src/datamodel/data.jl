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

The data contain cross-sections, radii and materials. They contain no `Repeat`, `Offset`,
`Packing` or helix of the design.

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

Reduce a cable design to its [`CableData`](@ref), in one walk of its resolved parts, from the
inside out. Each component of an [`Enclosure`](@ref) that has a conductor is a member, a cable
about the centroid of its first conductor. A component without a conductor is no member: its
regions and its own members belong to the cable around it. The copies of a laid repeat follow its helix at the
distance of their axes from its center. The resistivity of their conductors is multiplied by
the overlength of the helix.

Each terminal is represented by one region under its name. The conductive regions of the
terminal carry direct current in parallel, and [`equivalent_circuit`](@ref) returns their
lumped quantities. The cross-section of the one region is the outline declared for the
conductor, such as the container of the fill of a stranded conductor. Inside a round outline
it is a circle, or an annulus that begins where the part inside it ends. Any other outline
is the cross-section itself.

The material of the region is the [`equivalent_material`](@ref) of that cross-section for
those quantities. One conductive region that fills the cross-section and lies straight is
the conductor itself, with its own material. The fill of the group of a conductor lies
inside its region and is no layer.

The tube of the conductor is the [`equivalent_tubular`](@ref) of the region. Its material
gives it the resistance and the geometric mean radius of the region.

A dielectric circle or annulus is one region. So is a group of dielectric regions in a
circle or an annulus, such as a tape and its fill. The region of the group has the composite
[`Material`](@ref) of its regions, each with its fraction of the area. The cross-section of
any other dielectric region is unchanged.

Each dielectric region outside the members is one tube. The tube of a circle or an annulus has
its radii. The cross-section of a region declared by an offset around an outline other than a
circle is unchanged. Its tube, dielectric or conductor, is Ametani's cylinder of its own
cross-section. For an outline with no reflex corner, that cylinder is the annulus of the
thickness of the offset outside the tube before it.

The current of a laid conductor also has an axial field, described by
[`solenoid_correction`](@ref).

The fill of an enclosure is a region as the design places it. The enclosure is one tube, the
filler, from the axis to its container. A container that is not round ends at the outer radius
of Ametani's cylinder, ``l / 2\\pi`` for its perimeter ``l``.

The dielectric regions inside the enclosure that belong to no member are regions of the data as
the design places them. The filler then has the composite [`Material`](@ref) of its own material
and theirs, each with its fraction of the area. The parts around the enclosure are the tubes
after the filler.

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
- Throws `ArgumentError` when a terminal encloses the components of an enclosure.
- Throws `ArgumentError` when several conductive regions of a terminal lie around a part,
  and their outline or the outline of that part is not a circle.
- Throws `ArgumentError` when a stack contains a part other than a terminal, a region, an
  enclosure, or a group in a circle or an annulus.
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
        findfirst(placed -> placed.source.material isa CONDUCTOR, data.regions),
        lastindex(data.regions))
    return centroid(boundary(data.regions[core].shape))::Complex{T}
end

Base.push!(data::CableData, stack::Stack) = foldl(push!, stack.items; init = data)
Base.push!(data::CableData, assembly::Assembly) = foldl(push!, assembly.parts; init = data)

# A dielectric part is one region and one tube around the others.
function Base.push!(data::CableData{T}, part::AbstractCablePart{T}) where {T <: Real}
    region = CablePart(part)
    tube = equivalent_tubular(region.shape)
    push!(data.regions, region)
    push!(data.tubes,
        (r_in = r_in(tube), r_ex = r_ex(tube), material = region.source.material,
            turns = zero(T), flux = zero(T), linkage = zero(T)))
    return data
end

# An enclosure makes one tube, the filler, of every dielectric inside its container. The
# filler reaches from the axis to the circle that stands for the container.
function Base.push!(data::CableData{T}, enclosure::Enclosure{T}) where {T <: Real}
    (; regions, tubes) = data
    any(tube -> tube.material isa CONDUCTOR, tubes) && throw(ArgumentError(
        "an enclosure lies around a conductor of its own stack; CableData places the conductors inside an enclosure as its components"))
    append!(data, enclosure.components)
    push!(regions, CablePart(enclosure.fill))
    empty!(tubes)
    push!(tubes,
        (r_in = zero(T), r_ex = r_ex(equivalent_tubular(enclosure.fill.shape.outer)),
            material = equivalent_material(regions),
            turns = zero(T), flux = zero(T), linkage = zero(T)))
    return data
end

# A terminal is one region and one tube around the others. One straight region that fills the
# cross-section of the terminal has the material of that region.
#
# The one material stands for metals of one relative permeability. With several, it keeps
# their shares of the direct current. It leaves out the flux of the current of one metal in
# another, and the exchange of current between them above DC.
function Base.push!(data::CableData{T}, terminal::Terminal{T}) where {T <: Real}
    (; regions, tubes) = data
    (; name, part) = terminal
    metal = Symbol[placed.source.tag
                   for placed in regions if placed.source.material isa CONDUCTOR]
    name in metal && throw(ArgumentError(
        "a terminal is declared in two parts of one stack, whose terminals are $([metal; name]); " *
        "CableData reads the conductor of a terminal from one Terminal"))
    any(
        tube -> tube.material isa CONDUCTOR &&
                nominal(tube.r_ex) >= nominal(last(tubes).r_ex), tubes) &&
        throw(ArgumentError(
            "the terminals :$(last(metal)) and :$name are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
    table = strands(part)
    media = Material{T, :conductor}[strand.material for strand in table]
    T0 = first(media).T0
    all(m -> nominal(m.T0) == nominal(T0), media) || throw(ArgumentError(
        "the materials of the terminal :$name must share one reference temperature"))
    all(m -> nominal(m.mu_r) == nominal(first(media).mu_r), media) ||
        @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another"
    S = cross_section(part, regions)::AbstractShape{T}
    (; R, g, alpha, turns, flux, linkage) = equivalent_circuit(S, table)
    whole = length(table) == 1 && only(table).S == S && isone(nominal(only(table).ℓ))
    region = CablePart(
        name, S, whole ? only(media) : equivalent_material(S, R, g, T0, alpha))
    tube = equivalent_tubular(S)
    push!(regions, region)
    push!(tubes,
        (r_in = r_in(tube), r_ex = r_ex(tube),
            material = equivalent_material(tube, region, g), turns, flux, linkage))
    return data
end

# The components of an enclosure or of a system: placed parts, or the copies of a repeat. The
# data of a component are made once, in its own frame, and each copy of it is placed. A copy
# of a laid repeat follows the helix at the distance of its axis from the center of the lay. A
# component without a conductor is no member: its regions and its members join those of `data`.
function Base.append!(data::CableData, repeat::Repeat{T}) where {T}
    return append!(data, [at => repeat.part for at in placements(repeat).placements])
end
function Base.append!(data::CableData, repeat::Repeat{
        T, <:CircularPattern{T, T, <:Helix}}) where {T}
    return append!(data, [at => repeat.part for at in placements(repeat).placements], repeat.pattern.lay)
end
function Base.append!(data::CableData{T}, components::Union{Tuple, Vector{<:Pair}},
        helix::Union{Nothing, Helix} = nothing) where {T <: Real}
    made = IdDict{Any, CableData{T}}()
    for (at, component) in components
        own = get!(() -> CableData(data.id, component), made, component)
        ℓ = helix === nothing ? one(T) : overlength(helix, distance(at(centroid(own))))
        member = resolve(at, own, ℓ)
        if any(tube -> tube.material isa CONDUCTOR, member.tubes)
            push!(data.members, member)
        else
            append!(data.regions, member.regions)
            append!(data.members, member.members)
        end
    end
    return data
end

# A copy of the data of a component in the frame around it. A copy on a helix has the overlength
# `ℓ`, which multiplies the resistivity of its conductors. The helix lies about another axis
# than theirs and does not turn their current.
function resolve(at::Placement{T}, data::CableData{T}, ℓ::Real) where {T <: Real}
    laid(medium::Material) = medium
    laid(m::CONDUCTOR) = Material(Val(:conductor), ℓ * m.rho, m.eps_r, m.mu_r, m.T0,
        m.alpha, m.rho_thermal, m.theta_max, m.tan_delta, m.sigma_solar)
    return CableData{T}(data.id,
        CablePart{T}[CablePart(placed.source.tag, resolve(at, placed.shape),
                         laid(placed.source.material)) for placed in data.regions],
        [(; tube..., material = laid(tube.material)) for tube in data.tubes],
        CableData{T}[resolve(at, member, ℓ) for member in data.members])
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
