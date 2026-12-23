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
    regions::Vector{Solid{T}}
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

Base.eltype(::CableData{T}) where {T} = T

function Base.foreach(f, data::CableData)
    foreach(member -> foreach(f, member), data.members)
    return foreach(f, data.regions)
end

"""
    draw(canvas, subject)

Draw the [`regions`](@ref) of a design, a system or the data of a cable on `canvas`, each
through the contour of its `shape`, and return a vector of the results. For a region, the
result is that for its `shape`, and for an `AbstractShape` that for its contour.
"""
function draw(canvas, subject::Union{CableDesign, CableSystem, CableData})
    return [draw(canvas, region) for region in regions(subject)]
end
draw(canvas, region::Solid) = draw(canvas, region.shape)
draw(canvas, shape::AbstractShape) = draw(canvas, Contour(shape))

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
it is a circle, or an annulus that begins where the part inside it ends. Any other outline,
without the outline of the part inside it, is the cross-section itself.

The material of the region is the [`equivalent_material`](@ref) of that cross-section for
those quantities. One conductive region that fills the cross-section is the conductor
itself, with its own material at the resistivity of its overlength. The fill of a stranded
conductor lies inside its region and is no layer.

The tube of the conductor is the [`equivalent_tubular`](@ref) of the region. Its material
gives it the resistance and the geometric mean radius of the region.

A dielectric layer is one region with its own cross-section. A [`Stranded`](@ref) part of
dielectric regions, such as a tape and its fill, is one layer with the cross-section of its
container. Its region has the composite [`Material`](@ref) of the regions of the part, each
with its fraction of the area.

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

- Throws `ArgumentError` when one terminal is declared by two parts of a group.
- Throws `ArgumentError` when two terminals of a group are in contact, with no dielectric
  of some width between them.
- Throws `ArgumentError` when the conductive regions of a terminal have different
  reference temperatures.
- Throws `ArgumentError` when a conductive region belongs to no terminal.
- Throws `ArgumentError` when an enclosure lies around a conductor of its group.
"""
function CableData(design::CableDesign{T}) where {T}
    CableData(CableData{T}(design.id), design.tree)
end

"""
$(TYPEDSIGNATURES)

Return the data of a system. Its members are the cables. A cable without a conductor around
its members gives them to the system.
"""
function CableData(system::CableSystem{T}) where {T <: Real}
    data = CableData{T}(system.id)
    # The data of a design are made once, in its own frame, and each copy of it is placed.
    made = IdDict{CableDesign{T}, CableData{T}}()
    for (at, design) in zip(system.placements, system.designs)
        push!(data, resolve(at, get!(() -> CableData(design), made, design)))
    end
    return data
end

# The data of a cable without a part.
function CableData{T}(id::String) where {T <: Real}
    return CableData{T}(id, Solid{T}[], [], CableData{T}[])
end

# A cable beside the others is a member where it has a conductor. A cable without one gives
# its regions and its members to the data.
function Base.push!(data::CableData{T}, cable::CableData{T}) where {T <: Real}
    if any(tube -> tube.material isa CONDUCTOR, cable.tubes)
        push!(data.members, cable)
    else
        append!(data.regions, cable.regions)
        append!(data.members, cable.members)
    end
    return data
end

"""
    CableData(inside::CableData, part)

Return the data of the cable `inside` with `part` around it. The parts of a [`Group`](@ref)
are added from the inside out. A dielectric region, a [`Stranded`](@ref) part of them or a
[`Terminal`](@ref) adds one region and one tube. The regions and the members of `inside` and
the parts of an [`Enclosure`](@ref) lie in one tube, its filler.
"""
function CableData(inside::CableData{T}, group::Group{T}) where {T <: Real}
    return foldl(CableData, group.parts; init = inside)::CableData{T}
end

function CableData(inside::CableData{T}, layer::Solid{T}) where {T <: Real}
    layer.material isa CONDUCTOR && throw(ArgumentError(
        "the conductive region :$(layer.tag) belongs to no terminal; CableData reads each " *
        "conductor from a Terminal"))
    tube = equivalent_tubular(layer.shape)
    return CableData{T}(inside.id,
        [inside.regions; Solid(layer.tag, layer.shape, layer.material)],
        push!(copy(inside.tubes),
            (r_in = r_in(tube), r_ex = r_ex(tube), material = layer.material,
                turns = zero(T), flux = zero(T), linkage = zero(T))),
        inside.members)
end

# A stranded part outside a terminal is the pieces of one dielectric layer. Its regions tile
# its container, and are one region of their equivalent material.
function CableData(inside::CableData, stranded::Stranded)
    (; fill) = stranded
    return CableData(inside,
        Solid(fill.tag, fill.shape.outer, equivalent_material(regions(stranded))))
end

# The filler reaches from the axis to the circle that stands for the container. Its material
# is that of every dielectric in the container that belongs to no member.
function CableData(inside::CableData{T}, enclosure::Enclosure{T}) where {T <: Real}
    (; fill, parts) = enclosure
    any(tube -> tube.material isa CONDUCTOR, inside.tubes) && throw(ArgumentError(
        "the enclosure :$(fill.tag) lies around a conductor of its own group; CableData places the conductors inside an enclosure as its parts"))
    data = push!(CableData{T}(inside.id), inside)
    foreach(part -> push!(data, CableData(CableData{T}(inside.id), part)), parts)
    push!(data.regions, Solid(fill.tag, fill.shape, fill.material))
    push!(data.tubes,
        (r_in = zero(T),
            r_ex = r_ex(equivalent_tubular(fill.shape.outer::AbstractShape{T})),
            material = equivalent_material(data.regions),
            turns = zero(T), flux = zero(T), linkage = zero(T)))
    return data
end

# The material of the one region of a conductor stands for metals of one relative
# permeability. With several, it keeps their shares of the direct current. It leaves out the
# flux of the current of one metal in another, and the exchange of current between them above
# DC.
function CableData(inside::CableData{T}, terminal::Terminal{T}) where {T <: Real}
    (; name) = terminal
    metal = Symbol[region.tag for region in inside.regions if region.material isa CONDUCTOR]
    name in metal && throw(ArgumentError(
        "a terminal is declared in two parts of one group, whose terminals are $([metal; name]); " *
        "CableData reads the conductor of a terminal from one Terminal"))
    any(
        tube -> tube.material isa CONDUCTOR &&
                nominal(tube.r_ex) >= nominal(last(inside.tubes).r_ex), inside.tubes) &&
        throw(ArgumentError(
            "the terminals :$(last(metal)) and :$name are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
    table = strands(terminal)
    allequal(nominal(strand.material.T0) for strand in table) || throw(ArgumentError(
        "the materials of the terminal :$name must share one reference temperature"))
    allequal(nominal(strand.material.mu_r) for strand in table) ||
        @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another"
    S = cross_section(terminal.part, inside.regions)::AbstractShape{T}
    circuit = equivalent_circuit(S, table)
    region = Solid(name, S, equivalent_material(S, table, circuit))
    tube = equivalent_tubular(S)
    return CableData{T}(inside.id, [inside.regions; region],
        push!(copy(inside.tubes),
            (r_in = r_in(tube), r_ex = r_ex(tube),
                material = equivalent_material(tube, region, circuit.g),
                turns = circuit.turns, flux = circuit.flux, linkage = circuit.linkage)),
        inside.members)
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

# A copy of the data of a cable in the frame around it.
function resolve(at::Placement{T}, data::CableData{T}) where {T <: Real}
    return CableData{T}(data.id,
        Solid{T}[resolve(at, placed) for placed in data.regions],
        copy(data.tubes),
        CableData{T}[resolve(at, member) for member in data.members])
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
