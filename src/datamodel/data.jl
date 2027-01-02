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

The data contain cross-sections, radii and materials. The lay of the regions of the design is
in them as the overlength in the resistivity of the materials and as the turns of the tubes.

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
    Tubes from the inside out, each as `(shape, material, helices)`: its circle or annulus, its
    material, and the helices of its current, each a circle with its turns \\[1/m\\], none for a
    dielectric.
    """
    tubes::Vector{@NamedTuple{shape::Union{Circular{T}, Tubular{T}},
        material::Union{
            Material{T, :conductor}, Material{T, :insulator}, Material{T, :semicon}},
        helices::Vector{Pair{Circular{T}, T}}}}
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
through the contour of its `shape`, and return a vector of the results. A region is drawn as
its `shape`, and an `AbstractShape` as its contour.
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
the centroid of its first conductor, or of its outermost region where its conductors are those
of its members. A part without a conductor is no member: its regions belong to the filler. So do
the regions and the members of a part whose tubes all have the material of the fill. The
overlength of a region on a helix multiplies its resistivity.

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

The current of a laid conductor also has an axial field. Its tube keeps the helices of the
current, from which [`solenoid_correction`](@ref) computes the inductance of that field.

An enclosure is one region, the filler: its container with the outline of each member as a hole. It is
one tube, from the axis to the container. A container that is not round ends at the outer
radius of Ametani's cylinder, ``l / 2\\pi`` for its perimeter ``l``.

The dielectric regions inside an enclosure that belong to no member are a part of the filler. The
filler then has the composite [`Material`](@ref) of its own material and theirs, each with its
fraction of the area. The parts around the enclosure are the tubes after the filler.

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

Return the data of a system. Its members are the cables.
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
    return CableData{T}(id, Solid{T}[], fieldtype(CableData{T}, :tubes)(), CableData{T}[])
end

# Add a cable beside the others. A cable with a conductor, its own or that of a member, is a
# member. A cable without one gives its regions to the data.
function Base.push!(data::CableData{T}, cable::CableData{T}) where {T <: Real}
    if iszero(length(cable))
        append!(data.regions, cable.regions)
    else
        push!(data.members, cable)
    end
    return data
end

# Add what a cable contains, its regions and its members, and not the cable.
function Base.append!(data::CableData{T}, cable::CableData{T}) where {T <: Real}
    append!(data.regions, cable.regions)
    append!(data.members, cable.members)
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
            (shape = tube, material = layer.material, helices = Pair{Circular{T}, T}[])),
        inside.members)
end

# A stranded part outside a terminal is the pieces of one dielectric layer. Its regions tile
# its container, and are one region of their equivalent material.
function CableData(inside::CableData, stranded::Stranded)
    (; fill) = stranded
    return CableData(inside,
        Solid(fill.tag, fill.shape.outer, equivalent_material(regions(stranded))))
end

# The filler is one region, the container with the outline of each member as a hole. Its material is
# the equivalent of the dielectrics in the container that are not part of a member. Its tube is a
# circle with the outer radius of the equivalent tube of the container.
function CableData(inside::CableData{T}, enclosure::Enclosure{T}) where {T <: Real}
    (; fill, parts) = enclosure
    any(tube -> tube.material isa CONDUCTOR, inside.tubes) && throw(ArgumentError(
        "the enclosure :$(fill.tag) lies around a conductor of its own group; CableData places the conductors inside an enclosure as its parts"))
    data = CableData{T}(inside.id)
    for cable in [inside; [CableData(CableData{T}(inside.id), part) for part in parts]]
        # No surface bounds a cable whose tubes all have the material of the fill.
        if all(tube -> tube.material === fill.material, cable.tubes)
            append!(data, cable)
        else
            push!(data, cable)
        end
    end
    push!(data.regions, Solid(fill.tag, fill.shape, fill.material))
    material = equivalent_material(data.regions)
    container = boundary(fill.shape)::AbstractShape{T}
    tube = equivalent_tubular(container)
    holes = AbstractShape{T}[boundary(last(member.regions)) for member in data.members]
    return CableData{T}(data.id,
        Solid{T}[Solid(fill.tag, PerforatedShape{T}(container, holes), material)],
        push!(data.tubes,
            (shape = Circular{T}(r_ex(tube), tube.at), material,
                helices = Pair{Circular{T}, T}[])),
        data.members)
end

# The metals of a conductor become one region of one material, under the assumption that
# they have one relative permeability. With several, the region keeps their shares of the
# direct current. It leaves out the flux of the current of one metal in another, and the
# exchange of current between them above DC. The warning is printed once for each name of a
# terminal, because a study computes the same conductor thousands of times.
function CableData(inside::CableData{T}, terminal::Terminal{T}) where {T <: Real}
    (; name) = terminal
    metal = Symbol[region.tag for region in inside.regions if region.material isa CONDUCTOR]
    name in metal && throw(ArgumentError(
        "a terminal is declared in two parts of one group, whose terminals are $([metal; name]); " *
        "CableData reads the conductor of a terminal from one Terminal"))
    any(
        tube -> tube.material isa CONDUCTOR &&
                nominal(r_ex(tube.shape)) >= nominal(r_ex(last(inside.tubes).shape)),
        inside.tubes) &&
        throw(ArgumentError(
            "the terminals :$(last(metal)) and :$name are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
    table = strands(terminal)
    allequal(nominal(strand.material.electric.T₀) for strand in table) ||
        throw(ArgumentError(
            "the materials of the terminal :$name must share one reference temperature"))
    allequal(nominal(strand.material.electric.μᵣ) for strand in table) ||
        @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another" maxlog=1 _id=Symbol(
            :merged_, name)
    S = cross_section(terminal.part, inside.regions)::AbstractShape{T}
    circuit = equivalent_circuit(S, table)
    region = Solid(name, S, equivalent_material(S, table, circuit))
    tube = equivalent_tubular(S)
    return CableData{T}(inside.id, [inside.regions; region],
        push!(copy(inside.tubes),
            (shape = tube, material = equivalent_material(tube, region, circuit.g),
                helices = circuit.helices)),
        inside.members)
end

"""
$(TYPEDSIGNATURES)

Return `true` when the cable has a conductor of its own, around its members. The conductors of
its members do not count.
"""
hasconductor(data::CableData) = any(tube -> tube.material isa CONDUCTOR, data.tubes)

"""
$(TYPEDSIGNATURES)

Return the data of a cable or a system for the magnetic field. Dielectrics of one relative
permeability are one medium for that field. A member without a conductor of its own, whose
tubes have the permeability of the filler around it, is replaced by its members. The cables of
a system are not replaced.

# Arguments

- `data`: the data of the cable or the system.

# Returns

- A [`CableData`](@ref) with the regions, the tubes and the conductors of `data`, in their order.
"""
function magnetic(data::CableData{T}) where {T <: Real}
    (; id, regions, tubes) = data
    members = CableData{T}[]
    for member in data.members
        cable = magnetic(member)
        passed = !isempty(tubes) && !hasconductor(cable) &&
                 all(
                     tube -> tube.material.electric.μᵣ == first(tubes).material.electric.μᵣ,
                     cable.tubes)
        passed ? append!(members, cable.members) : push!(members, cable)
    end
    return CableData{T}(id, regions, tubes, members)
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
        map(data.tubes) do (; shape, material, helices)
            return eltype(data.tubes)((resolve(at, shape), material,
                Pair{Circular{T}, T}[resolve(at, circle) => N for (circle, N) in helices]))
        end,
        CableData{T}[resolve(at, member) for member in data.members])
end

"""
$(TYPEDSIGNATURES)

Return the matrix ``L`` of the axial fields of the conductors of a cable or a system,
dimensionless. The conductors are the rows, those of the members first. The entry of two
conductors is the linkage of their helices, and their inductance per unit length is
``\\mu_0 \\pi L``.
"""
function solenoid_correction(data::CableData{T}) where {T <: Real}
    helices = [tube.helices for cable in PostOrderDFS(data) if cable isa CableData{T}
               for tube in cable.tubes if tube.material isa CONDUCTOR]
    return T[solenoid_correction(p, q) for p in helices, q in helices]
end
