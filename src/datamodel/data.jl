"""
$(TYPEDEF)

Hold the equivalent of a cable design that [`CableData`](@ref) computes. It contains
the regions of the equivalent cable, and the tubes and the layers used by the coaxial
formulations.

Each terminal of the design is represented by one region and one conductor. The region is
the cross-section of the conductor in one material. With that material, the region has the
resistance and the geometric mean radius of the conductive regions of the terminal. The
conductor is an equivalent tube. A circle or an annulus is its own tube, and any other
region is represented by Ametani's cylinder.

The dielectric layers between a conductor and the next one are the layers of its interval,
and each is one region. The conductors lie in concentric stacks, and each stack has its
axis. The interior of a stack with an enclosure contains the stacks of its components. The
fill of the enclosure is a region as the design places it.

The data contain cross-sections, radii, materials and the permeability of each
interval. It contains no `Lay`, `Repeat`, `Offset` or `Packing` of the design.

$(TYPEDFIELDS)
"""
struct CableData{T <: Real}
    "Name of the cable or of the system."
    id::String
    """
    Regions of the equivalent cables, from the inside out. Each has one material, and a
    conductor has the name of its terminal. Together they cover the cross-section.
    """
    regions::Vector{CablePart{T}}
    """
    Conductors, each as `(r_in, r_ex, r_ins_ex, material, mu_r_ins, turns, flux, linkage,
    layers)`: the radii of its tube, the outer radius of its dielectric interval \\[m\\], its
    material, the relative permeability of the interval, the `turns` \\[1/m\\], `flux` \\[m\\] and
    `linkage` of its axial field by [`solenoid_correction`](@ref), and the rows of the interval
    in `layers`.
    """
    conductors::Vector{@NamedTuple{r_in::T, r_ex::T, r_ins_ex::T,
        material::Material{T, :conductor}, mu_r_ins::T, turns::T, flux::T, linkage::T,
        layers::UnitRange{Int}}}
    "Dielectric layers, each as `(r_in, r_ex, material)`, the radii in \\[m\\]."
    layers::Vector{@NamedTuple{r_in::T, r_ex::T,
        material::Union{Material{T, :insulator}, Material{T, :semicon}}}}
    """
    Concentric stacks, the outermost first, each as `(axis, conductors, enclosed, interior,
    members)`: its axis from that of the stack around it \\[m\\], its conductors, those with
    the conductors inside them, the layers inside its first conductor from the filler
    outward, and the stacks in that filler.
    """
    stacks::Vector{@NamedTuple{axis::Tuple{T, T}, conductors::UnitRange{Int},
        enclosed::UnitRange{Int}, interior::UnitRange{Int}, members::Vector{Int}}}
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

# The regions are drawn as those of a design are, each through its contour.
function draw(canvas, data::CableData)
    return [draw(canvas, placed) for placed in data.regions]
end

"""
$(TYPEDSIGNATURES)

Reduce a cable design to its [`CableData`](@ref), in one walk of its resolved parts.
The parts of the design form one stack of conductors about one axis, and the cable lies
about its origin. A component of an [`Enclosure`](@ref) lies about the centroid of its first
conductor. A component without a conductor lies at its placement, and its components and its
regions belong to the stack around it. The copies of a laid repeat follow its helix at the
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

The tube of the conductor follows from the region. A circle or an annulus is its own
tube. Any other region is represented by Ametani's cylinder of its area ``S`` and its
perimeter ``l``:

```math
r_e = \\frac{l}{2\\pi}, \\qquad r_i = \\sqrt{r_e^2 - \\frac{S}{\\pi}}.
```

An inner radius within `tolerance(r_e)` of zero, decided on `nominal`, is zero. The cylinder
has the resistance of the region. Its relative permeability is set so that it has the
geometric mean radius ``g`` of the region, with ``S_0`` its own section:

```math
\\mu = \\frac{\\log r_e - \\log g}{\\log r_e - \\log \\operatorname{gmd}(S_0, S_0)}.
```

A dielectric circle or annulus is one region. So is a group of dielectric regions in a
circle or an annulus, such as a tape and its fill. The region of the group has the composite
[`Material`](@ref) of its regions, each with its fraction of the area. The cross-section of
any other dielectric region is unchanged.

The dielectric regions after a terminal in its stack form the layers of its interval. The
layer of a circle or an annulus has its radii. The cross-section of a region declared by an
offset around an outline other than a circle is unchanged. Its layer is the annulus of its
thickness outside the layer before it. A tube declared by such an offset around a filler
other than a circle is the first conductor of its stack. It is represented by Ametani's
cylinder of its own cross-section.

The interval of a tube extends from ``r_e`` to ``r_d``, and its layer ``k`` of relative
permeability ``\\mu_k`` extends from ``a_k`` to ``b_k``. The interval has

```math
\\mu_{ins} = \\frac{\\sum_k \\mu_k \\log(b_k / a_k)}{\\log(r_d / r_e)}.
```

An interval without layers has ``\\mu_{ins} = 1``. The current of a laid conductor also has an
axial field, described by [`solenoid_correction`](@ref).

An enclosure has no equivalent, and its fill is a region as the design places it. The
interior of a stack with members begins with its filler. The filler is one
layer of the fill's material, from the axis to the container of the enclosure. A
container that is not round ends at the outer radius of Ametani's cylinder,
``l / 2\\pi`` for its perimeter ``l``.

The regions of the stack inside the enclosure are regions of the data as the design
places them. So are the regions of a member without a conductor. The filler then has the
composite [`Material`](@ref) of its own material and theirs, each with its fraction of the
area. The annuli between
the enclosure and the first conductor of the stack are the other layers of the interior. A
region inside the first conductor of a stack without members lies in no interval.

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
function CableData(design::CableDesign{T}) where {T <: Real}
    return CableData(design.id, design,
        Pair{Union{Material{T, :insulator}, Material{T, :semicon}}, T}[])
end

# Without a part, the data have one stack about `axis`, without conductors.
function CableData{T}(id::String, axis = (zero(T), zero(T))) where {T <: Real}
    data = CableData{T}(id, map(S -> S(), Base.tail(fieldtypes(CableData{T})))...)
    push!(data.stacks, (; axis, conductors = 1:0, enclosed = 1:0, interior = 1:0,
        members = Int[]))
    return data
end

"""
$(TYPEDSIGNATURES)

Return the data of a system. The system is a stack without a conductor, and its cables are
the members. A cable without a conductor around its members gives them to the system.
"""
function CableData(system::CableSystem{T}) where {T <: Real}
    return append!(CableData{T}(system.id), map(=>, system.placements, system.designs),
        Pair{Union{Material{T, :insulator}, Material{T, :semicon}}, T}[])
end

# The component of an enclosure or of a system is a design about its origin, a stack, an
# assembly or one part.
function CableData(::String, design::CableDesign{T}, filler::Vector) where {T <: Real}
    return CableData(design.id, design.tree.parts, filler, (zero(T), zero(T)))
end
CableData(id::String, stack::Stack, filler::Vector) = CableData(id, stack.items, filler)
function CableData(id::String, assembly::Assembly, filler::Vector)
    return CableData(id, assembly.parts, filler)
end
function CableData(id::String, part::AbstractCablePart{T}, filler::Vector) where {T <: Real}
    return CableData(id, AbstractCablePart{T}[part], filler)
end

# The data of a stack about `axis`, by default the centroid of its first conductor. Its parts
# up to its last enclosure are its interior, and each part after it is one region and one
# tube around those before it. The dielectrics of a stack without a conductor join `filler`,
# each with its area, since they lie in the filler of the stack around it.
#
# The terminals of a stack have one name each. A dielectric of some width lies between a
# terminal and the next one. `gap` counts the parts from the terminal `i` to the next one.
function CableData(id::String, parts::AbstractVector{AbstractCablePart{T}}, filler::Vector,
        axis::Union{Nothing, Tuple{T, T}} = nothing) where {T <: Real}
    names = [part.name for part in parts if part isa Terminal]
    twice = findfirst(k -> names[k] in view(names, 1:(k - 1)), eachindex(names))
    twice === nothing || throw(ArgumentError(
        "the terminal :$(names[twice]) is declared in two parts of its stack; " *
        "CableData reads the conductor of a terminal from one Terminal"))
    i = findfirst(part -> part isa Terminal, parts)
    first_conductor = something(i, lastindex(parts) + 1)
    while i !== nothing
        gap = findfirst(part -> part isa Terminal, view(parts, (i + 1):lastindex(parts)))
        gap === nothing && break
        all(isempty, view(parts, (i + 1):(i + gap - 1))) && throw(ArgumentError(
            "the terminals :$(parts[i].name) and :$(parts[i + gap].name) are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
        i += gap
    end
    if axis === nothing
        axis = first_conductor > lastindex(parts) ? (zero(T), zero(T)) :
               centroid(boundary(parts[first_conductor]))::Tuple{T, T}
    end
    data = CableData{T}(id, axis)
    (; regions, conductors, layers, stacks) = data
    own = empty(filler)
    enclosure = findlast(part -> part isa Enclosure, view(parts, 1:(first_conductor - 1)))
    inside = something(enclosure, first_conductor - 1)
    for (k, part) in enumerate(parts)
        if k > inside
            # The type of a part is known at run time alone, and so is that of its region.
            Ref{Any}(push!)[](data, part)
        elseif part isa Enclosure
            # The fill is the region that the design resolved: its container without the
            # outlines of its components.
            (; components, fill) = part
            Ref{Any}(append!)[](data, components, own)
            push!(regions, Ref{Any}(CablePart)[](fill)::CablePart{T})
        else
            push!(regions, Ref{Any}(CablePart)[](part)::CablePart{T})
        end
        if k < first_conductor
            region = last(regions)
            push!(own, region.source.material => Ref{Any}(area)[](region.shape)::T)
        end
        if k == enclosure
            # The filler is one layer, from the axis to the circle that stands for the
            # container.
            container = Ref{Any}(equivalent_tubular)[](part.fill.shape.outer)
            push!(layers,
                (r_in = zero(T),
                    r_ex = r_ex(container::Union{Circular{T}, Tubular{T}}),
                    material = length(own) == 1 ? first(only(own)) :
                               equivalent_material(first.(own), last.(own) ./
                                                                sum(last, own))))
            stacks[1] = (; stacks[1]..., interior = length(layers):length(layers))
        end
        if k == inside
            n = length(conductors)
            stacks[1] = (; stacks[1]..., conductors = (n + 1):n, enclosed = 1:n)
        end
    end
    first_conductor > lastindex(parts) && append!(filler, own)
    return data
end

# The components of an enclosure or of a system: placed parts, or the copies of a repeat. The
# data of a component are made once, in its own frame, and each copy of it is placed. Its
# dielectrics join `filler` when it has no conductor. A copy of a laid repeat follows the
# helix at the distance of its axis from the center of the lay.
function Base.append!(data::CableData, lay::Lay, filler::Vector)
    return append!(data, lay.part, filler, lay.helix)
end
function Base.append!(data::CableData, repeat::Repeat, filler::Vector,
        helix::Union{Nothing, Helix} = nothing)
    return append!(data, [at => repeat.part for at in repeat.pattern], filler, helix)
end
function Base.append!(data::CableData{T}, components::Union{Tuple, Vector{<:Pair}},
        filler::Vector, helix::Union{Nothing, Helix} = nothing) where {T <: Real}
    made = IdDict{Any, Tuple{CableData{T}, typeof(filler)}}()
    for (at, component) in components
        if !haskey(made, component)
            own = empty(filler)
            made[component] = (
                Ref{Any}(CableData)[](data.id, component, own)::CableData{T}, own)
        end
        member, own = made[component]
        ℓ = helix === nothing ? one(T) :
            overlength(helix, distance(at(first(member.stacks).axis)))
        append!(data, resolve(at, member, ℓ))
        append!(filler, own)
    end
    return data
end

# A copy of the data of a component in the frame around it. Its regions and its axis move,
# and the stacks inside it keep their axes from its own. A copy on a helix has the overlength
# `ℓ`, which multiplies the resistivity of its conductors. The helix lies about another axis
# than theirs and does not turn their current.
function resolve(at::Placement{T}, data::CableData{T}, ℓ::Real) where {T <: Real}
    (; id, regions, conductors, layers, stacks) = data
    placed = copy(stacks)
    placed[1] = (; stacks[1]..., axis = at(stacks[1].axis))
    if isempty(stacks[1].conductors)
        for m in stacks[1].members
            placed[m] = (; stacks[m]..., axis = at(stacks[m].axis))
        end
    end
    laid(medium::Material) = medium
    laid(m::CONDUCTOR) = Material(Val(:conductor), ℓ * m.rho, m.eps_r, m.mu_r, m.T0,
        m.alpha, m.rho_thermal, m.theta_max, m.tan_delta, m.sigma_solar)
    return CableData{T}(id,
        CablePart{T}[Ref{Any}(CablePart)[](region.source.tag, resolve(at, region.shape),
                         laid(region.source.material)) for region in regions],
        [(; row..., material = laid(row.material)) for row in conductors], layers, placed)
end

# The data of a component in the filler of the outermost stack of `host`, its rows after those
# of `host`. Its outermost stack is a member there. A stack without a conductor is none: its
# members are members there, and its own layers belong to the filler around it.
function Base.append!(host::CableData{T}, member::CableData{T}) where {T <: Real}
    n, l, a = length(host.conductors), length(host.layers), length(host.stacks)
    root, axis = first(member.stacks), first(host.stacks).axis
    bare = isempty(root.conductors)
    bare && (a -= 1)
    append!(host.regions, member.regions)
    for row in member.conductors
        push!(host.conductors, (; row..., layers = row.layers .+ l))
    end
    append!(host.layers,
        bare && !isempty(root.interior) ?
        view(member.layers, 1:(first(root.interior) - 1)) : member.layers)
    for (k, row) in enumerate(member.stacks)
        bare && k == 1 && continue
        outer = k == 1 || (bare && k in root.members)
        push!(host.stacks,
            (axis = outer ? row.axis .- axis : row.axis,
                conductors = row.conductors .+ n, enclosed = row.enclosed .+ n,
                interior = row.interior .+ l, members = row.members .+ a))
    end
    append!(first(host.stacks).members, bare ? root.members .+ a : [a + 1])
    return host
end

# The outline of a stack in `data`: the outside of its last tube, if it has one.
function boundary(data::CableData)
    (; conductors, layers, stacks) = data
    (; axis, interior) = first(stacks)
    isempty(first(stacks).conductors) ||
        return Circular(last(conductors).r_ins_ex, Placement(axis...))
    return isempty(interior) ? EmptyBoundary() :
           Circular(last(layers).r_ex, Placement(axis...))
end

# A dielectric part of a stack around the parts in `data`: its region, and the layer of its
# tube. The layer belongs to the interval of the last conductor, or to the interior of the
# stack before its first conductor.
function Base.push!(data::CableData{T}, part::AbstractCablePart{T}) where {T <: Real}
    (; regions, conductors, layers, stacks) = data
    stack = first(stacks)
    region = CablePart(part)
    tube = equivalent_tubular(part, boundary(data))
    push!(regions, region)
    tube === nothing && return data
    push!(layers,
        (r_in = r_in(tube), r_ex = r_ex(tube), material = region.source.material))
    k = lastindex(layers)
    if isempty(stack.conductors)
        stacks[1] = (; stack...,
            interior = (isempty(stack.interior) ? k : first(stack.interior)):k)
        return data
    end
    row = last(conductors)
    span = first(row.layers):k
    r_e, r_d = row.r_ex, r_ex(tube)
    u = log(r_d / r_e)
    μ = layers[first(span)].material.mu_r
    mean = μ + sum(
        l -> (layers[l].material.mu_r - μ) * log(layers[l].r_ex / layers[l].r_in) / u,
        span[2:end]; init = zero(T))
    conductors[end] = (; row..., r_ins_ex = r_d,
        mu_r_ins = mean, layers = span)
    return data
end

# A terminal of a stack around the parts in `data`: its one region and its conductor. One
# region with all the metal of a terminal, laid or not, is its cross-section. Any other
# terminal has its outline as the cross-section, from the part inside it. One straight region
# that fills the cross-section is the conductor itself, with its own material. Any other
# regions give the cross-section the material of their circuit quantities in parallel.
#
# That material has the reference temperature of the regions, which they share. It stands
# for metals of one relative permeability. With several, it keeps their shares of the
# direct current. It leaves out the flux of the current of one metal in another, and the
# exchange of current between them above DC.
function Base.push!(data::CableData{T}, terminal::Terminal{T}) where {T <: Real}
    (; regions, conductors, layers, stacks) = data
    (; name, part) = terminal
    table = strands(part)
    media = Material{T, :conductor}[strand.material for strand in table]
    # Inference knows the cross-section of a terminal around a `Stack` only as `Any`, since
    # the items of a stack are parts of any kind. A direct call makes Julia compile its
    # method for abstract types. That code calls functions of Base, such as `float`, on
    # numbers of abstract type. A package such as StaticArrays or Makie adds methods to them,
    # and Julia then discards that code and its precompiled copy. Julia infers no call of a
    # function read from a `Ref{Any}`, so it compiles the method at run time for the concrete
    # types alone. `test/workload.jl` fails on a recompiled method of the package.
    placed = part isa Lay ? part.part : part
    S = if placed isa CablePart
        placed.shape
    elseif isempty(regions)
        Ref{Any}(boundary)[](part)
    else
        Ref{Any}(Tubular)[](
            Ref{Any}(boundary)[](last(regions)), Ref{Any}(boundary)[](part))
    end::AbstractShape{T}
    if length(table) == 1 && Ref{Any}(==)[](only(table).S, S)::Bool &&
       isone(nominal(only(table).ℓ::T))
        medium, g = only(media), only(table).g::T
        axial = Ref{Any}(solenoid_correction)[](
            S, T[1], T[only(table).N::T], [S])::@NamedTuple{turns::T, flux::T, linkage::T}
    else
        all(m -> nominal(m.T0) == nominal(first(media).T0), media) || throw(ArgumentError(
            "the materials of the terminal :$name must share one reference temperature"))
        all(m -> nominal(m.mu_r) == nominal(first(media).mu_r), media) ||
            @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another"
        circuit = Ref{Any}(equivalent_circuit)[](S, [strand.S for strand in table], media,
            T[strand.ℓ for strand in table], T[strand.g for strand in table],
            T[strand.N for strand in table])::@NamedTuple{
            R::T, g::T, alpha::T, turns::T, flux::T, linkage::T}
        medium = Ref{Any}(equivalent_material)[](S, circuit.R, circuit.g, first(media).T0,
            circuit.alpha)::Material{T, :conductor}
        g = circuit.g
        axial = (; circuit.turns, circuit.flux, circuit.linkage)
    end
    region = Ref{Any}(CablePart)[](name, S, medium)::CablePart{T}
    # An offset around an outline other than a circle is the annulus of its thickness
    # around the last tube.
    stack, around = first(stacks), boundary(data)
    tube = if around isa Circular &&
              placed isa CablePart{
        T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}}
        equivalent_tubular(placed, around)
    else
        Ref{Any}(equivalent_tubular)[](S)
    end::Union{Circular{T}, Tubular{T}}
    push!(regions, region)
    k = lastindex(layers) + 1
    push!(conductors,
        (r_in = r_in(tube), r_ex = r_ex(tube), r_ins_ex = r_ex(tube),
            material = Ref{Any}(equivalent_material)[](tube, region, g)::Material{
                T, :conductor},
            mu_r_ins = one(T), axial..., layers = k:(k - 1)))
    n = lastindex(conductors)
    stacks[1] = (; stack..., enclosed = 1:n,
        conductors = (isempty(stack.conductors) ? n : first(stack.conductors)):n)
    return data
end

# The numbers of the data under `f`, such as a conversion to another number type.
function Base.map(f, data::CableData)
    T = typeof(f(first(data.stacks).axis[1]))
    return CableData{T}(data.id, [map(f, placed) for placed in data.regions],
        [(r_in = f(row.r_in), r_ex = f(row.r_ex), r_ins_ex = f(row.r_ins_ex),
             material = map(f, row.material), mu_r_ins = f(row.mu_r_ins), turns = f(row.turns),
             flux = f(row.flux), linkage = f(row.linkage),
             layers = row.layers) for row in data.conductors],
        [(r_in = f(row.r_in), r_ex = f(row.r_ex), material = map(f, row.material))
         for row in data.layers],
        [(; row..., axis = map(f, row.axis)) for row in data.stacks])
end
