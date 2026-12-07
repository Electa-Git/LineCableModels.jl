"""
$(TYPEDEF)

Hold the equivalent of a cable design that [`make_blueprint`](@ref) computes. It contains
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

The blueprint contains cross-sections, radii, materials and the permeability of each
interval. It contains no `Lay`, `Repeat`, `Offset` or `Packing` of the design.

$(TYPEDFIELDS)
"""
struct CableBlueprint{T <: Real, V <: AbstractVector{<:CablePart}}
    "Name of the cable."
    id::String
    """
    Regions of the equivalent cable in the frame of the cable, from the inside out. Each has
    one material, and a conductor has the name of its terminal. A region has its declared
    cross-section, or its outline where that cross-section is perforated by the parts inside
    it. Together the regions cover the cross-section of the cable.
    """
    regions::V
    "Inner radius of the tube of each conductor \\[m\\]."
    r_in::Vector{T}
    "Outer radius of the tube of each conductor \\[m\\]."
    r_ex::Vector{T}
    "Material of the tube of each conductor."
    material::Vector{Material{T, :conductor}}
    """
    The relative permeability of the dielectric interval of each conductor, corrected for the
    helical path of its current \\[dimensionless\\].
    """
    mu_r_ins::Vector{T}
    "Range of the dielectric layers in the interval of each conductor."
    dielectric_ranges::Vector{UnitRange{Int}}
    "Inner radius of each dielectric layer \\[m\\]."
    dielectric_r_in::Vector{T}
    "Outer radius of each dielectric layer \\[m\\]."
    dielectric_r_ex::Vector{T}
    "Material of each dielectric layer."
    dielectric_material::Vector{Union{Material{T, :insulator}, Material{T, :semicon}}}
    "Range of the conductors of each concentric stack, the cable first."
    stacks::Vector{UnitRange{Int}}
    "Stacks in the interior of each stack."
    members::Vector{Vector{Int}}
    "Axis of each stack in the frame of the cable \\[m\\]."
    positions::Vector{Tuple{T, T}}
    "Range of the interior layers of each stack, from its filler around its members."
    interior_ranges::Vector{UnitRange{Int}}
end

# A blueprint equals another when their fields are equal, and equal blueprints have one hash.
function Base.:(==)(a::CableBlueprint, b::CableBlueprint)
    return all(field -> getfield(a, field) == getfield(b, field),
        fieldnames(CableBlueprint))
end
function Base.hash(blueprint::CableBlueprint, h::UInt)
    return foldl((seed, field) -> hash(getfield(blueprint, field), seed),
        fieldnames(CableBlueprint); init = hash(:CableBlueprint, h))
end

# A blueprint draws its regions as a design does, each through its contour.
function draw(target, blueprint::CableBlueprint)
    return [draw(target, placed) for placed in blueprint.regions]
end

"""
$(TYPEDSIGNATURES)

Reduce a cable design to its [`CableBlueprint`](@ref), in one walk of its resolved parts.
The parts of the design form one stack of conductors about one axis, and the cable lies
about its origin. A component of an [`Enclosure`](@ref) lies about the centroid of its first
conductor. A component without a conductor lies at its placement, and its components and its
regions belong to the stack around it. The copies of a laid repeat follow its helix at the
distance of their axes from its center. The resistivity of their conductors is multiplied by
the overlength of the helix.

Each terminal is represented by one region under its name. The conductive regions of the
terminal carry direct current in parallel, and [`equivalent_rlcg`](@ref) returns their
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
permeability ``\\mu_k`` extends from ``a_k`` to ``b_k``. The current of a laid conductor
makes ``N`` turns per unit length. The interval has

```math
\\mu_{ins} = \\frac{\\sum_k \\mu_k \\log(b_k / a_k)}{\\log(r_d / r_e)}
    \\left[1 + \\frac{2 \\pi^2 N^2 (r_d^2 - r_e^2)}{\\log(r_d / r_e)}\\right],
```

with the last factor evaluated as ``1 + 4 \\pi^2 N^2 r_d r_e \\sinh(u) / u``, where
``u = \\log(r_d / r_e)``, and ``\\sinh(u) / u`` at its limit 1 for ``r_d = r_e``. An
interval without layers has ``\\mu_{ins} = 1``. The permeability of each layer is unchanged.

An enclosure has no equivalent, and its fill is a region as the design places it. The
interior of a stack with members begins with its filler. The filler is one
layer of the fill's material, from the axis to the container of the enclosure. A
container that is not round ends at the outer radius of Ametani's cylinder,
``l / 2\\pi`` for its perimeter ``l``.

The regions of the stack inside the enclosure are regions of the blueprint as the design
places them. So are the regions of a member without a conductor. The filler then has the
composite [`Material`](@ref) of its own material and theirs, each with its fraction of the
area. The annuli between
the enclosure and the first conductor of the stack are the other layers of the interior. A
region inside the first conductor of a stack without members lies in no interval.

# Returns

- A [`CableBlueprint`](@ref) in the number type of the design.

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
- Throws `ArgumentError` when a dielectric layer is declared by an offset directly around a
  filler other than a circle.
"""
function make_blueprint(design::CableDesign{T}) where {T <: Real}
    rows = (placed = design.regions, leaf = Ref(0), regions = CablePart{T}[], r_in = T[],
        r_ex = T[], material = Material{T, :conductor}[], turns = T[],
        dielectric_ranges = UnitRange{Int}[], dielectric_r_in = T[],
        dielectric_r_ex = T[],
        dielectric_material = Union{Material{T, :insulator}, Material{T, :semicon}}[],
        stacks = UnitRange{Int}[1:0], members = Vector{Int}[Int[]],
        positions = Tuple{T, T}[(zero(T), zero(T))],
        interior_ranges = UnitRange{Int}[1:0],
        fillers = Vector{Pair{Union{Material{T, :insulator}, Material{T, :semicon}}, T}}[Pair{
            Union{Material{T, :insulator}, Material{T, :semicon}}, T}[]])
    make_blueprint(rows, (), 1, 1, design.tree.parts)
    if isempty(rows.stacks[1])
        n = length(rows.r_in)
        rows.stacks[1] = (n + 1):n
    end
    (; r_in, r_ex, turns, dielectric_ranges, dielectric_r_in, dielectric_r_ex) = rows
    dielectric_material = rows.dielectric_material
    # The multiplicative identity of a number type need not be of that type.
    mu_r_ins = convert(Vector{T},
        map(eachindex(r_ex)) do i
            span = dielectric_ranges[i]
            isempty(span) && return one(T)
            r_d = dielectric_r_ex[last(span)]
            u = log(r_d / r_ex[i])
            μ = dielectric_material[first(span)].mu_r
            return (μ +
                    sum(
                l -> (dielectric_material[l].mu_r - μ) *
                     log(dielectric_r_ex[l] / dielectric_r_in[l]) / u,
                span[2:end]; init = zero(T))) *
                   (1 +
                    4T(π)^2 * turns[i]^2 * r_d * r_ex[i] *
                    (iszero(nominal(u)) ? one(u) : sinh(u) / u))
        end)
    return CableBlueprint(design.id, rows.regions, r_in, r_ex, rows.material, mu_r_ins,
        dielectric_ranges, dielectric_r_in, dielectric_r_ex, dielectric_material,
        rows.stacks, rows.members, rows.positions, rows.interior_ranges)
end

# The regions and the rows of a blueprint come from one walk of the resolved parts of its
# design. `rows` holds them, and each part adds its own. `frames` lists the placements of
# the components around the part, from the cable inward. They place the part in the cable
# one after the other, as `build` places its regions. `a` is the stack of the part, and
# `owner` the stack that takes the regions of a component without a conductor.
#
# The walk meets the leaves of the resolved parts in the order of `rows.placed`, the placed
# regions of the design. `rows.leaf` counts the leaves that the walk has passed. A region
# that the blueprint keeps takes its cross-section from the next placed region. The design
# resolved that cross-section in the frame of the cable. The walk computes the
# cross-section of a merged region alone.

# The parts of a stack reduce from the inside out. Each takes the part before it, and the
# first an `EmptyBoundary`. Each call below dispatches on a part at run time. Julia does
# not specialize this method on `rows` and `frames`, and it passes them on as it got them.
#
# The terminals of a stack have one name each. A dielectric of some width lies between a
# terminal and the next one. `gap` counts the parts from the terminal `i` to the next one.
function make_blueprint(@nospecialize(rows::NamedTuple),
        @nospecialize(frames::Tuple{Vararg{Placement}}),
        a::Int, owner::Int, parts::AbstractVector{<:AbstractCablePart})
    names = [part.name for part in parts if part isa Terminal]
    twice = findfirst(k -> names[k] in view(names, 1:(k - 1)), eachindex(names))
    twice === nothing || throw(ArgumentError(
        "the terminal :$(names[twice]) is declared in two parts of its stack; " *
        "make_blueprint reads the conductor of a terminal from one Terminal"))
    i = findfirst(part -> part isa Terminal, parts)
    while i !== nothing
        gap = findfirst(part -> part isa Terminal, view(parts, (i + 1):lastindex(parts)))
        gap === nothing && break
        all(isempty, view(parts, (i + 1):(i + gap - 1))) && throw(ArgumentError(
            "the terminals :$(parts[i].name) and :$(parts[i + gap].name) are in contact with no dielectric between them and cannot be two terminals. A dielectric between two terminals is a region of the design between them. Metal of one phase in contact is one terminal."))
        i += gap
    end
    make_blueprint(rows, frames, a, owner, EmptyBoundary(), first(parts))
    for k in 2:lastindex(parts)
        make_blueprint(rows, frames, a, owner, parts[k - 1], parts[k])
    end
    return nothing
end

# A component is a stack about the centroid of its first conductor, and a member of the
# stack `host`. A component without a conductor lies at its placement. Its members and its
# regions are those of `host`.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, host::Int,
        parts::AbstractVector{<:AbstractCablePart})
    T = eltype(rows.r_in)
    l = length(rows.dielectric_r_in)
    push!(rows.stacks, 1:0)
    push!(rows.members, Int[])
    push!(rows.fillers, Pair{Union{Material{T, :insulator}, Material{T, :semicon}}, T}[])
    push!(rows.interior_ranges, (l + 1):l)
    a = length(rows.stacks)
    k = findfirst(part -> part isa Terminal, parts)
    if k === nothing
        push!(rows.positions,
            foldr((at, p) -> at(p), frames; init = (zero(T), zero(T)))::Tuple{T, T})
        make_blueprint(rows, frames, a, host, parts)
        n, l = length(rows.r_in), length(rows.dielectric_r_in)
        rows.stacks[a] = (n + 1):n
        rows.interior_ranges[a] = (l + 1):l
    else
        push!(rows.positions,
            foldr((at, p) -> at(p), frames;
                init = centroid(boundary(parts[k]))::Tuple{T, T})::Tuple{T, T})
        make_blueprint(rows, frames, a, a, parts)
        push!(rows.members[host], a)
    end
    return nothing
end

# A component is the parts of its stack or of its assembly, or one part.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, host::Int,
        stack::Stack)
    return make_blueprint(rows, frames, host, stack.items)
end
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, host::Int,
        assembly::Assembly)
    return make_blueprint(rows, frames, host, assembly.parts)
end
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, host::Int,
        part::AbstractCablePart)
    return make_blueprint(rows, frames, host, AbstractCablePart{eltype(part)}[part])
end

# The conductive regions of a terminal carry direct current in parallel. `strands` lists
# them, and the columns of the next method are vectors of one type each. The cross-section
# of their one region begins at the outline of `inner`, the part before the terminal. The
# walk passes the leaves of the terminal.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int, ::Int,
        inner::Union{EmptyBoundary, AbstractCablePart}, terminal::Terminal)
    T = eltype(rows.r_in)
    strands = make_blueprint(
        NamedTuple[], Placement(zero(T), zero(T)), one(T), zero(T), terminal)
    leaf = rows.leaf
    foreach(placed -> leaf[] += 1, terminal.part)
    # Inference knows the cross-section of a terminal around a `Stack` only as `Any`, since
    # the items of a stack are parts of any kind. A direct call makes Julia compile
    # `make_blueprint` for abstract types. That code calls functions of Base, such as
    # `float`, on numbers of abstract type. A package such as StaticArrays or Makie adds
    # methods to them, and Julia then discards that code and its precompiled copy. Julia
    # infers no call of a function read from a `Ref{Any}`, so it compiles `make_blueprint`
    # at run time for the concrete types alone. `test/workload.jl` fails on a recompiled
    # method of the package.
    return Ref{Any}(make_blueprint)[](rows, frames, a, terminal.name,
        Ref{Any}(make_blueprint)[](boundary(terminal.part), inner),
        [strand.S for strand in strands],
        [strand.material for strand in strands],
        T[strand.ℓ for strand in strands], T[strand.g for strand in strands],
        T[strand.N for strand in strands])
end

# `S` gives the cross-sections of the conductive regions of a terminal and `media` their
# materials. `ℓ` gives their overlengths, `g` their geometric mean radii and `N` their
# turns. One straight region that fills the cross-section `tube` is the conductor itself.
# Any other regions give `tube` the material of their lumped quantities in parallel.
#
# That material has the reference temperature of the regions, which they share. It stands
# for metals of one relative permeability. With several, it keeps their shares of the
# direct current. It leaves out the flux of the current of one metal in another, and the
# exchange of current between them above DC.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int,
        name::Symbol, tube::AbstractPrimitive, S::Vector{<:AbstractShape},
        media::Vector{<:Material}, ℓ::Vector{<:Real}, g::Vector{<:Real}, N::Vector{<:Real})
    length(S) == 1 && only(S) == tube && isone(nominal(only(ℓ))) &&
        return make_blueprint(rows, frames, a, Region(name, tube, only(media)), only(N))
    all(medium -> nominal(medium.T0) == nominal(first(media).T0), media) ||
        throw(ArgumentError(
            "the materials of the terminal :$name must share one reference temperature"))
    all(medium -> nominal(medium.mu_r) == nominal(first(media).mu_r), media) ||
        @warn "the terminal :$name merges metals of different relative permeability into one region; the region keeps their shares of the direct current and leaves out the flux of the current of one metal in another"
    lumped = equivalent_rlcg(tube, S, media, ℓ, g, N)
    return make_blueprint(rows, frames, a,
        Region(name, tube,
            equivalent_material(tube, lumped.R, lumped.g, first(media).T0, lumped.alpha)),
        lumped.N)
end

# A region that the blueprint keeps has the cross-section and the material of the placed
# region `placed` of its design, under the tag `tag`. It declares that cross-section, or its
# outline where the parts inside it perforate the cross-section. The method adds it to
# `regions`, where the type of `placed` is known.
function make_blueprint(regions::Vector{CablePart{T}}, tag::Symbol,
        placed::CablePart{T, <:Region{T}, <:AbstractPrimitive{T}}) where {T <: Real}
    push!(regions,
        CablePart(Region(tag, placed.shape, placed.source.material), placed.shape))
    return regions
end
function make_blueprint(regions::Vector{CablePart{T}}, tag::Symbol,
        placed::CablePart{T, <:Region{T}, <:PerforatedShape{T}}) where {T <: Real}
    push!(regions,
        CablePart(
            Region(tag, boundary(placed.shape)::AbstractPrimitive{T},
                placed.source.material),
            placed.shape))
    return regions
end

# One region with all the metal of a terminal is its conductor, with its own material
# under the name of the terminal. Its cross-section gives the tube of the conductor.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, a::Int, ::Int,
        ::Union{EmptyBoundary, AbstractCablePart}, terminal::Terminal{T, <:CablePart{T}}) where {T <:
                                                                                                 Real}
    (; source, shape) = terminal.part
    make_blueprint(rows.regions, terminal.name, rows.placed[rows.leaf[] += 1])
    return make_blueprint(rows, a, shape, source.material, 0)
end

# The helix of a conductor that one region and its lay declare gives the turns of its
# current at the outer radius of its tube.
function make_blueprint(
        rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        inner::Union{EmptyBoundary, AbstractCablePart},
        terminal::Terminal{T, <:Lay{T, <:CablePart{T}}}) where {T <: Real}
    (; helix, part) = terminal.part
    make_blueprint(rows, frames, a, owner, inner, Terminal(terminal.name, part))
    rows.turns[end] = helix.dir / pitch(helix, rows.r_ex[end])
    return nothing
end

# The region `region` stands for the metal of a terminal, whose current makes `N` turns
# per unit length. It joins the regions of the blueprint at its place in the cable, in the
# number type of the design. Its cross-section gives the tube of the conductor.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int,
        region::Region{T, <:AbstractPrimitive{T}}, N::Real) where {T <: Real}
    shape = foldr(resolve, frames; init = region.primitive)::AbstractShape{T}
    push!(rows.regions, CablePart(Region(region.tag, shape, region.material), shape))
    return make_blueprint(rows, a, region.primitive, region.material, N)
end

# A circle or an annulus of the material `medium` is its own tube. It is the next conductor
# of the stack `a`, whose interior ends where its first conductor begins.
function make_blueprint(rows::NamedTuple, a::Int, tube::Union{Circular, Tubular},
        medium::CONDUCTOR, N::Real)
    push!(rows.r_in, r_in(tube))
    push!(rows.r_ex, r_ex(tube))
    push!(rows.material, convert(Material{eltype(rows.r_in)}, medium))
    push!(rows.turns, N)
    n, l = length(rows.r_in), length(rows.dielectric_r_in)
    push!(rows.dielectric_ranges, (l + 1):l)
    if isempty(rows.stacks[a])
        isempty(rows.interior_ranges[a]) && (rows.interior_ranges[a] = (l + 1):l)
        rows.stacks[a] = n:n
    else
        rows.stacks[a] = first(rows.stacks[a]):n
    end
    return nothing
end

# Any other cross-section `S` takes Ametani's cylinder of its area and its perimeter.
function make_blueprint(
        rows::NamedTuple, a::Int, S::AbstractShape{T}, medium::CONDUCTOR,
        N::Real) where {T}
    r_e = perimeter(boundary(S)) / 2T(π)
    r_i = nominal(r_e^2 - area(S) / π) <= tolerance(r_e)^2 ? zero(r_e) :
          sqrt(r_e^2 - area(S) / π)
    return make_blueprint(rows, a, S, medium, N,
        iszero(nominal(r_i)) ? Circular(r_e) : Tubular(r_i, r_e))
end

# The tube `tube` stands for a conductor of the cross-section `S`. Its material gives it the
# resistance and the geometric mean radius of `S`.
function make_blueprint(
        rows::NamedTuple, a::Int, S::AbstractShape, medium::CONDUCTOR, N::Real,
        tube::Union{Circular, Tubular})
    return make_blueprint(rows, a, tube,
        equivalent_material(tube, medium.rho / area(S), gmr(S, medium.mu_r), medium.T0,
            medium.alpha), N)
end

# A part that an offset declares around another outline than a circle begins where the
# layer before it ends. `before` holds the outer radii of what lies before it in its
# stack. In a stack with a conductor, they are the layers of its last conductor, or
# its conductors. Before the first conductor, they are the layers of the interior. A part
# around a filler other than a circle has none.
function make_blueprint(
        rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        ::Union{EmptyBoundary, AbstractCablePart},
        part::Union{CablePart{T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}},
            Terminal{T, <:CablePart{T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}}}}) where {T <:
                                                                                                 Real}
    tubes = rows.stacks[a]
    span = isempty(tubes) ? rows.interior_ranges[a] : rows.dielectric_ranges[last(tubes)]
    return make_blueprint(rows, frames, a, owner, part,
        isempty(span) ? view(rows.r_ex, tubes) : view(rows.dielectric_r_ex, span))
end

# Such a conductor is the tube of its thickness outside the last of the radii `before`.
# With none before it, it takes Ametani's cylinder of its own cross-section.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, a::Int, ::Int,
        terminal::Terminal{
            T, <:CablePart{T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}}},
        before::AbstractVector{<:Real}) where {T <: Real}
    (; source, shape) = terminal.part
    make_blueprint(rows.regions, terminal.name, rows.placed[rows.leaf[] += 1])
    isempty(before) && return make_blueprint(rows, a, shape, source.material, 0)
    r = last(before)
    return make_blueprint(rows, a, shape, source.material, 0,
        Tubular(r, r + source.primitive.t))
end

# Such a dielectric layer is the annulus of its thickness outside the last of the radii
# `before`. With none before it, it has no radius to begin at.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        placed::CablePart{T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}},
        before::AbstractVector{<:Real}) where {T <: Real}
    region = placed.source
    isempty(before) && throw(ArgumentError(
        "the region :$(region.tag) declares an Offset from the outline of a filler that is not round; " *
        "the coaxial input begins such a layer at the outer radius of a conductor or of a layer around one"))
    make_blueprint(rows.regions, region.tag, rows.placed[rows.leaf[] += 1])
    r = last(before)
    return make_blueprint(
        rows, a, owner, Tubular(r, r + region.primitive.t), region.material)
end

# A dielectric annulus is one region of the blueprint, and one layer.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        ::Union{EmptyBoundary, AbstractCablePart}, placed::CablePart{
            T, <:Region{T}, <:Tubular{T}}) where {T <: Real}
    (; source, shape) = placed
    make_blueprint(rows.regions, source.tag, rows.placed[rows.leaf[] += 1])
    return make_blueprint(rows, a, owner, shape, source.material)
end

# Any other dielectric region lies inside the first conductor or the members of its stack,
# and joins the filler.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, ::Int, owner::Int,
        ::Union{EmptyBoundary, AbstractCablePart}, placed::CablePart)
    (; source, shape) = placed
    make_blueprint(rows.regions, source.tag, rows.placed[rows.leaf[] += 1])
    push!(rows.fillers[owner],
        convert(Material{eltype(rows.r_in)}, source.material) => area(shape)::eltype(rows.r_in))
    return nothing
end

# The regions of a dielectric group tile its container, a circle or an annulus. They are
# one layer, and one region of their composite material by their fractions of the area.
# The walk passes the leaves of the group. Its last leaf is its fill, and the region has
# the container of that fill as the design placed it.
function make_blueprint(rows::NamedTuple, ::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        ::Union{EmptyBoundary, AbstractCablePart},
        group::Group{T,
            <:CablePart{T,
                <:Region{T}, <:PerforatedShape{T, <:Union{Circular{T}, Tubular{T}}}}}) where {T <:
                                                                                              Real}
    container = group.fill.shape.outer
    pieces = CablePart{T}[]
    foreach(placed -> push!(pieces, placed), group)
    A = T[area(placed.shape) for placed in pieces]
    medium = Material(
        Union{Material{T, :insulator}, Material{T, :semicon}}[placed.source.material
                                                              for placed in pieces], A ./
                                                                                     sum(A))
    shape = rows.placed[rows.leaf[] += length(pieces)].shape.outer
    push!(rows.regions, CablePart(Region(group.fill.source.tag, shape, medium), shape))
    return make_blueprint(rows, a, owner,
        Tubular(r_in(container), r_ex(container), container.at), medium)
end

# A dielectric annulus after a conductor of its stack is a layer of the interval of that
# conductor. Before the first conductor and outside the members of the stack, it is a layer
# of the interior. Before the members, or in a stack without a conductor, it joins the
# filler of the stack `owner`.
function make_blueprint(
        rows::NamedTuple, a::Int, owner::Int, layer::Tubular, medium::Material)
    T = eltype(rows.r_in)
    if owner != a || isempty(rows.stacks[a]) && isempty(rows.members[a])
        push!(rows.fillers[owner], convert(Material{T}, medium) => area(layer))
        return nothing
    end
    push!(rows.dielectric_r_in, r_in(layer))
    push!(rows.dielectric_r_ex, r_ex(layer))
    push!(rows.dielectric_material, convert(Material{T}, medium))
    l = length(rows.dielectric_r_in)
    if isempty(rows.stacks[a])
        rows.interior_ranges[a] = (isempty(rows.interior_ranges[a]) ? l :
                                   first(rows.interior_ranges[a])):l
    else
        i = last(rows.stacks[a])
        rows.dielectric_ranges[i] = first(rows.dielectric_ranges[i]):l
    end
    return nothing
end

# Any other part is no layer of a stack.
function make_blueprint(::NamedTuple, ::Tuple{Vararg{Placement}}, ::Int, ::Int,
        ::Union{EmptyBoundary, AbstractCablePart}, part::AbstractCablePart)
    throw(ArgumentError(
        "make_blueprint forms a layer of a stack from a region or from a group in a circle or " *
        "an annulus; a $(nameof(typeof(part))) of the stack is neither"))
end

# The filler of an enclosure ends at the outer radius of the circle that stands for its
# container. A circle or an annulus is its own circle. Any other container takes the outer
# radius of Ametani's cylinder, from its perimeter.
function make_blueprint(
        rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int, owner::Int,
        ::Union{EmptyBoundary, AbstractCablePart}, enclosure::Enclosure{T, <:CablePart{T}}) where {T <:
                                                                                                   Real}
    return make_blueprint(rows, frames, a, owner, enclosure, enclosure.fill.shape.outer)
end
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int,
        owner::Int, enclosure::Enclosure{T, <:CablePart{T}},
        container::AbstractShape) where {T <: Real}
    return make_blueprint(rows, frames, a, owner, enclosure,
        Circular(perimeter(boundary(container)) / 2T(π)))
end

# An enclosure gives its components, then its fill. The fill is a region of the blueprint
# as the design places it: an enclosure has no equivalent. For the coaxial model, the fill
# is the filler of the interior of its stack, from the axis to the circle `container`. The
# regions that joined the filler share its material by their areas. The cross-section of
# the resolved fill is its container without the outlines of its components.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, a::Int,
        owner::Int, enclosure::Enclosure{T, <:CablePart{T}},
        container::Union{Circular{T}, Tubular{T}}) where {T <: Real}
    make_blueprint(rows, frames, a, owner, enclosure.components)
    fill, media = enclosure.fill, rows.fillers[owner]
    make_blueprint(rows.regions, fill.source.tag, rows.placed[rows.leaf[] += 1])
    (owner != a || !isempty(media)) &&
        push!(media, convert(Material{T}, fill.source.material) => area(fill.shape))
    owner == a || return nothing
    push!(rows.dielectric_r_in, zero(T))
    push!(rows.dielectric_r_ex, r_ex(container))
    push!(rows.dielectric_material,
        isempty(media) ? convert(Material{T}, fill.source.material) :
        Material(first.(media), last.(media) ./ sum(last, media)))
    l = length(rows.dielectric_r_in)
    rows.interior_ranges[a] = l:l
    return nothing
end

# Each placed component of an enclosure and each copy of a repeat is a member at its
# placement.
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, ::Int,
        owner::Int, components::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}})
    foreach(
        component -> make_blueprint(
            rows, (frames..., component.first), owner, component.second),
        components)
    return nothing
end
function make_blueprint(rows::NamedTuple, frames::Tuple{Vararg{Placement}}, ::Int,
        owner::Int, repeat::Repeat)
    foreach(at -> make_blueprint(rows, (frames..., at), owner, repeat.part),
        repeat.pattern)
    return nothing
end

# Each copy of a laid repeat is a member at its placement. It follows the helix at the
# distance of its axis from the center of the lay. The overlength of the helix multiplies
# the resistivity of its conductors, in their tubes and in their regions. The helix lies
# about another axis than theirs and does not turn their current.
function make_blueprint(
        rows::NamedTuple, frames::Tuple{Vararg{Placement}}, ::Int, owner::Int,
        lay::Lay{T, <:Repeat{T}}) where {T <: Real}
    repeat = lay.part
    center = foldr((at, p) -> at(p), frames; init = (zero(T), zero(T)))::Tuple{T, T}
    for at in repeat.pattern
        n, a, m = length(rows.material), length(rows.stacks), length(rows.regions)
        make_blueprint(rows, (frames..., at), owner, repeat.part)
        x, y = rows.positions[a + 1]
        ℓ = overlength(lay.helix, hypot(x - center[1], y - center[2]))
        # The conductors of the copy have one region each, in the order of their tubes.
        metal = findall(placed -> placed.source.material isa CONDUCTOR,
            view(rows.regions, (m + 1):length(rows.regions)))
        for (i, k) in zip((n + 1):length(rows.material), metal .+ m)
            (; source, shape) = rows.regions[k]
            tube,
            own = map((
                rows.material[i], source.material::Material{T, :conductor})) do medium
                return Material(Val(:conductor), ℓ * medium.rho, medium.eps_r,
                    medium.mu_r, medium.T0, medium.alpha, medium.rho_thermal,
                    medium.theta_max, medium.tan_delta, medium.sigma_solar)
            end
            rows.material[i] = tube
            rows.regions[k] = CablePart(Region(source.tag, source.primitive, own), shape)
        end
    end
    return nothing
end
