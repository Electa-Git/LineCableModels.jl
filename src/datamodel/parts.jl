"""
$(TYPEDEF)

Supertype of the parts of a cable, in the number type `T`. A [`Solid`](@ref) is one piece. A
[`Group`](@ref) is parts around one another. In a [`Stranded`](@ref) part, pieces lie side by
side and act as one, and in an [`Enclosure`](@ref) each acts on its own. A
[`Terminal`](@ref) assigns the metal of a part to one conductor.
"""
abstract type AbstractCablePart{T <: Real} end

Base.eltype(::AbstractCablePart{T}) where {T} = T

# A part in the number type `T`: itself, or its numbers converted.
function Base.convert(::Type{AbstractCablePart{T}}, part::AbstractCablePart{T}) where {T <:
                                                                                       Real}
    part
end
function Base.convert(::Type{AbstractCablePart{T}}, part::AbstractCablePart) where {T <:
                                                                                    Real}
    return map(Base.Fix1(convert, T), part)
end

"Type of a material of the class `:conductor`, in any number type."
const CONDUCTOR = Material{<:Real, :conductor}

"""
$(TYPEDEF)

Represent one solid piece of a cable, a region: one cross-section of one material. The
cross-section is the actual one, in the frame in which the region lies. A region follows the
cable straight, or on one helix or more: the wire of a stranded core that is laid with other
cores follows a helix about the axis of its core and one about the axis of the cable. Its
overlength ``ℓ`` is the length of its path per unit length of the cable. A straight region
has ``ℓ = 1`` and no helix.

$(TYPEDFIELDS)
"""
struct Solid{T <: Real, S <: AbstractShape{T}, M <: Material{T}} <: AbstractCablePart{T}
    "Name of the region within the cable."
    tag::Symbol
    "Cross-section, in the frame of the part, the cable or the system in which the region lies."
    shape::S
    "Material of the region. Whether the region conducts depends on its class."
    material::M
    "Overlength \\[dimensionless\\]."
    ℓ::T
    """
    Helices that the region follows, each as `axis => N`: the point of its axis \\[m\\], in the
    frame of `shape`, and its turns per unit length \\[1/m\\], positive for a right-hand helix.
    """
    helices::Vector{Pair{Complex{T}, T}}
    function Solid{T}(
            tag::Symbol, shape::S, material::M, ℓ, helices) where {
            T <: Real, S, M}
        return new{T, S, M}(tag, shape, material, ℓ, helices)
    end
end

"""
$(TYPEDSIGNATURES)

Return the region `tag` of the cross-section `shape` and of `material`, with the overlength
`ℓ`. With `N`, it makes `N` turns per unit length \\[1/m\\] about the axis of its frame. With
`helices`, it follows each of them, given as `axis => N`. A helix of no turns is a straight
path, and is left out. The numbers are brought to the type they promote to.

# Errors

- Throws `DomainError` when `ℓ` is below one or not finite, or the turns of a helix are not
  finite.
"""
function Solid(tag::Symbol, shape::AbstractShape, material::Material, ℓ::Real,
        helices::AbstractVector{Pair{O, R}}) where {O <: Number, R <: Real}
    T = promote_type(eltype(shape), eltype(material), typeof(ℓ), real(O), R)
    isfinite(ℓ) && ℓ >= one(ℓ) ||
        throw(DomainError(ℓ, "Solid.ℓ must be at least one and finite"))
    all(isfinite ∘ last, helices) || throw(DomainError(
        last.(helices), "the turns of Solid.helices must be finite"))
    return Solid{T}(tag,
        shape isa AbstractShape{T} ? shape : map(Base.Fix1(convert, T), shape),
        convert(Material{T}, material), ℓ, filter(!iszero ∘ last, helices))
end
function Solid(tag::Symbol, shape::AbstractShape, material::Material,
        ℓ::Real = true, N::Real = false)
    return Solid(tag, shape, material, ℓ, [0 => N])
end

"""
$(TYPEDEF)

Represent parts that lie around one another, from the inside out, with no filler between
them, such as an insulated core or the whole cable. Each part of a group is one tube of the
coaxial model.

$(TYPEDFIELDS)
"""
struct Group{T <: Real} <: AbstractCablePart{T}
    "Parts from the inside out."
    parts::Vector{AbstractCablePart{T}}
    Group{T}(parts::AbstractVector) where {T <: Real} = new{T}(parts)
end

"""
$(TYPEDSIGNATURES)

Return the group of `parts`, from the inside out. A group among them gives its parts to the
whole in their order. The parts are brought to the number type they promote to.

# Errors

- Throws `ArgumentError` when `parts` is empty.
- Throws `DomainError` when the part inside an annulus reaches beyond its bore.
"""
function Group(parts::Vararg{AbstractCablePart, N}) where {N}
    isempty(parts) && throw(ArgumentError("Group.parts must hold at least one part"))
    T = promote_type(map(eltype, parts)...)
    flat = AbstractCablePart{T}[]
    for given in parts
        part = convert(AbstractCablePart{T}, given)::AbstractCablePart{T}
        part isa Group ? append!(flat, part.parts) : push!(flat, part)
    end
    for k in 2:length(flat)
        validate(flat[k], boundary(flat[k - 1]))
    end
    return Group{T}(flat)
end

# A part of a group lies around the outline `inner` of the part inside it. The bore of an
# annulus has the center of the annulus, so that outline lies within the bore. Any other
# cross-section has the outline inside it as a hole, wherever that outline lies.
function validate(annulus::Tubular, inner::AbstractShape)
    inner ⊆ Circular(annulus.ri, annulus.at) || throw(DomainError(annulus.at,
        "an annulus of a group lies around the part inside it: that part reaches beyond " *
        "the bore of radius $(annulus.ri) m about the center of the annulus"))
    return annulus
end
validate(shape::PerforatedShape, inner::AbstractShape) = validate(shape.outer, inner)
validate(shape::AbstractShape, ::AbstractShape) = shape
validate(part::Solid, inner::AbstractShape) = validate(part.shape, inner)
validate(group::Group, inner::AbstractShape) = validate(first(group.parts), inner)

"""
$(TYPEDEF)

Represent the parts of one conductor. The conductive regions of `part` are connected and
form the conductor of the terminal `name`.

$(TYPEDFIELDS)
"""
struct Terminal{T <: Real, P <: AbstractCablePart{T}} <: AbstractCablePart{T}
    "Name that identifies the terminal within its cable."
    name::Symbol
    "Part whose conductive regions belong to the terminal."
    part::P
    function Terminal{T}(name::Symbol, part::P) where {T <: Real, P}
        return new{T, P}(name, part)
    end
end

"""
$(TYPEDSIGNATURES)

Return the terminal `name` of the conductor `part`.

# Errors

- Throws `ArgumentError` when `part` contains no conductive region.
- Throws `ArgumentError` when `part` is a group with a dielectric part. A dielectric layer
  stands beside the terminal in the group of the cable.
"""
function Terminal(name::Symbol, part::AbstractCablePart{T}) where {T}
    # A group of one part is that part: one conductor has one tree, with or without the group.
    part isa Group && length(part.parts) == 1 && return Terminal(name, only(part.parts))
    any(region -> region.material isa CONDUCTOR, regions(part)) || throw(ArgumentError(
        "the terminal :$name does not contain a conductive region"))
    return Terminal{T}(name, validate(part, name))
end

# The group of a terminal is the layers of its conductor. Each of them conducts, and none is
# a terminal of its own.
function validate(group::Group, name::Symbol)
    for part in group.parts
        validate(part, name)
        any(region -> region.material isa CONDUCTOR, regions(part)) || throw(ArgumentError(
            "the terminal :$name contains a dielectric part of its group; a Terminal is " *
            "the parts of one conductor, and a dielectric layer stands beside it in the " *
            "group of the cable"))
    end
    return group
end
function validate(terminal::Terminal, name::Symbol)
    throw(ArgumentError(
        "the terminal :$name contains the terminal :$(terminal.name); a Terminal is the " *
        "parts of one conductor"))
end
validate(part::Solid, ::Symbol) = part
validate(terminal::Terminal, inner::AbstractShape) = validate(terminal.part, inner)

"""
$(TYPEDEF)

Represent parts of one kind that lie side by side in a filler and act as one: the wires of
one conductor, the segments of a Milliken core, the strips of a tape, or the pieces of one
dielectric layer. One material stands for them. The filler is the region `fill`: its
cross-section is the container with the outline of each part as a hole. The
[`Terminal`](@ref) of a conductor stands around its strands, and a stranded part contains no
terminal.

$(TYPEDFIELDS)
"""
struct Stranded{T <: Real} <: AbstractCablePart{T}
    "Region of the filler. Its cross-section is the container, perforated by the parts."
    fill::Solid{T}
    "Parts inside the container."
    parts::Vector{AbstractCablePart{T}}
    function Stranded{T}(fill::Solid{T}, parts::AbstractVector) where {T <: Real}
        new{T}(fill, parts)
    end
end

"""
$(TYPEDEF)

Represent cables that lie side by side in a filler, each on its own: the cores of a cable
under a common covering, the cables of a pipe or of a duct. It is the space inside the
covering, without the covering. The filler is the region `fill`: its cross-section is the
container with the outline of each part as a hole. Each part has its own conductors and its
own layers, and no material stands for them together.

$(TYPEDFIELDS)
"""
struct Enclosure{T <: Real} <: AbstractCablePart{T}
    "Region of the filler. Its cross-section is the container, perforated by the parts."
    fill::Solid{T}
    "Parts inside the container."
    parts::Vector{AbstractCablePart{T}}
    function Enclosure{T}(fill::Solid{T}, parts::AbstractVector) where {T <: Real}
        return new{T}(fill, parts)
    end
end

"""
$(TYPEDSIGNATURES)

Return the stranded part, or the enclosure, of `parts` in the filler `tag` of `material`,
whose cross-section is `container` without the parts. The numbers are brought to the type
they promote to.

# Errors

- Throws `DomainError` when a region of `parts` does not lie within `container`.
- Throws `DomainError` when two parts overlap.
- Throws `ArgumentError` when a part of a stranded part contains a terminal.
"""
function (::Type{P})(tag::Symbol, container::AbstractShape, material::Material,
        parts::AbstractVector{<:AbstractCablePart}) where {P <: Union{Stranded, Enclosure}}
    T = promote_type(eltype(container), eltype(material))
    for part in parts
        T = promote_type(T, eltype(part))
    end
    # The number type of a vector of parts is known when the part is built, not when its
    # caller is compiled. A direct call makes Julia compile the part for an unknown number
    # type. That code calls functions of Base, such as `zero` and `convert`, on that type. A
    # package such as StaticArrays or IntervalArithmetic adds methods to them, and Julia then
    # discards that code and its precompiled copy. Julia infers no call of a function read
    # from a `Ref{Any}`, so it compiles the part at run time for its number type alone.
    # `test/workload.jl` fails on a recompiled method of the package.
    return Ref{Any}(P{T})[](tag, container, material, parts)::P{T}
end
function (::Type{P})(tag::Symbol, container::AbstractShape, material::Material,
        parts::AbstractVector{<:AbstractCablePart}) where {
        T <: Real, P <: Union{Stranded{T}, Enclosure{T}}}
    inside = AbstractCablePart{T}[convert(AbstractCablePart{T}, part) for part in parts]
    P <: Stranded && foreach(part -> validate(Stranded, part, tag), inside)
    C = container isa AbstractShape{T} ? container : map(Base.Fix1(convert, T), container)
    # Inference knows the outline of each region only as an `AbstractShape{T}`, and
    # `issubset` and `isdisjoint` are called through a `Ref{Any}` for the reason given above.
    foreach(inside) do part
        foreach(part) do region
            Ref{Any}(issubset)[](region.shape, C)::Bool || throw(DomainError(
                far(region.shape), "a region inside :$tag must lie within its container"))
        end
    end
    holes = AbstractShape{T}[boundary(part) for part in inside]
    for j in eachindex(inside), k in (j + 1):lastindex(inside)

        Ref{Any}(isdisjoint)[](holes[j], holes[k])::Bool ||
            throw(DomainError(holes[k], "a part inside :$tag must not overlap another part"))
    end
    fill = Solid(tag, PerforatedShape(C, holes), convert(Material{T}, material))
    return P(fill, inside)
end

# The strands are the parts of one conductor or of one dielectric layer. They do not contain a
# terminal, or an enclosure, whose parts are cables.
validate(::Type{Stranded}, part::Union{Solid, Stranded}, ::Symbol) = part
function validate(::Type{Stranded}, group::Group, tag::Symbol)
    foreach(part -> validate(Stranded, part, tag), group.parts)
    return group
end
function validate(::Type{Stranded}, terminal::Terminal, tag::Symbol)
    throw(ArgumentError(
        "the stranded part :$tag contains the terminal :$(terminal.name); a Stranded is the " *
        "parts of one conductor or of one dielectric layer, and the Terminal of a conductor " *
        "stands around its strands. Cables side by side in a filler are an Enclosure"))
end
function validate(::Type{Stranded}, enclosure::Enclosure, tag::Symbol)
    throw(ArgumentError(
        "the stranded part :$tag contains the enclosure :$(enclosure.fill.tag); a Stranded " *
        "is the parts of one conductor or of one dielectric layer"))
end

function validate(x::Union{Stranded, Enclosure}, name::Symbol)
    foreach(part -> validate(part, name), x.parts)
    return x
end
validate(x::Union{Stranded, Enclosure}, inner::AbstractShape) = validate(x.fill, inner)

"""
$(TYPEDSIGNATURES)

Return the part `part` at the placement `at`. The cross-section of each of its regions is
placed, and the axis of each helix with it. The region keeps its tag, material, overlength
and turns.
"""
function resolve(at::Placement{S}, part::Solid{T}) where {S, T}
    R = promote_type(S, T)
    shape = resolve(at, part.shape)::AbstractShape{R}
    return Solid{R}(part.tag, shape, convert(Material{R}, part.material), part.ℓ,
        Pair{Complex{R}, R}[at(axis) => N for (axis, N) in part.helices])
end
# A checked part at another place is a checked part, and is stored as it is.
function resolve(at::Placement{S}, group::Group{T}) where {S, T}
    return Group{promote_type(S, T)}([resolve(at, part) for part in group.parts])
end
function resolve(at::Placement{S}, terminal::Terminal{T}) where {S, T}
    return Terminal{promote_type(S, T)}(terminal.name, resolve(at, terminal.part))
end
function resolve(at::Placement, x::Union{Stranded, Enclosure})
    fill = resolve(at, x.fill)
    T = eltype(fill)
    parts = AbstractCablePart{T}[convert(AbstractCablePart{T}, resolve(at, part))
                                 for part in x.parts]
    return x isa Stranded ? Stranded{T}(fill, parts) : Enclosure{T}(fill, parts)
end

"""
$(TYPEDSIGNATURES)

Return the layer of thickness `t` \\[m\\] around the part `inner`: the [`offset`](@ref) of
its outline.
"""
function offset(inner::AbstractCablePart{T}, t::Real) where {T}
    return offset(boundary(inner), t)::AbstractShape{promote_type(T, Float64, typeof(t))}
end

"""
$(TYPEDSIGNATURES)

Return the copies of `part` at the places of `pattern`, in their order, each the part that
[`resolve`](@ref) gives at its place. The regions of a bare strand are copied as one member.
A rectangular region on a circle is bent, as its cross-section is.
"""
function Base.repeat(part::Solid, pattern::AbstractLayoutPattern)
    T = promote_type(eltype(part), eltype(pattern))
    member = convert(AbstractCablePart{T}, part)::Solid{T}
    course = map(Base.Fix1(convert, T), pattern)
    return [Solid(member.tag, shape, member.material, member.ℓ,
                Pair{Complex{T}, T}[at(axis) => N for (axis, N) in member.helices])
            for (shape, at) in zip(repeat(member.shape, course),
        placements(course, member.shape))]
end

function Base.repeat(parts::Vector{<:Solid}, pattern::AbstractLayoutPattern)
    T = mapreduce(eltype, promote_type, parts; init = eltype(pattern))
    members = Solid{T}[convert(AbstractCablePart{T}, part) for part in parts]
    circle = Circular{T}(maximum(part -> far(part.shape)::T, members), Placement{T}(0, 0, 0))
    course = placements(validate(map(Base.Fix1(convert, T), pattern), circle), circle)
    return [[resolve(at, part) for part in members] for at in course]
end

function Base.repeat(part::Union{Group, Stranded, Enclosure, Terminal}, pattern::AbstractLayoutPattern)
    T = promote_type(eltype(part), eltype(pattern))
    member = convert(AbstractCablePart{T}, part)
    outline = boundary(member)
    # A member moves as a rigid body and lies on the pattern as the circle around its outline
    # does.
    # A sector about the center of the part is turned about that center. A pattern bends
    # the cross-section of a rectangular region alone, never the outline of a member.
    seat = outline isa Union{Circular, SectorShaped} ? outline :
           Circular{T}(far(outline)::T, Placement{T}(0, 0, 0))
    # Inference knows the seat only as an `AbstractShape{T}`. See `Stranded` for the call
    # through a `Ref{Any}`.
    course = Ref{Any}(placements)[](
        Ref{Any}(validate)[](map(Base.Fix1(convert, T), pattern), seat), seat)
    return AbstractCablePart{T}[resolve(at, member)
                                for at in course::Vector{Placement{T}}]
end

"""
$(TYPEDSIGNATURES)

Return `x` on a helix of the lay `lay` and of the radius `r` \\[m\\]: a region, a member or the
regions of a bare strand. The helix is about the point `axis` \\[m\\] of the frame of `x`, its
origin where no axis is given. The radius is that of the course on which `x` lies, such as
`pattern.r` of the [`CircularPattern`](@ref) that places it. For a layer that stands for laid
tapes, it is the mean radius of the layer. `dir` is `1` for a right-hand helix and `-1` for a
left-hand one. Each region takes the overlength of the helix, by [`overlength`](@ref), times
its own, and one helix more, of ``1/(\\mathrm{dir}\\,p)`` turns per unit length for the pitch
``p`` by [`pitch`](@ref). At the radius zero the path is straight, and `x` is returned as it
is given.

The axis of a conductor is its centroid. On a helix about that axis, its current has an axial
field. A helix about another axis only lengthens it. The centroid of a layer around a sector
lies beside the origin. Its axis is then given: `axis = centroid(layer)` for tapes wound around
the sector, and `axis = 0` for a layer laid with its core about the axis of the cable.

# Errors

- Throws `DomainError` when `dir` is neither `1` nor `-1`.
- Throws `DomainError` when `r` is zero and the centroid of the part `x` is not on the axis.
- Throws `DomainError` when the outline of the part `x` is round, its center is not on the
  axis, and the distance between them is not `r`.
- Throws `DomainError` when `x` is a conductive layer, no axis is given, and the origin lies
  beside the centroid of `x` and within the circle about that centroid that contains `x`.
"""
function helical(x::Union{AbstractCablePart, AbstractVector},
        lay::Union{LayRatio, Pitch, LayAngle}, r::Real; dir::Integer = 1,
        axis::Union{Nothing, Number} = nothing)
    abs(dir) == 1 || throw(DomainError(dir, "dir must be 1 or -1"))
    # The course of a round part has the distance of its center from the axis as its radius. A
    # round part about the axis stands for a laid layer, of any mean radius.
    if x isa AbstractCablePart && (iszero(nominal(r)) || boundary(x) isa Circular)
        d = abs(nominal(centroid(x) - something(axis, 0)))
        min(d, abs(d - nominal(r))) <= tolerance(1.0) || throw(DomainError(r,
            "a part whose centroid is at $d m from the axis of its helix must be laid at " *
            "the radius of its course. Give the axis by `axis`, or that distance as the radius"))
    end
    return helical(x, overlength(lay, r), inv(dir * pitch(lay, r)); axis)
end

"""
$(TYPEDSIGNATURES)

Return `x` on a helix of the overlength `ℓ` and of `N` turns per unit length \\[1/m\\] about
the point `axis` \\[m\\] of its frame, its origin where no axis is given: each region has `ℓ`
times its overlength and follows one helix more. The parts of a group, a stranded part or an
enclosure follow the helix of the whole.
"""
function helical(part::Solid, ℓ::Real, N::Real; axis::Union{Nothing, Number} = nothing)
    S = part.shape
    if axis === nothing && part.material isa CONDUCTOR &&
       S isa Union{Tubular, PerforatedShape}
        o = centroid(S)
        tolerance(1.0) < abs(nominal(o)) < nominal(far(S, o)) - tolerance(1.0) &&
            throw(DomainError(o,
                "the axis of the lay of the layer :$(part.tag) must be given, since its " *
                "centroid is not the origin: `axis = centroid(layer)` for tapes wound " *
                "around it, `axis = 0` for a layer laid with its core about the axis of " *
                "the cable"))
    end
    return Solid(part.tag, S, part.material, ℓ * part.ℓ,
        [part.helices; something(axis, 0) => N])
end
function helical(terminal::Terminal, ℓ::Real, N::Real; axis::Union{Nothing, Number} = nothing)
    part = helical(terminal.part, ℓ, N; axis)
    return Terminal{eltype(part)}(terminal.name, part)
end
function helical(parts::AbstractVector, ℓ::Real, N::Real;
        axis::Union{Nothing, Number} = nothing)
    return [helical(part, ℓ, N; axis = something(axis, 0)) for part in parts]
end
function helical(group::Group, ℓ::Real, N::Real; axis::Union{Nothing, Number} = nothing)
    parts = helical(group.parts, ℓ, N; axis)
    return Group{mapreduce(eltype, promote_type, parts)}(parts)
end
function helical(x::Union{Stranded, Enclosure}, ℓ::Real, N::Real;
        axis::Union{Nothing, Number} = nothing)
    fill = helical(x.fill, ℓ, N; axis = something(axis, 0))
    T = eltype(fill)
    parts = AbstractCablePart{T}[convert(AbstractCablePart{T}, part)
                                 for part in helical(x.parts, ℓ, N; axis)]
    return x isa Stranded ? Stranded{T}(fill, parts) : Enclosure{T}(fill, parts)
end

# The outline of a part is that of its outermost region: the last part of a group, and the
# filler of a stranded part or an enclosure.
boundary(part::Solid{T}) where {T} = boundary(part.shape)::AbstractShape{T}
boundary(group::Group{T}) where {T} = boundary(last(group.parts))::AbstractShape{T}
boundary(terminal::Terminal{T}) where {T} = boundary(terminal.part)::AbstractShape{T}
function boundary(x::Union{Stranded{T}, Enclosure{T}}) where {T}
    return boundary(x.fill.shape)::AbstractShape{T}
end

"""
$(TYPEDSIGNATURES)

Return the centroid ``x+\\mathrm{i}y`` of the cross-section of `part` \\[m\\]: that of a
region, and that of the outline of any other part. It is the axis of the conductor `part`.
"""
centroid(part::AbstractCablePart) = centroid(boundary(part))
centroid(part::Solid) = centroid(part.shape)
centroid(terminal::Terminal) = centroid(terminal.part)

# A region is empty when its cross-section has no width. A terminal is empty when its part
# is, a group when each of its parts is, and a stranded part or an enclosure when its filler is.
Base.isempty(part::Solid) = isempty(part.shape)
Base.isempty(group::Group) = all(isempty, group.parts)
Base.isempty(terminal::Terminal) = isempty(terminal.part)
Base.isempty(x::Union{Stranded, Enclosure}) = isempty(x.fill)

"""
$(TYPEDSIGNATURES)

Return the regions of `subject`, a part of a cable, a [`CableDesign`](@ref), a
[`CableSystem`](@ref) or a [`CableData`](@ref), as a vector of [`Solid`](@ref)s. They are
listed from the inside out. The parts in a filler come before the filler, in their order.
The regions of a system are those of its cables, cable by cable, each at the placement of its
cable. The regions of the data of a cable are those of its members, then its own.
"""
function regions(subject)
    listed = Solid{eltype(subject)}[]
    foreach(region -> push!(listed, region), subject)
    return listed
end

# `foreach` calls `f` on each region of a part, in the order of `regions`.
Base.foreach(f, part::Solid) = f(part)
Base.foreach(f, group::Group) = foreach(part -> foreach(f, part), group.parts)
Base.foreach(f, terminal::Terminal) = foreach(f, terminal.part)
function Base.foreach(f, x::Union{Stranded, Enclosure})
    foreach(part -> foreach(f, part), x.parts)
    return f(x.fill)
end
