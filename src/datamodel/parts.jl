"""
$(TYPEDEF)

Supertype of the parts of a cable, in the number type `T`. A part is a region, a
[`Stack`](@ref), a [`Group`](@ref), an [`Enclosure`](@ref) or a [`Terminal`](@ref).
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

Represent one physical region of a cable: a cross-section of one material. The
cross-section is the actual one, in the frame in which the region lies. A region follows the
cable straight, or on a helix. Its overlength ``ℓ`` is the length of its path per unit
length of the cable, and ``N`` is the signed number of turns of its path per unit length
about the axis of its conductor. A straight region has ``ℓ = 1`` and ``N = 0``.

$(TYPEDFIELDS)
"""
struct CablePart{T <: Real, S <: AbstractShape{T}, M <: Material{T}} <: AbstractCablePart{T}
    "Name of the region within the cable."
    tag::Symbol
    "Cross-section, in the frame of the part, the cable or the system in which the region lies."
    shape::S
    "Material of the region. Whether the region conducts depends on its class."
    material::M
    "Overlength \\[dimensionless\\]."
    ℓ::T
    "Turns per unit length \\[1/m\\], positive for a right-hand helix."
    N::T
    function CablePart{T}(tag::Symbol, shape::S, material::M, ℓ, N) where {T <: Real, S, M}
        return new{T, S, M}(tag, shape, material, ℓ, N)
    end
end

"""
$(TYPEDSIGNATURES)

Return the region `tag` of the cross-section `shape` and of `material`, with the overlength
`ℓ` and the turns per unit length `N` \\[1/m\\]. The numbers are brought to the type they
promote to.

# Errors

- Throws `DomainError` when `ℓ` is below one or not finite, or `N` is not finite.
"""
function CablePart(tag::Symbol, shape::AbstractShape, material::Material,
        ℓ::Real = true, N::Real = false)
    T = promote_type(eltype(shape), eltype(material), typeof(ℓ), typeof(N))
    isfinite(ℓ) && ℓ >= one(ℓ) ||
        throw(DomainError(ℓ, "CablePart.ℓ must be at least one and finite"))
    isfinite(N) || throw(DomainError(N, "CablePart.N must be finite"))
    return CablePart{T}(tag,
        shape isa AbstractShape{T} ? shape : map(Base.Fix1(convert, T), shape),
        convert(Material{T}, material), ℓ, N)
end

"""
$(TYPEDEF)

Represent a pile: parts that lie around one another, from the inside out, with no filler
between them. Each part of a pile is one tube of the coaxial model.

$(TYPEDFIELDS)
"""
struct Stack{T <: Real} <: AbstractCablePart{T}
    "Parts from the inside out."
    items::Vector{AbstractCablePart{T}}
    Stack{T}(items::AbstractVector) where {T <: Real} = new{T}(items)
end

"""
$(TYPEDSIGNATURES)

Return the pile of `items`, from the inside out. A stack among them gives its parts to the
pile in their order. The parts are brought to the number type they promote to.

# Errors

- Throws `ArgumentError` when `items` is empty.
- Throws `DomainError` when the part inside an annulus reaches beyond its bore.
"""
function Stack(items::Vararg{AbstractCablePart, N}) where {N}
    isempty(items) && throw(ArgumentError("Stack.items must hold at least one part"))
    T = promote_type(map(eltype, items)...)
    flat = AbstractCablePart{T}[]
    for item in items
        part = convert(AbstractCablePart{T}, item)::AbstractCablePart{T}
        part isa Stack ? append!(flat, part.items) : push!(flat, part)
    end
    for k in 2:length(flat)
        validate(flat[k], boundary(flat[k - 1]))
    end
    return Stack{T}(flat)
end

# A part of a pile lies around the outline `inner` of the part inside it. The bore of an
# annulus has the center of the annulus, so that outline lies within the bore. Any other
# cross-section has the outline inside it as a hole, wherever that outline lies.
function validate(annulus::Tubular, inner::AbstractShape)
    inner ⊆ Circular(annulus.ri, annulus.at) || throw(DomainError(annulus.at,
        "an annulus of a pile lies around the part inside it: that part reaches beyond " *
        "the bore of radius $(annulus.ri) m about the center of the annulus"))
    return annulus
end
validate(shape::PerforatedShape, inner::AbstractShape) = validate(shape.outer, inner)
validate(shape::AbstractShape, ::AbstractShape) = shape
validate(part::CablePart, inner::AbstractShape) = validate(part.shape, inner)
validate(stack::Stack, inner::AbstractShape) = validate(first(stack.items), inner)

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
- Throws `ArgumentError` when `part` is a stack with a dielectric part. A dielectric layer
  stands beside the terminal in the stack of the cable.
"""
function Terminal(name::Symbol, part::AbstractCablePart{T}) where {T}
    # A pile of one part is that part: one conductor has one tree, with or without the pile.
    part isa Stack && length(part.items) == 1 && return Terminal(name, only(part.items))
    metal = false
    foreach(region -> metal |= region.material isa CONDUCTOR, part)
    metal || throw(ArgumentError(
        "the terminal :$name does not contain a conductive region"))
    return Terminal{T}(name, validate(part, name))
end

# The pile of a terminal is the layers of its conductor. Each of them conducts, and none is
# a terminal of its own.
function validate(stack::Stack, name::Symbol)
    for item in stack.items
        validate(item, name)
        metal = false
        foreach(region -> metal |= region.material isa CONDUCTOR, item)
        metal || throw(ArgumentError(
            "the terminal :$name contains a dielectric part of its stack; a Terminal is " *
            "the parts of one conductor, and a dielectric layer stands beside it in the " *
            "stack of the cable"))
    end
    return stack
end
function validate(terminal::Terminal, name::Symbol)
    throw(ArgumentError(
        "the terminal :$name contains the terminal :$(terminal.name); a Terminal is the " *
        "parts of one conductor"))
end
validate(part::CablePart, ::Symbol) = part
validate(terminal::Terminal, inner::AbstractShape) = validate(terminal.part, inner)

"""
$(TYPEDEF)

Represent parts of one kind that one material stands for: the wires of one conductor, or
the pieces of one dielectric layer, side by side in a filler. The filler is the region
`fill`: its cross-section is the container with the outline of each part as a hole. The
[`Terminal`](@ref) of a conductor stands around its group, and a group contains no terminal.

$(TYPEDFIELDS)
"""
struct Group{T <: Real} <: AbstractCablePart{T}
    "Region of the filler. Its cross-section is the container, perforated by the parts."
    fill::CablePart{T}
    "Parts inside the container."
    parts::Vector{AbstractCablePart{T}}
    function Group{T}(fill::CablePart{T}, parts::AbstractVector) where {T <: Real}
        new{T}(fill, parts)
    end
end

"""
$(TYPEDEF)

Represent cables that lie side by side in a filler: the cores of a cable under a common
covering, the cables of a pipe or of a duct. The filler is the region `fill`: its
cross-section is the container with the outline of each part as a hole. Each part keeps its
own conductors and its own layers, and no material stands for them together.

$(TYPEDFIELDS)
"""
struct Enclosure{T <: Real} <: AbstractCablePart{T}
    "Region of the filler. Its cross-section is the container, perforated by the parts."
    fill::CablePart{T}
    "Parts inside the container."
    parts::Vector{AbstractCablePart{T}}
    function Enclosure{T}(fill::CablePart{T}, parts::AbstractVector) where {T <: Real}
        return new{T}(fill, parts)
    end
end

"""
$(TYPEDSIGNATURES)

Return the group, or the enclosure, of `parts` in the filler `tag` of `material`, whose
cross-section is `container` without the parts. The numbers are brought to the type they
promote to.

# Errors

- Throws `DomainError` when a region of `parts` does not lie within `container`.
- Throws `DomainError` when two parts overlap. Two single regions are tested where one of
  them is round: beside a circle the test is exact.
- Throws `ArgumentError` when a part of a group contains a terminal.
"""
function (::Type{G})(tag::Symbol, container::AbstractShape, material::Material,
        parts::AbstractVector{<:AbstractCablePart}) where {G <: Union{Group, Enclosure}}
    T = promote_type(eltype(container), eltype(material))
    for part in parts
        T = promote_type(T, eltype(part))
    end
    # The number type of a vector of parts is known when the group is built, not when its
    # caller is compiled. A direct call makes Julia compile the group for an unknown number
    # type. That code calls functions of Base, such as `zero` and `convert`, on that type. A
    # package such as StaticArrays or IntervalArithmetic adds methods to them, and Julia then
    # discards that code and its precompiled copy. Julia infers no call of a function read
    # from a `Ref{Any}`, so it compiles the group at run time for its number type alone.
    # `test/workload.jl` fails on a recompiled method of the package.
    return Ref{Any}(G{T})[](tag, container, material, parts)::G{T}
end
function (::Type{G})(tag::Symbol, container::AbstractShape, material::Material,
        parts::AbstractVector{<:AbstractCablePart}) where {
        T <: Real, G <: Union{Group{T}, Enclosure{T}}}
    inside = AbstractCablePart{T}[convert(AbstractCablePart{T}, part) for part in parts]
    G <: Group && foreach(part -> validate(Group, part, tag), inside)
    C = container isa AbstractShape{T} ? container : map(Base.Fix1(convert, T), container)
    # Inference knows the outline of each region only as an `AbstractShape{T}`, and
    # `issubset` is called through a `Ref{Any}` for the reason given above.
    foreach(inside) do part
        foreach(part) do region
            Ref{Any}(issubset)[](region.shape, C)::Bool || throw(DomainError(
                far(region.shape), "a region inside :$tag must lie within its container"))
        end
    end
    holes = AbstractShape{T}[boundary(part) for part in inside]
    # `isdisjoint` is exact beside a circle given as its second argument and sufficient
    # beside another outline, so two parts lie apart when it holds in either order. Two
    # single regions of which neither is round, such as two bent strips of neighboring
    # courses, are not tested: no chord separates them, and the test would refuse them.
    for j in eachindex(inside), k in (j + 1):lastindex(inside)

        inside[j] isa CablePart && inside[k] isa CablePart &&
            !(holes[j] isa Circular || holes[k] isa Circular) && continue
        Ref{Any}(isdisjoint)[](holes[j], holes[k])::Bool ||
            Ref{Any}(isdisjoint)[](holes[k], holes[j])::Bool ||
            throw(DomainError(holes[k], "a part inside :$tag must not overlap another part"))
    end
    fill = CablePart(tag, PerforatedShape(C, holes), convert(Material{T}, material))
    return G(fill, inside)
end

# A group is the parts of one conductor or of one dielectric layer: it contains no terminal,
# and no enclosure, whose parts are cables.
validate(::Type{Group}, part::Union{CablePart, Group}, ::Symbol) = part
function validate(::Type{Group}, stack::Stack, tag::Symbol)
    foreach(item -> validate(Group, item, tag), stack.items)
    return stack
end
function validate(::Type{Group}, terminal::Terminal, tag::Symbol)
    throw(ArgumentError(
        "the group :$tag contains the terminal :$(terminal.name); a Group is the parts of " *
        "one conductor or of one dielectric layer, and the Terminal of a conductor stands " *
        "around its group. Cables side by side in a filler are an Enclosure"))
end
function validate(::Type{Group}, enclosure::Enclosure, tag::Symbol)
    throw(ArgumentError(
        "the group :$tag contains the enclosure :$(enclosure.fill.tag); a Group is the " *
        "parts of one conductor or of one dielectric layer"))
end

function validate(group::Union{Group, Enclosure}, name::Symbol)
    foreach(part -> validate(part, name), group.parts)
    return group
end
validate(group::Union{Group, Enclosure}, inner::AbstractShape) = validate(group.fill, inner)

"""
$(TYPEDSIGNATURES)

Return the part `part` at the placement `at`: each of its regions keeps its tag, its
material, its overlength and its turns, and its cross-section is placed.
"""
function resolve(at::Placement{S}, part::CablePart{T}) where {S, T}
    shape = resolve(at, part.shape)::AbstractShape{promote_type(S, T)}
    return CablePart(part.tag, shape, part.material, part.ℓ, part.N)
end
resolve(at::Placement, stack::Stack) = Stack(map(item -> resolve(at, item), stack.items)...)
function resolve(at::Placement, terminal::Terminal)
    return Terminal(terminal.name, resolve(at, terminal.part))
end
function resolve(at::Placement, group::Union{Group, Enclosure})
    fill = resolve(at, group.fill)
    T = eltype(fill)
    parts = AbstractCablePart{T}[convert(AbstractCablePart{T}, resolve(at, part))
                                 for part in group.parts]
    return group isa Group ? Group{T}(fill, parts) : Enclosure{T}(fill, parts)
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

Return the copies of the region `part` at the places of `pattern`, in their order. A
rectangular region on a circle is bent, as its cross-section is. A copy keeps the
overlength of `part`. It keeps the turns of `part` at the center of the pattern, and has
none elsewhere: the turns of `part` are turns about its own axis.
"""
function Base.repeat(part::CablePart, pattern::AbstractLayoutPattern)
    T = promote_type(eltype(part), eltype(pattern))
    member = convert(AbstractCablePart{T}, part)::CablePart{T}
    course = map(Base.Fix1(convert, T), pattern)
    return [CablePart(member.tag, shape, member.material, member.ℓ,
                iszero(nominal(distance(at))) ? member.N : zero(member.N))
            for (shape, at) in zip(repeat(member.shape, course),
        placements(course, member.shape))]
end

function Base.repeat(parts::Vector{<:CablePart}, pattern::AbstractLayoutPattern)
    T = mapreduce(eltype, promote_type, parts; init = eltype(pattern))
    members = CablePart{T}[convert(AbstractCablePart{T}, part) for part in parts]
    circle = Circular{T}(maximum(part -> far(part.shape)::T, members), Placement{T}(0, 0, 0))
    course = placements(validate(map(Base.Fix1(convert, T), pattern), circle), circle)
    return [repeat(members, at) for at in course]
end

function Base.repeat(part::Union{Stack, Group, Enclosure, Terminal}, pattern::AbstractLayoutPattern)
    T = promote_type(eltype(part), eltype(pattern))
    member = convert(AbstractCablePart{T}, part)
    outline = boundary(member)
    # A member moves rigidly: it lies on the pattern as the circle around its outline does.
    # A sector about the center of the part is turned about that center. A pattern bends
    # the cross-section of a rectangular region alone, never the outline of a member.
    seat = outline isa Union{Circular, SectorShaped} ? outline :
           Circular{T}(far(outline)::T, Placement{T}(0, 0, 0))
    # Inference knows the seat only as an `AbstractShape{T}`; see `Group` for the call
    # through a `Ref{Any}`.
    course = Ref{Any}(placements)[](
        Ref{Any}(validate)[](map(Base.Fix1(convert, T), pattern), seat), seat)
    return AbstractCablePart{T}[repeat(member, at)
                                for at in course::Vector{Placement{T}}]
end

"""
$(TYPEDSIGNATURES)

Return the copy of `x` at the place `at` of a course. The turns of a region are turns about
the axis of its conductor. A copy off the origin lies about another axis: its regions keep
their overlength and lose their turns. The regions of a [`Terminal`](@ref) inside `x` keep
theirs: their conductor moves with them.
"""
function Base.repeat(part::CablePart{T}, at::Placement{S}) where {S, T}
    shape = resolve(at, part.shape)::AbstractShape{promote_type(S, T)}
    return CablePart(part.tag, shape, part.material, part.ℓ,
        iszero(nominal(distance(at))) ? part.N : zero(part.N))
end
function Base.repeat(parts::Vector{<:CablePart}, at::Placement)
    [repeat(part, at) for part in parts]
end
function Base.repeat(stack::Stack, at::Placement)
    Stack(map(item -> repeat(item, at), stack.items)...)
end
Base.repeat(terminal::Terminal, at::Placement) = resolve(at, terminal)
function Base.repeat(group::Union{Group, Enclosure}, at::Placement)
    fill = repeat(group.fill, at)
    T = eltype(fill)
    parts = AbstractCablePart{T}[convert(AbstractCablePart{T}, repeat(part, at))
                                 for part in group.parts]
    return group isa Group ? Group{T}(fill, parts) : Enclosure{T}(fill, parts)
end

"""
$(TYPEDSIGNATURES)

Return `x` on a helix of the lay `lay` and of the radius `r` \\[m\\] about the axis of its
frame: a region, a member or the regions of a bare strand. The radius is that of the course
on which `x` lies, such as `pattern.r` of the [`CircularPattern`](@ref) that places it. For a
layer that stands for laid tapes, it is the mean radius of the layer. `dir` is `1` for a
right-hand helix and `-1` for a left-hand one. Each region takes the overlength of the
helix, by [`overlength`](@ref), times its own, and its turns ``1/(\\mathrm{dir}\\,p)`` for
the pitch ``p`` by [`pitch`](@ref). At the radius zero the path is straight, and `x` is
returned with its overlength and its turns.

# Errors

- Throws `DomainError` when `dir` is neither `1` nor `-1`.
"""
function helical(x::Union{AbstractCablePart, AbstractVector},
        lay::Union{LayRatio, Pitch, LayAngle}, r::Real; dir::Integer = 1)
    abs(dir) == 1 || throw(DomainError(dir, "dir must be 1 or -1"))
    return helical(x, overlength(lay, r), inv(dir * pitch(lay, r)))
end

"""
$(TYPEDSIGNATURES)

Return `x` on a helix of the overlength `ℓ` and of `N` turns per unit length \\[1/m\\]: each
region has `ℓ` times its overlength and `N` more turns. The regions of a terminal inside `x`
keep their turns: their conductor has its own axis, and the helix only lengthens it.
"""
function helical(part::CablePart, ℓ::Real, N::Real)
    return CablePart(part.tag, part.shape, part.material, ℓ * part.ℓ, part.N + N)
end
helical(parts::AbstractVector, ℓ::Real, N::Real) = [helical(part, ℓ, N) for part in parts]
helical(stack::Stack, ℓ::Real, N::Real) = Stack(helical(stack.items, ℓ, N)...)
function helical(terminal::Terminal, ℓ::Real, N::Real)
    return Terminal(terminal.name, helical(terminal.part, ℓ, zero(N)))
end
function helical(group::Union{Group, Enclosure}, ℓ::Real, N::Real)
    fill = helical(group.fill, ℓ, N)
    T = eltype(fill)
    parts = AbstractCablePart{T}[convert(AbstractCablePart{T}, helical(part, ℓ, N))
                                 for part in group.parts]
    return group isa Group ? Group{T}(fill, parts) : Enclosure{T}(fill, parts)
end

# The outline of a part is that of its outermost region: the last part of a stack, and the
# filler of a group.
boundary(part::CablePart{T}) where {T} = boundary(part.shape)::AbstractShape{T}
boundary(stack::Stack{T}) where {T} = boundary(last(stack.items))::AbstractShape{T}
boundary(terminal::Terminal{T}) where {T} = boundary(terminal.part)::AbstractShape{T}
function boundary(group::Union{Group{T}, Enclosure{T}}) where {T}
    return boundary(group.fill.shape)::AbstractShape{T}
end

# A part equals another of its node when their fields are equal, and equal parts have one
# hash.
function Base.:(==)(a::CablePart, b::CablePart)
    return a.tag == b.tag && a.shape == b.shape && a.material == b.material &&
           a.ℓ == b.ℓ && a.N == b.N
end
Base.:(==)(a::Stack, b::Stack) = a.items == b.items
Base.:(==)(a::Terminal, b::Terminal) = a.name == b.name && a.part == b.part
function Base.:(==)(a::Union{Group, Enclosure}, b::Union{Group, Enclosure})
    return nameof(typeof(a)) === nameof(typeof(b)) && a.fill == b.fill && a.parts == b.parts
end
function Base.hash(part::CablePart, h::UInt)
    return hash(
        part.N, hash(part.ℓ,
            hash(part.material, hash(part.shape, hash(part.tag, hash(:CablePart, h))))))
end
Base.hash(stack::Stack, h::UInt) = hash(stack.items, hash(:Stack, h))
function Base.hash(terminal::Terminal, h::UInt)
    return hash(terminal.part, hash(terminal.name, hash(:Terminal, h)))
end
function Base.hash(group::Union{Group, Enclosure}, h::UInt)
    return hash(group.parts, hash(group.fill, hash(nameof(typeof(group)), h)))
end

# A region is empty when its cross-section has no width. A terminal is empty when its part
# is, a stack when each of its parts is, and a group when its filler is.
Base.isempty(part::CablePart) = isempty(part.shape)
Base.isempty(stack::Stack) = all(isempty, stack.items)
Base.isempty(terminal::Terminal) = isempty(terminal.part)
Base.isempty(group::Union{Group, Enclosure}) = isempty(group.fill)

# `foreach` calls `f` on each region of a part, from the inside out. The parts of a group,
# in their order, come before its filler.
Base.foreach(f, part::CablePart) = f(part)
Base.foreach(f, stack::Stack) = foreach(item -> foreach(f, item), stack.items)
Base.foreach(f, terminal::Terminal) = foreach(f, terminal.part)
function Base.foreach(f, group::Union{Group, Enclosure})
    foreach(part -> foreach(f, part), group.parts)
    return f(group.fill)
end
