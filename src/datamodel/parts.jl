"""
$(TYPEDEF)

Supertype of the declared parts of a cable: a region, or a node in which parts are layered,
named, repeated, laid, grouped or enclosed. The parameter `T` is the number type of the part
and of the parts inside it.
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

Declare a part of one material in one cross-section.

$(TYPEDFIELDS)
"""
struct Region{T <: Real, P <: Union{AbstractPrimitive{T}, Offset{T}}, M <: Material{T}} <:
       AbstractCablePart{T}
    "Name of the region within the cable."
    tag::Symbol
    "Declared cross-section: a primitive, or an offset from the outline of the part inside."
    primitive::P
    "Material of the region. Whether the region conducts depends on its class."
    material::M
end

# A cross-section and a material of two number types are brought to the type they promote to.
function Region(tag::Symbol, primitive::Union{AbstractPrimitive, Offset}, material::Material)
    T = promote_type(eltype(primitive), eltype(material))
    p = map(Base.Fix1(convert, T), primitive)
    m = convert(Material{T}, material)
    return Region{T, typeof(p), typeof(m)}(tag, p, m)
end

"""
$(TYPEDEF)

Represent one region at its placement in a cable or a system: its declaration and its
resolved cross-section. It is the leaf of a resolved part.

$(TYPEDFIELDS)
"""
struct CablePart{T <: Real, R <: Region{T}, S <: AbstractShape{T}} <: AbstractCablePart{T}
    "Declared region."
    source::R
    "Resolved cross-section in the frame of the part, the cable or the system in which the region is placed."
    shape::S
end

# A region resolves its primitive against the outline of the parts inside it. Each part adds
# the regions that it places to `regions`, in the frame that it resolves in. It returns its
# resolved part and its outline as a pair.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, region::Region{T},
        tables::NamedTuple) where {T <: Real}
    shape = resolve(outline, region.primitive)
    push!(tables.regions, CablePart(region, shape))
    push!(fill!(tables.outermost, false), true)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(last(tables.regions), boundary(shape))
end

# An offset is a distance from the outline of the part before it in its stack, and a first
# part has none. The fill of a first group or enclosure is such a region.
function resolve(::EmptyBoundary, region::Region{T, <:Offset{T}}, ::NamedTuple) where {T <:
                                                                                       Real}
    throw(ArgumentError(
        "the region :$(region.tag) declares an Offset from the outline of the part before it in its stack, " *
        "and a first part has none; a first part declares its cross-section as a primitive, such as a Circular"))
end
function resolve(outline::EmptyBoundary, fill::Region{T, <:Offset{T}}, ::AbstractCablePart,
        tables::NamedTuple) where {T <: Real}
    return resolve(outline, fill, tables)
end

"""
$(TYPEDEF)

Layer parts outward. Each part is resolved against the outline of the parts inside it.

$(TYPEDFIELDS)
"""
struct Stack{T <: Real} <: AbstractCablePart{T}
    "Parts from the inside out."
    items::Vector{AbstractCablePart{T}}
    function Stack{T}(items::Vector{AbstractCablePart{T}}) where {T <: Real}
        return validate(new{T}(items))
    end
end

"""
$(TYPEDSIGNATURES)

Layer `items` outward, from the inside out.

# Errors

- Throws `ArgumentError` when no part is given.
"""
function Stack(items::Vararg{AbstractCablePart, N}) where {N}
    T = promote_type(map(eltype, items)...)
    return Stack{T}(AbstractCablePart{T}[items...])
end

function validate(stack::Stack)
    isempty(stack.items) && throw(ArgumentError("Stack.items must hold at least one part"))
    return stack
end

# Each part of a stack resolves against the outline of the parts inside it. A stack inside
# the stack gives its parts to it in their order, and so does the stack of a terminal with
# its layers. The resolved stack contains no stack.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, stack::Stack{T},
        tables::NamedTuple) where {T <: Real}
    items = AbstractCablePart{T}[]
    for item in stack.items
        resolved = resolve(outline, item, tables)::Pair{
            AbstractCablePart{T}, AbstractShape{T}}
        push!(items, resolved.first)
        outline = resolved.second
    end
    k = findfirst(item -> item isa Stack, items)
    while k !== nothing
        splice!(items, k, items[k].items)
        k = findfirst(item -> item isa Stack, items)
    end
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(Stack{T}(items), outline)
end

"""
$(TYPEDEF)

Assign the conductive regions of a part to one terminal, identified by its name within its
scope. The regions of one terminal form one node of the circuit. A terminal around a part
includes the conductive regions of each terminal inside it, the copies of a repeat included,
and the parts of one name in one scope share one terminal.

The dielectric layers of the conductor of a terminal can be listed with it, in a
[`Stack`](@ref). Each declaration is resolved to one form in the design. The conductive
parts of the terminal that follow one another are its conductor, and the resolved terminal
contains them alone. Each dielectric part is resolved as a layer of the stack around the
terminal. A terminal contains a conductive region.

$(TYPEDFIELDS)
"""
struct Terminal{T <: Real, P <: AbstractCablePart{T}} <: AbstractCablePart{T}
    "Name that identifies the terminal within its scope."
    name::Symbol
    "Part whose conductive regions belong to the terminal."
    part::P
end

# The part of a terminal, or the parts of its stack, resolve as those of a stack do. Its conductive
# parts that follow one another are one conductor, and the resolved terminal contains them
# alone: one part, or their stack. A dielectric part of the terminal is a layer beside the
# terminal, in its place. The terminal then resolves to the stack of its conductor and its
# layers. Conductive parts with a dielectric part between them resolve to one terminal of
# the name on each side of it.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        terminal::Terminal{T}, tables::NamedTuple) where {T <: Real}
    items, metal = AbstractCablePart{T}[], Bool[]
    start = length(tables.regions)
    outline = resolve(items, metal, outline, terminal.part, tables)
    # The conductive regions leave every terminal inside this one and join the terminal of
    # its name in the same scope. A terminal left without regions has no row. The scope of a
    # row lists the numbers of the sub-cables that contain its terminal, below the cable of
    # the frame.
    (; regions, terminals) = tables
    conductive = [index
                  for index in (start + 1):length(regions)
                  if regions[index].source.material isa CONDUCTOR]
    name = terminal.name
    isempty(conductive) && throw(ArgumentError(
        "the terminal :$name does not contain a conductive region"))
    named = Int[index
                for row in terminals
                if row.name == name && isempty(row.scope)
                for index in row.regions]
    kept = [(name = row.name, scope = row.scope,
                regions = setdiff(row.regions, conductive))
            for row in terminals
            if !(row.name == name && isempty(row.scope))]
    push!(kept, (name = name, scope = Int[], regions = sort!(union(named, conductive))))
    filter!(row -> !isempty(row.regions), kept)
    append!(empty!(terminals), sort!(kept; by = row -> first(row.regions)))
    # The terminal of each run of conductive parts takes the place of the run in `items`.
    # `n` counts the items that are in place, and the run in progress begins at `start`.
    n, start = 0, 1
    for k in eachindex(metal)
        if !metal[k]
            n += 1
            items[n] = items[k]
            start = k + 1
        elseif k == lastindex(metal) || !metal[k + 1]
            n += 1
            items[n] = Terminal(terminal.name,
                start == k ? items[k] : Stack{T}(items[start:k]))
        end
    end
    resize!(items, n)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        n == 1 ? first(items) : Stack{T}(items), outline)
end

# The parts of a terminal, resolved in their order into `items`. `metal` says of each
# whether it places a conductive region. A stack inside the terminal gives its parts, and a
# terminal inside it gives the parts of its own to the terminal around it. The type of a
# region says whether it conducts. Each method returns the outline around its parts.
function resolve(items::Vector{<:AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, stack::Stack,
        tables::NamedTuple)
    for item in stack.items
        outline = resolve(items, metal, outline, item, tables)
    end
    return outline
end
function resolve(items::Vector{<:AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, terminal::Terminal,
        tables::NamedTuple)
    return resolve(items, metal, outline, terminal.part, tables)
end
function resolve(items::Vector{<:AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, region::Region,
        tables::NamedTuple)
    resolved = resolve(outline, region, tables)
    push!(items, resolved.first)
    push!(metal, false)
    return resolved.second
end
function resolve(items::Vector{<:AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape},
        region::Region{
            T, <:Union{AbstractPrimitive{T}, Offset{T}}, <:Material{T, :conductor}},
        tables::NamedTuple) where {T <: Real}
    resolved = resolve(outline, region, tables)
    push!(items, resolved.first)
    push!(metal, true)
    return resolved.second
end
function resolve(items::Vector{<:AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, part::AbstractCablePart,
        tables::NamedTuple)
    start = length(tables.regions)
    resolved = resolve(outline, part, tables)
    push!(items, resolved.first)
    push!(metal,
        findfirst(placed -> placed.source.material isa CONDUCTOR,
            view(tables.regions, (start + 1):length(tables.regions))) !== nothing)
    return resolved.second
end

"""
$(TYPEDEF)

Repeat a part at the placements of a pattern. The part is declared in its own frame, and
each copy is placed by the pattern about the center of the enclosing part. A repeated region
is a strand, and a rectangular strand is bent by the pattern into an annular sector of the
same area on its course. Each copy is a scope: the terminals declared in the part are
distinct terminals in every copy. A copy of a part other than a region is a sub-cable of the
design. The outline of the copies is the circle about the center that contains them.

A resolved repeat contains one copy in its own frame, and its pattern is the list of the
placements of the copies.

$(TYPEDFIELDS)
"""
struct Repeat{T <: Real,
    P <: Union{AbstractLayoutPattern{T}, AbstractVector{Placement{T}}},
    R <: AbstractCablePart{T}} <: AbstractCablePart{T}
    "Pattern of the placements of the copies, or the placements themselves in a resolved repeat."
    pattern::P
    "Part copied at each placement of the pattern."
    part::R
end

# A pattern and a part of one number type are built by Julia's own constructor, stated here
# so that it comes before the promoting method.
function Repeat(pattern::P, part::R) where {
        T <: Real, P <: AbstractLayoutPattern{T}, R <: AbstractCablePart{T}}
    return Repeat{T, P, R}(pattern, part)
end
# A pattern and a part of two number types are brought to the type they promote to.
function Repeat(pattern::AbstractLayoutPattern, part::AbstractCablePart)
    T = promote_type(eltype(pattern), eltype(part))
    p = map(Base.Fix1(convert, T), pattern)
    r = convert(AbstractCablePart{T}, part)
    return Repeat{T, typeof(p), typeof(r)}(p, r)
end

# A copy at the center of the cable has no part inside it.
validate(shape::AbstractShape, ::Repeat, ::EmptyBoundary) = shape

# A copy lies outside the outline of the parts inside the repeat.
function validate(shape::AbstractShape, repeat::Repeat, outline::AbstractShape)
    radius = support(outline)
    distance(shape) + tolerance(radius) >= radius || throw(DomainError(distance(shape),
        "a copy in a repeat must not enter the part inside it, of outer radius $radius m"))
    return shape
end

# The pattern places a strand, and it bends a rectangular strand into an annular sector on
# its course.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        repeat::Repeat{T, <:AbstractLayoutPattern{T}, <:Region{T}},
        tables::NamedTuple) where {T <: Real}
    course = placements(resolve(outline, repeat.pattern, repeat.part.primitive),
        repeat.part.primitive)
    shapes = [validate(resolve(at, course.shape), repeat, outline)
              for at in course.placements]
    start = length(tables.regions)
    append!(tables.regions, [CablePart(repeat.part, shape) for shape in shapes])
    append!(tables.outermost, fill(true, length(shapes)))
    push!(tables.repeats,
        (placements = course.placements,
            copies = [index:index for index in (start + 1):length(tables.regions)]))
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        Repeat(course.placements, CablePart(repeat.part, course.shape)),
        Circular(maximum(support, shapes)))
end

# The pattern places a composite part by its outline. The part resolves once, in its own
# frame, and every region of every copy lies outside the part inside the repeat.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        repeat::Repeat{T, <:AbstractLayoutPattern{T}},
        tables::NamedTuple) where {T <: Real}
    own = map(empty, tables)
    resolved = resolve(EmptyBoundary(), repeat.part, own)::Pair{
        AbstractCablePart{T}, AbstractShape{T}}
    # Inference knows the outline of the part and of each copy only as `AbstractShape{T}`. A
    # direct call makes Julia compile `placements` and `validate` for those abstract types.
    # That code calls functions of Base, such as `float`, on numbers of abstract type. A
    # package such as StaticArrays or Makie adds methods to them, and Julia then discards
    # that code and its precompiled copy. Julia infers no call of a function read from a
    # `Ref{Any}`, so it compiles `placements` and `validate` at run time for the concrete
    # types alone. `test/workload.jl` fails on a recompiled method of the package.
    course = Ref{Any}(placements)[](
        resolve(outline, repeat.pattern, resolved.second),
        resolved.second)
    at = course.placements::Vector{Placement{T}}
    start, count = length(tables.regions), length(own.regions)
    push!(tables.repeats,
        (placements = at,
            copies = [(start + (k - 1) * count + 1):(start + k * count)
                      for k in eachindex(at)]))
    foreach(place -> resolve(tables, place => own), at)
    copies = view(tables.regions, (start + 1):length(tables.regions))
    foreach(placed -> Ref{Any}(validate)[](placed.shape, repeat, outline), copies)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        Repeat(at, resolved.first),
        Circular(maximum(placed -> support(placed.shape)::T, copies)))
end

# A component at its placement is a sub-cable with the tables `own` of its own frame. Its
# placement puts them after the rows of the frame around it. The cable of each frame has
# the number 1 there, and a sub-cable takes the next number of that frame. The terminals of
# the component take that number as their outermost scope.
function resolve(tables::NamedTuple, (at, own)::Pair{<:Placement, <:NamedTuple})
    start, cables = length(tables.regions), length(tables.cables) + 1
    for placed in own.regions
        push!(tables.regions, CablePart(placed.source, resolve(at, placed.shape)))
    end
    append!(tables.outermost, own.outermost)
    for (; name, scope, regions) in own.terminals
        push!(tables.terminals,
            (name = name, scope = [cables + 1; scope .+ cables],
                regions = regions .+ start))
    end
    for (; placements, copies) in own.repeats
        push!(tables.repeats,
            (placements = [at * placement for placement in placements],
                copies = [copy .+ start for copy in copies]))
    end
    push!(tables.cables, cables + 1)
    append!(tables.cables, own.cables .+ cables)
    return tables
end

"""
$(TYPEDEF)

Describe one unit of cable: its parts from the inside out, in its own frame. A single-core
cable is one assembly. A cable of several cores in one filler under one jacket is one
assembly too. Each of its cores is a [`Stack`](@ref) in that filler. Each design is one
assembly, which [`build`](@ref) makes from the parts of the design. A cable that lies apart
from others inside an [`Enclosure`](@ref), such as a cable of a pipe, is an assembly among
its components.

The parts of an assembly are resolved as those of a stack.

$(TYPEDFIELDS)
"""
struct Assembly{T <: Real} <: AbstractCablePart{T}
    "Parts of the cable, from the inside out."
    parts::Vector{AbstractCablePart{T}}
    function Assembly{T}(parts::Vector{AbstractCablePart{T}}) where {T <: Real}
        return validate(new{T}(parts))
    end
end

"""
$(TYPEDSIGNATURES)

Describe the cable of `parts`, from the inside out.

# Errors

- Throws `ArgumentError` when `parts` is empty.
"""
function Assembly(parts::Vararg{AbstractCablePart, N}) where {N}
    T = promote_type(map(eltype, parts)...)
    return Assembly{T}(AbstractCablePart{T}[parts...])
end

function validate(assembly::Assembly)
    isempty(assembly.parts) &&
        throw(ArgumentError("Assembly.parts must hold at least one part"))
    return assembly
end

# An assembly resolves as the stack of its parts.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, assembly::Assembly{T},
        tables::NamedTuple) where {T <: Real}
    resolved = resolve(outline, Stack{T}(assembly.parts), tables)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        Assembly{T}((resolved.first::Stack{T}).items), resolved.second)
end

# A component of an enclosure lies apart from its other components when there is no part
# inside the enclosure.
function validate(shape::AbstractShape,
        ::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, circle::Circular,
        others::AbstractVector, ::EmptyBoundary)
    shape ⊆ PerforatedShape(circle, others) || throw(DomainError(shape,
        "a component of an enclosure must not overlap another component or the part inside the enclosure"))
    return shape
end

# A component lies apart from the other components and the part inside the enclosure.
function validate(shape::AbstractShape,
        ::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, circle::Circular,
        others::AbstractVector, inner::AbstractShape)
    shape ⊆ PerforatedShape(circle, [inner; others]) ||
        throw(DomainError(shape,
            "a component of an enclosure must not overlap another component or the part inside the enclosure"))
    return shape
end

# The components of an enclosure resolve each in its own frame, and its placement puts its
# regions in the frame of the enclosure. The components lie apart from each other and
# outside the part inside the enclosure. The outline is the circle about the center that
# contains their regions.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        components::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}},
        tables::NamedTuple)
    T = mapreduce(component -> eltype(component.first), promote_type, components)
    start = length(tables.regions)
    resolved = map(components) do (at, part)
        own = map(empty, tables)
        resolution = resolve(EmptyBoundary(), part, own)::Pair{
            AbstractCablePart{T}, AbstractShape{T}}
        resolve(tables, at => own)
        return resolution
    end
    outlines = AbstractShape{T}[resolve(component.first, part.second)
                                for (component, part) in zip(components, resolved)]
    circle = Circular(maximum(placed -> support(placed.shape)::T,
        view(tables.regions, (start + 1):length(tables.regions))))
    # Inference knows each outline only as an `AbstractShape{T}`. A direct call makes Julia
    # compile `validate` for those abstract types. That code calls functions of Base, such
    # as `float`, on numbers of abstract type. A package such as StaticArrays or Makie adds
    # methods to them, and Julia then discards that code and its precompiled copy. Julia
    # infers no call of a function read from a `Ref{Any}`, so it compiles `validate` at run
    # time for the concrete types alone. `test/workload.jl` fails on a recompiled method of
    # the package.
    for (k, shape) in enumerate(outlines)
        others = AbstractShape{T}[other for (j, other) in enumerate(outlines) if j != k]
        Ref{Any}(validate)[](shape, components, circle, others, outline)
    end
    return Pair{Any, AbstractShape{T}}(
        Tuple(component.first => part.first
        for (component, part) in zip(components, resolved)),
        circle)
end

"""
$(TYPEDEF)

Lay the copies of a repeat along the cable. Each copy follows the helix about the center of
the repeat, at the lay radius of its centroid:

```math
r = \\lvert \\mathbf c \\rvert,
```

where ``\\mathbf c`` is the centroid of the outline of the copy, in \\[m\\] from that center.
The helix has the [`pitch`](@ref) and [`overlength`](@ref) at that radius, the pitch signed
by the direction of the helix. A copy at the radius 0 lies straight, with an infinite pitch
and an overlength of 1.

A lay over one region is the declaration of a laid conductor by the one region that
represents its metal. The resistance of the region includes the overlength of the metal, and
the turns of its current per unit length are those of the helix. For a helix declared by a
lay ratio or a lay angle, they are those at the outer radius of the region.

$(TYPEDFIELDS)
"""
struct Lay{T <: Real, R <: Union{Repeat{T}, Region{T}, CablePart{T}},
    H <: Helix{<:Union{LayRatio{T}, Pitch{T}, LayAngle{T}}, T}} <: AbstractCablePart{T}
    "Helix that the copies follow."
    helix::H
    "Repeat whose copies are laid along the helix, or the one region representing a laid conductor."
    part::R
end

# A helix and a part of two number types are brought to the type they promote to.
function Lay(helix::Helix, part::Union{Repeat, Region, CablePart})
    T = promote_type(eltype(helix), eltype(part))
    h = map(Base.Fix1(convert, T), helix)
    r = convert(AbstractCablePart{T}, part)
    return Lay{T, typeof(r), typeof(h)}(h, r)
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, lay::Lay{T},
        tables::NamedTuple) where {T <: Real}
    resolved = resolve(outline, lay.part, tables)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(Lay(lay.helix, resolved.first), resolved.second)
end

"""
$(TYPEDEF)

Gather the primitives of one conductor, or of one dielectric layer, in a container and fill
the space between them with a material. The [`Terminal`](@ref) of a conductor encloses its
group, and a group contains no terminal. The container is declared as the primitive of the
fill region. The primitive is the container itself, or an offset from the outline of the
part before the group in its stack. The fill occupies the container without the outlines of
the outermost regions of its contents, those that lie inside no other content's outline.
[`build`](@ref) throws `DomainError` for an empty hollow inside such an outline, as for a
gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
group, and `⊆` tests whether each content lies within it.

$(TYPEDFIELDS)
"""
struct Group{T <: Real, F <: Union{Region{T}, CablePart{T}}, C <: AbstractCablePart{T}} <:
       AbstractCablePart{T}
    "Region of the fill material, whose primitive is the declaration of the container."
    fill::F
    "Primitives inside the container."
    contents::C
end

# A fill and its contents of two number types are brought to the type they promote to.
function Group(fill::Union{Region, CablePart}, contents::AbstractCablePart)
    T = promote_type(eltype(fill), eltype(contents))
    f = convert(AbstractCablePart{T}, fill)
    c = convert(AbstractCablePart{T}, contents)
    return Group{T, typeof(f), typeof(c)}(f, c)
end

"""
$(TYPEDEF)

Contain components in a filler, such as the cores of a cable or the cables of a pipe. Each
component is a part in its own frame at its [`Placement`](@ref) in the frame of the
enclosure, as `Placement(x, y) => part`. A core of the cable around the enclosure is a
[`Stack`](@ref), and a cable that lies apart from the others is an [`Assembly`](@ref). A
[`Repeat`](@ref) of a part, laid or straight, is one component for each copy. Each
component is a scope: the terminals declared in it are distinct terminals of the design.
The components lie apart from each other and outside the part inside the enclosure.

The container is declared as the primitive of the fill region. The primitive is the
container itself, or an offset from the outline of the part before the enclosure in its
stack. The fill occupies the container without the outlines of the outermost regions of its
components, those that lie inside no other outline. [`build`](@ref) throws `DomainError` for
an empty hollow inside such an outline, as for a gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
enclosure, and `⊆` tests whether each component lies within it.

$(TYPEDFIELDS)
"""
struct Enclosure{T <: Real, F <: Union{Region{T}, CablePart{T}},
    C <:
    Union{Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}}, Repeat{T}, Lay{T}}} <:
       AbstractCablePart{T}
    "Region of the fill material, whose primitive is the declaration of the container."
    fill::F
    "Components inside the container: placed parts, or a repeat of copies at the placements of its pattern."
    components::C
end

"""
$(TYPEDSIGNATURES)

Contain the placed parts `components` in the filler of the region `fill`.
"""
function Enclosure(fill::Union{Region, CablePart},
        components::Pair{<:Placement, <:AbstractCablePart}...)
    return Enclosure(fill, components)
end

# A fill and components of one number type are built by Julia's own constructor, stated here
# for a repeat and for placed parts so that it comes before the promoting method of each.
function Enclosure(fill::F,
        components::C) where {
        T <: Real, F <: Union{Region{T}, CablePart{T}}, C <: Union{Repeat{T}, Lay{T}}}
    return Enclosure{T, F, C}(fill, components)
end
function Enclosure(fill::F,
        components::C) where {T <: Real, F <: Union{Region{T}, CablePart{T}},
        C <: Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}}}
    return Enclosure{T, F, C}(fill, components)
end
# A fill and components of two number types are brought to the type they promote to.
function Enclosure(fill::Union{Region, CablePart}, components::Union{Repeat, Lay})
    T = promote_type(eltype(fill), eltype(components))
    f = convert(AbstractCablePart{T}, fill)
    c = convert(AbstractCablePart{T}, components)
    return Enclosure{T, typeof(f), typeof(c)}(f, c)
end
function Enclosure(fill::Union{Region, CablePart},
        components::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}})
    T = mapreduce(pair -> promote_type(eltype(pair.first), eltype(pair.second)),
        promote_type, components; init = eltype(fill))
    f = convert(AbstractCablePart{T}, fill)
    c = map(
        pair -> convert(Placement{T}, pair.first) => convert(AbstractCablePart{T}, pair.second), components)
    return Enclosure{T, typeof(f), typeof(c)}(f, c)
end

# A region inside a group or an enclosure lies within the container of its fill.
function validate(shape::AbstractShape, fill::Region, container::AbstractShape)
    shape ⊆ container || throw(DomainError(support(shape),
        "a region inside :$(fill.tag) must lie within its container"))
    return shape
end

"""
$(TYPEDSIGNATURES)

Resolve the fill of a group around its contents, or of an enclosure around its components.
The fill occupies its container minus the contents' outlines. The holes are the outlines of
the outermost regions of the contents, and those regions are identified in the resolved
contents. Each region of the contents lies within the container, by `⊆`. The placed fill
follows its contents in `regions`.

# Returns

- The pair of the resolved contents and the outline of the fill.
"""
function resolve(outline::Union{EmptyBoundary, AbstractShape}, fill::Region{T},
        contents::Union{
            AbstractCablePart, Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}},
        tables::NamedTuple) where {T <: Real}
    container = resolve(outline, fill.primitive)
    (; regions, outermost) = tables
    start = length(regions)
    resolved = resolve(outline, contents, tables)::Pair{<:Any, <:AbstractShape}
    # Inference knows the outline of each region only as an `AbstractShape{T}`. A direct
    # call makes Julia compile `validate` for those abstract types. That code calls
    # functions of Base, such as `float`, on numbers of abstract type. A package such as
    # StaticArrays or Makie adds methods to them, and Julia then discards that code and its
    # precompiled copy. Julia infers no call of a function read from a `Ref{Any}`, so it
    # compiles `validate` at run time for the concrete types alone. `test/workload.jl` fails
    # on a recompiled method of the package.
    for index in (start + 1):length(regions)
        Ref{Any}(validate)[](regions[index].shape, fill, container)
    end
    holes = AbstractShape{eltype(container)}[boundary(regions[k].shape)
                                             for k in (start + 1):length(regions)
                                             if outermost[k]]
    push!(regions, CablePart(fill, PerforatedShape(container, holes)))
    push!(fill!(outermost, false), true)
    return Pair{Any, AbstractShape{T}}(resolved.first, boundary(container))
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, group::Group{T},
        tables::NamedTuple) where {T <: Real}
    start = length(tables.regions)
    resolved = resolve(outline, group.fill, group.contents, tables)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        validate(Group(last(tables.regions), resolved.first::AbstractCablePart{T}),
            tables, start),
        resolved.second)
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, enclosure::Enclosure{T},
        tables::NamedTuple) where {T <: Real}
    resolved = resolve(outline, enclosure.fill, enclosure.components, tables)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        Enclosure(last(tables.regions),
            resolved.first::Union{
                Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}},
                Repeat{T}, Lay{T}}),
        resolved.second)
end

# A group is the primitives of one conductor or of one dielectric layer. The terminal of a
# conductor stands around its group, and a group contains no terminal.
function validate(group::Group, tables::NamedTuple, start::Int)
    names = Symbol[row.name for row in tables.terminals if any(>(start), row.regions)]
    isempty(names) || throw(ArgumentError(
        "the group :$(group.fill.source.tag) contains the terminal :$(first(names)); " *
        "a Group is the primitives of one conductor, and its Terminal stands around it, " *
        "as Terminal(:$(first(names)), Group(fill, contents))"))
    return group
end

# The outline of a resolved part is that of its outermost region, and that of an enclosure is
# the outline of its fill. The copies of a strand lie in the circle about the center that
# contains them.
boundary(placed::CablePart) = boundary(placed.shape)
function boundary(region::Region{T, <:AbstractPrimitive{T}}) where {T <: Real}
    boundary(region.primitive)
end
boundary(stack::Stack) = boundary(last(stack.items))
boundary(terminal::Terminal) = boundary(terminal.part)
boundary(lay::Lay) = boundary(lay.part)
boundary(group::Group{T, <:CablePart{T}}) where {T <: Real} = boundary(group.fill.shape)
boundary(enclosure::Enclosure) = boundary(enclosure.fill)
boundary(assembly::Assembly) = boundary(last(assembly.parts))
function boundary(repeat::Repeat{
        T, <:AbstractVector{Placement{T}}, <:CablePart{T}}) where {T <: Real}
    return Circular(maximum(at -> support(resolve(at, repeat.part.shape)), repeat.pattern))
end

# A part equals another of its node when their fields are equal, and equal parts have one
# hash.
function Base.:(==)(a::Region, b::Region)
    return a.tag == b.tag && a.primitive == b.primitive && a.material == b.material
end
Base.:(==)(a::CablePart, b::CablePart) = a.source == b.source && a.shape == b.shape
Base.:(==)(a::Stack, b::Stack) = a.items == b.items
Base.:(==)(a::Terminal, b::Terminal) = a.name == b.name && a.part == b.part
Base.:(==)(a::Repeat, b::Repeat) = a.pattern == b.pattern && a.part == b.part
Base.:(==)(a::Assembly, b::Assembly) = a.parts == b.parts
Base.:(==)(a::Lay, b::Lay) = a.helix == b.helix && a.part == b.part
Base.:(==)(a::Group, b::Group) = a.fill == b.fill && a.contents == b.contents
function Base.:(==)(a::Enclosure, b::Enclosure)
    return a.fill == b.fill && a.components == b.components
end
function Base.hash(region::Region, h::UInt)
    return hash(region.material, hash(region.primitive, hash(region.tag, hash(:Region, h))))
end
function Base.hash(placed::CablePart, h::UInt)
    return hash(placed.shape, hash(placed.source, hash(:CablePart, h)))
end
Base.hash(stack::Stack, h::UInt) = hash(stack.items, hash(:Stack, h))
function Base.hash(terminal::Terminal, h::UInt)
    return hash(terminal.part, hash(terminal.name, hash(:Terminal, h)))
end
function Base.hash(repeat::Repeat, h::UInt)
    return hash(repeat.part, hash(repeat.pattern, hash(:Repeat, h)))
end
Base.hash(assembly::Assembly, h::UInt) = hash(assembly.parts, hash(:Assembly, h))
Base.hash(lay::Lay, h::UInt) = hash(lay.part, hash(lay.helix, hash(:Lay, h)))
function Base.hash(group::Group, h::UInt)
    return hash(group.contents, hash(group.fill, hash(:Group, h)))
end
function Base.hash(enclosure::Enclosure, h::UInt)
    return hash(enclosure.components, hash(enclosure.fill, hash(:Enclosure, h)))
end

# A region is empty when its cross-section has no width. The declaration of a placed region
# says so for it, and the fill of a group for the group. A terminal is empty when its part
# is, and a stack when each of its parts is. An enclosure, an assembly, a repeat or a lay is
# never empty.
Base.isempty(region::Region) = isempty(region.primitive)
Base.isempty(placed::CablePart) = isempty(placed.source)
Base.isempty(stack::Stack) = all(isempty, stack.items)
Base.isempty(terminal::Terminal) = isempty(terminal.part)
Base.isempty(group::Group) = isempty(group.fill)
Base.isempty(::Union{Enclosure, Assembly, Repeat, Lay}) = false

# `foreach` calls `f` on each region of a part, from the inside out. A repeat gives the
# region of its part once for each copy. The contents of a group and the components of an
# enclosure, in their order, come before their fill.
Base.foreach(f, region::Region) = f(region)
Base.foreach(f, placed::CablePart) = f(placed)
Base.foreach(f, stack::Stack) = foreach(item -> foreach(f, item), stack.items)
Base.foreach(f, assembly::Assembly) = foreach(part -> foreach(f, part), assembly.parts)
Base.foreach(f, terminal::Terminal) = foreach(f, terminal.part)
Base.foreach(f, lay::Lay) = foreach(f, lay.part)
function Base.foreach(f, repeat::Repeat{
        T, <:AbstractVector{Placement{T}}}) where {T <: Real}
    return foreach(at -> foreach(f, repeat.part), repeat.pattern)
end
function Base.foreach(f, group::Group{T, <:CablePart{T}}) where {T <: Real}
    foreach(f, group.contents)
    return foreach(f, group.fill)
end
function Base.foreach(f, enclosure::Enclosure{T, <:CablePart{T}}) where {T <: Real}
    foreach(f, enclosure.components)
    return foreach(f, enclosure.fill)
end
function Base.foreach(f,
        enclosure::Enclosure{T, <:CablePart{T},
            <:Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}}}) where {T <: Real}
    foreach(component -> foreach(f, component.second), enclosure.components)
    return foreach(f, enclosure.fill)
end

function Base.map(f::F, region::Region) where {F}
    return Region(region.tag, map(f, region.primitive), map(f, region.material))
end
function Base.map(f::F, placed::CablePart) where {F}
    return CablePart(map(f, placed.source), map(f, placed.shape))
end
function Base.map(f::F, stack::Stack) where {F}
    items = [map(f, item) for item in stack.items]
    T = mapreduce(eltype, promote_type, items)
    return Stack{T}(AbstractCablePart{T}[item for item in items])
end
function Base.map(f::F, terminal::Terminal) where {F}
    Terminal(terminal.name, map(f, terminal.part))
end
function Base.map(f::F, repeat::Repeat) where {F}
    return Repeat(map(f, repeat.pattern), map(f, repeat.part))
end
function Base.map(f::F, repeat::Repeat{
        T, <:AbstractVector{Placement{T}}}) where {T <: Real, F}
    return Repeat([map(f, at) for at in repeat.pattern], map(f, repeat.part))
end
function Base.map(f::F, assembly::Assembly) where {F}
    parts = [map(f, part) for part in assembly.parts]
    T = mapreduce(eltype, promote_type, parts)
    return Assembly{T}(AbstractCablePart{T}[part for part in parts])
end
Base.map(f::F, lay::Lay) where {F} = Lay(map(f, lay.helix), map(f, lay.part))
Base.map(f::F, group::Group) where {F} = Group(map(f, group.fill), map(f, group.contents))
function Base.map(f::F, enclosure::Enclosure) where {F}
    return Enclosure(map(f, enclosure.fill), map(f, enclosure.components))
end
# `map` of an enclosure of placed parts maps `f` over the placement and the part of each.
function Base.map(f::F,
        enclosure::Enclosure{T, <:Union{Region{T}, CablePart{T}},
            <:Tuple{Vararg{Pair{Placement{T}, <:AbstractCablePart{T}}}}}) where {
        T <: Real, F}
    return Enclosure(map(f, enclosure.fill),
        map(component -> map(f, component.first) => map(f, component.second),
            enclosure.components))
end
