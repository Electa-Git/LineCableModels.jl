"""
$(TYPEDEF)

Supertype of the declared parts of a cable: a region, or a node that layers, names, repeats,
lays, groups or encloses parts.
"""
abstract type AbstractCablePart end

"Type of a material of the class `:conductor`, in any number type."
const CONDUCTOR = Material{<:Real, :conductor}

"""
$(TYPEDEF)

Declare a part of one material in one cross-section.

$(TYPEDFIELDS)
"""
struct Region{P <: Union{AbstractPrimitive, Offset}, M <: Material} <: AbstractCablePart
    "Name of the region within the cable."
    tag::Symbol
    "Declared cross-section: a primitive, or an offset from the outline of the part inside."
    primitive::P
    "Material of the region. Its class tells whether the region conducts."
    material::M
    function Region(tag::Symbol, primitive::P,
            material::M) where {P <: Union{AbstractPrimitive, Offset}, M <: Material}
        return new{P, M}(tag, primitive, material)
    end
end

"""
$(TYPEDEF)

Represent one region as a cable or a system places it: its declaration and its resolved
cross-section. It is the leaf of a resolved part.

$(TYPEDFIELDS)
"""
struct CablePart{R <: Region, S <: AbstractShape} <: AbstractCablePart
    "Declared region."
    source::R
    "Resolved cross-section in the frame of the part, the cable or the system that places the region."
    shape::S
    function CablePart(source::R, shape::S) where {R <: Region, S <: AbstractShape}
        return new{R, S}(source, shape)
    end
end

"""
$(TYPEDSIGNATURES)

Declare the region of the cross-section `S` that stands for a conductor of the resistance
`R` per unit length and the geometric mean radius `g`. Its material is the
[`equivalent_material`](@ref) of `S` for `R` and `g`.

# Arguments

- `tag`: name of the region within the cable.
- `S`: cross-section of the region.
- `R`: resistance of the conductor at `T0` \\[Ω/m\\].
- `g`: geometric mean radius of the conductor \\[m\\].
- `T0`: reference temperature of the resistance \\[°C\\].
- `alpha`: temperature coefficient of the resistance \\[1/°C\\].
"""
function Region(tag::Symbol, S::AbstractPrimitive, R::Real, g::Real, T0::Real, alpha::Real)
    return Region(tag, S, equivalent_material(S, R, g, T0, alpha))
end

# A region resolves its primitive against the outline of the parts inside it. Each part adds
# the regions that it places to `regions`, in the frame that it resolves in. It returns its
# resolved part and its outline as a pair.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, region::Region,
        regions::Vector{CablePart})
    shape = resolve(outline, region.primitive)
    push!(regions, CablePart(region, shape))
    return Pair{AbstractCablePart, AbstractShape}(last(regions), boundary(shape))
end
# A resolved part resolves again as its declaration.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, placed::CablePart,
        regions::Vector{CablePart})
    return resolve(outline, placed.source, regions)
end

# An offset is a distance from the outline of the part before it in its stack, and a first
# part has none. The fill of a first group or enclosure is such a region.
function resolve(::EmptyBoundary, region::Region{<:Offset}, ::Vector{CablePart})
    throw(ArgumentError(
        "the region :$(region.tag) declares an Offset from the outline of the part before it in its stack, " *
        "and a first part has none; a first part declares its cross-section as a primitive, such as a Circle"))
end
function resolve(outline::EmptyBoundary, fill::Region{<:Offset}, ::AbstractCablePart,
        regions::Vector{CablePart})
    return resolve(outline, fill, regions)
end

# The placed region with its cross-section in `T`: itself when the cross-section is in `T`,
# and a conversion otherwise. A perforated cross-section always converts, so that its holes are
# a vector of `AbstractShape{T}` whatever they are.
function CablePart(::Type{T},
        placed::CablePart{<:Region, <:AbstractShape{T}}) where {T <: Real}
    return placed
end
function CablePart(::Type{T}, placed::CablePart) where {T <: Real}
    return CablePart(placed.source, map(x -> convert(T, x), placed.shape))
end
function CablePart(::Type{T},
        placed::CablePart{<:Region, <:PerforatedShape{T}}) where {T <: Real}
    return CablePart(placed.source, map(x -> convert(T, x), placed.shape))
end

# A leaf of the resolved part takes the next placed region of the cable. A conductive leaf
# also lists the number of its region in `rows.conductive`.
function resolve(rows::NamedTuple, scope::Vector{Int}, ::CablePart)
    push!(rows.regions, rows.placed[length(rows.regions) + 1])
    return rows
end
function resolve(rows::NamedTuple, scope::Vector{Int},
        ::CablePart{<:Region{<:Union{AbstractPrimitive, Offset}, <:CONDUCTOR}})
    push!(rows.regions, rows.placed[length(rows.regions) + 1])
    push!(rows.conductive, length(rows.regions))
    return rows
end

"""
$(TYPEDEF)

Layer parts outward. Each part resolves against the outline of the parts inside it.

$(TYPEDFIELDS)
"""
struct Stack{V <: AbstractVector{<:AbstractCablePart}} <: AbstractCablePart
    "Parts from the inside out."
    items::V
    function Stack(items::V) where {V <: AbstractVector{<:AbstractCablePart}}
        return validate(new{V}(items))
    end
end

"""
$(TYPEDSIGNATURES)

Layer `items` outward, from the inside out.

# Errors

- Throws `ArgumentError` when no part is given.
"""
Stack(items::AbstractCablePart...) = Stack(AbstractCablePart[items...])

function validate(stack::Stack)
    isempty(stack.items) && throw(ArgumentError("Stack.items must hold at least one part"))
    return stack
end

# Each part of a stack resolves against the outline of the parts inside it. A stack inside
# the stack gives its parts to it in their order, and so does the stack of a terminal with
# its layers. The resolved stack contains no stack.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, stack::Stack,
        regions::Vector{CablePart})
    items = AbstractCablePart[]
    for item in stack.items
        resolved = resolve(outline, item, regions)
        push!(items, resolved.first)
        outline = resolved.second
    end
    k = findfirst(item -> item isa Stack, items)
    while k !== nothing
        splice!(items, k, items[k].items)
        k = findfirst(item -> item isa Stack, items)
    end
    return Pair{AbstractCablePart, AbstractShape}(Stack(items), outline)
end

function resolve(rows::NamedTuple, scope::Vector{Int}, stack::Stack)
    foreach(item -> resolve(rows, scope, item), stack.items)
    return rows
end

"""
$(TYPEDEF)

Assign the conductive regions of a part to one terminal, which its name identifies within
its scope. The regions of one terminal form one node of the circuit. A terminal around a part
takes the conductive regions of every terminal inside it, the copies of a repeat included,
and the parts of one name in one scope share one terminal.

A terminal can list the dielectric layers of its conductor with it, in a [`Stack`](@ref).
The design resolves each declaration to one form. The conductive parts of the terminal that
follow one another are its conductor, and the resolved terminal contains them alone. Each
dielectric part resolves as a layer of the stack around the terminal. A terminal contains a
conductive region.

$(TYPEDFIELDS)
"""
struct Terminal{P <: AbstractCablePart} <: AbstractCablePart
    "Name that identifies the terminal within its scope."
    name::Symbol
    "Part whose conductive regions belong to the terminal."
    part::P
    function Terminal(name::Symbol, part::P) where {P <: AbstractCablePart}
        return new{P}(name, part)
    end
end

# A terminal around one part resolves to itself around the resolved part.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, terminal::Terminal,
        regions::Vector{CablePart})
    resolved = resolve(outline, terminal.part, regions)
    return Pair{AbstractCablePart, AbstractShape}(
        Terminal(terminal.name, resolved.first), resolved.second)
end

# The parts of a terminal around a stack resolve as those of a stack do. Its conductive
# parts that follow one another are one conductor, and the resolved terminal contains them
# alone: one part, or their stack. A dielectric part of the terminal is a layer beside the
# terminal, in its place. The terminal then resolves to the stack of its conductor and its
# layers. Conductive parts with a dielectric part between them resolve to one terminal of
# the name on each side of it.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        terminal::Terminal{<:Union{Stack, Terminal}}, regions::Vector{CablePart})
    items, metal = AbstractCablePart[], Bool[]
    outline = resolve(items, metal, outline, terminal.part, regions)
    any(metal) || throw(ArgumentError(
        "the terminal :$(terminal.name) does not contain a conductive region"))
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
            items[n] = Terminal(
                terminal.name, start == k ? items[k] : Stack(items[start:k]))
        end
    end
    resize!(items, n)
    return Pair{AbstractCablePart, AbstractShape}(
        n == 1 ? first(items) : Stack(items), outline)
end

# The parts of a terminal, resolved in their order into `items`. `metal` says of each
# whether it places a conductive region. A stack inside the terminal gives its parts, and a
# terminal inside it gives the parts of its own to the terminal around it. The type of a
# region says whether it conducts. Each method returns the outline around its parts.
function resolve(items::Vector{AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, stack::Stack,
        regions::Vector{CablePart})
    for item in stack.items
        outline = resolve(items, metal, outline, item, regions)
    end
    return outline
end
function resolve(items::Vector{AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, terminal::Terminal,
        regions::Vector{CablePart})
    return resolve(items, metal, outline, terminal.part, regions)
end
function resolve(items::Vector{AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, region::Region,
        regions::Vector{CablePart})
    resolved = resolve(outline, region, regions)
    push!(items, resolved.first)
    push!(metal, false)
    return resolved.second
end
function resolve(items::Vector{AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape},
        region::Region{<:Union{AbstractPrimitive, Offset}, <:CONDUCTOR},
        regions::Vector{CablePart})
    resolved = resolve(outline, region, regions)
    push!(items, resolved.first)
    push!(metal, true)
    return resolved.second
end
function resolve(items::Vector{AbstractCablePart}, metal::Vector{Bool},
        outline::Union{EmptyBoundary, AbstractShape}, part::AbstractCablePart,
        regions::Vector{CablePart})
    start = length(regions)
    resolved = resolve(outline, part, regions)
    push!(items, resolved.first)
    push!(metal,
        findfirst(placed -> placed.source.material isa CONDUCTOR,
            view(regions, (start + 1):length(regions))) !== nothing)
    return resolved.second
end

# A terminal contains a conductive region. The conductive regions of the part leave every
# terminal inside it and join the terminal of its name in the scope of the part. A terminal
# inside it, left without regions, has no row. The scope of a row lists the numbers of the
# sub-cables that contain its terminal, below the cable itself.
function resolve(rows::NamedTuple, scope::Vector{Int}, terminal::Terminal)
    start = length(rows.regions)
    resolve(rows, scope, terminal.part)
    conductive = rows.conductive[searchsortedfirst(rows.conductive, start + 1):end]
    name = terminal.name
    isempty(conductive) && throw(ArgumentError(
        "the terminal :$name does not contain a conductive region"))
    own = scope[2:end]
    named = Int[index
                for row in rows.terminals
                if row.name == name && row.scope == own
                for index in row.regions]
    others = NamedTuple[(name = row.name, scope = row.scope,
                            regions = setdiff(row.regions, conductive))
                        for row in rows.terminals
                        if !(row.name == name && row.scope == own)]
    kept = NamedTuple[others;
                      (name = name, scope = own,
                          regions = sort!(union(named, conductive)))]
    append!(empty!(rows.terminals),
        sort!(NamedTuple[row for row in kept if !isempty(row.regions)];
            by = row -> first(row.regions)))
    return rows
end

"""
$(TYPEDEF)

Repeat a part at the placements of a pattern. The part is declared in its own frame, and the
pattern places each copy about the center of the enclosing part. A repeated region is a
strand, and the pattern bends a rectangular strand into an annular sector of the same area
on its course. Each copy is a scope: the terminals declared in the part are distinct
terminals in every copy. A copy of a part other than a region is a sub-cable of the design.
The outline of the copies is the circle about the center that contains them.

A resolved repeat keeps one copy in its own frame. Its pattern then lists the placements of
the copies.

$(TYPEDFIELDS)
"""
struct Repeat{P <: Union{AbstractLayoutPattern, AbstractVector{<:Placement}},
    R <: AbstractCablePart} <: AbstractCablePart
    "Pattern that places the copies, or the placements themselves in a resolved repeat."
    pattern::P
    "Part that the pattern copies."
    part::R
    function Repeat(pattern::P,
            part::R) where {
            P <: Union{AbstractLayoutPattern, AbstractVector{<:Placement}},
            R <: AbstractCablePart}
        return new{P, R}(pattern, part)
    end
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
        repeat::Repeat{<:AbstractLayoutPattern, <:Region}, regions::Vector{CablePart})
    course = placements(resolve(outline, repeat.pattern, repeat.part.primitive),
        repeat.part.primitive)
    shapes = [validate(resolve(at, course.shape), repeat, outline)
              for at in course.placements]
    append!(regions, [CablePart(repeat.part, shape) for shape in shapes])
    return Pair{AbstractCablePart, AbstractShape}(
        Repeat(course.placements, CablePart(repeat.part, course.shape)),
        Circle(maximum(support, shapes)))
end

# The pattern places a composite part by its outline. The part resolves once, in its own
# frame, and every region of every copy lies outside the part inside the repeat.
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        repeat::Repeat{<:AbstractLayoutPattern}, regions::Vector{CablePart})
    inner = CablePart[]
    resolved = resolve(EmptyBoundary(), repeat.part, inner)
    course = placements(resolve(outline, repeat.pattern, resolved.second), resolved.second)
    copies = [CablePart(placed.source,
                  validate(resolve(at, placed.shape), repeat, outline))
              for at in course.placements for placed in inner]
    append!(regions, copies)
    return Pair{AbstractCablePart, AbstractShape}(
        Repeat(course.placements, resolved.first),
        Circle(maximum(placed -> support(placed.shape), copies)))
end

# Each copy of a strand is a region of the sub-cable around the repeat.
function resolve(rows::NamedTuple, scope::Vector{Int},
        repeat::Repeat{<:AbstractVector{<:Placement}, <:CablePart})
    start = length(rows.regions)
    foreach(at -> resolve(rows, scope, repeat.part), repeat.pattern)
    push!(rows.repeats,
        (placements = repeat.pattern,
            copies = [index:index for index in (start + 1):length(rows.regions)]))
    return rows
end

# Each copy of a composite part is a sub-cable. The row of the repeat precedes those of its
# copies.
function resolve(rows::NamedTuple, scope::Vector{Int},
        repeat::Repeat{<:AbstractVector{<:Placement}})
    copies = UnitRange{Int}[]
    push!(rows.repeats, (placements = repeat.pattern, copies = copies))
    for at in repeat.pattern
        start = length(rows.regions)
        resolve(rows, scope, at => repeat.part)
        push!(copies, (start + 1):length(rows.regions))
    end
    return rows
end

# A component at its placement is a sub-cable, with the next number of `rows.scopes`. The
# terminals declared in it take that number as their innermost scope. The component lists
# its rows in its own frame. The placement then puts the repeats inside it in the enclosing
# frame.
function resolve(rows::NamedTuple, scope::Vector{Int},
        member::Pair{<:Placement, <:AbstractCablePart})
    at, part = member
    push!(rows.scopes, length(rows.scopes) + 1)
    repeats = length(rows.repeats)
    resolve(rows, [scope; last(rows.scopes)], part)
    for index in (repeats + 1):length(rows.repeats)
        nested = rows.repeats[index]
        rows.repeats[index] = (
            placements = [at * placement for placement in nested.placements],
            copies = nested.copies)
    end
    return rows
end

"""
$(TYPEDEF)

Describe one unit of cable: its parts from the inside out, in its own frame. A single-core
cable is one assembly. A cable of several cores in one filler under one jacket is one
assembly too. Each of its cores is a [`Stack`](@ref) in that filler. Each design is one
assembly, which [`build`](@ref) makes from the parts of the design. A cable that lies apart
from others inside an [`Enclosure`](@ref), such as a cable of a pipe, is an assembly among
its components.

The parts of an assembly resolve as those of a stack do.

$(TYPEDFIELDS)
"""
struct Assembly{V <: AbstractVector{<:AbstractCablePart}} <: AbstractCablePart
    "Parts of the cable, from the inside out."
    parts::V
    function Assembly(parts::V) where {V <: AbstractVector{<:AbstractCablePart}}
        return validate(new{V}(parts))
    end
end

"""
$(TYPEDSIGNATURES)

Describe the cable of `parts`, from the inside out.

# Errors

- Throws `ArgumentError` when `parts` is empty.
"""
Assembly(parts::AbstractCablePart...) = Assembly(AbstractCablePart[parts...])

function validate(assembly::Assembly)
    isempty(assembly.parts) &&
        throw(ArgumentError("Assembly.parts must hold at least one part"))
    return assembly
end

# An assembly resolves as the stack of its parts.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, assembly::Assembly,
        regions::Vector{CablePart})
    resolved = resolve(outline, Stack(assembly.parts), regions)
    return Pair{AbstractCablePart, AbstractShape}(
        Assembly(resolved.first.items), resolved.second)
end

function resolve(rows::NamedTuple, scope::Vector{Int}, assembly::Assembly)
    foreach(part -> resolve(rows, scope, part), assembly.parts)
    return rows
end

# A component of an enclosure lies apart from its other components when there is no part
# inside the enclosure.
function validate(shape::AbstractShape,
        ::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, circle::Circle,
        others::AbstractVector, ::EmptyBoundary)
    shape ⊆ PerforatedShape(circle, others) || throw(DomainError(shape,
        "a component of an enclosure must not overlap another component or the part inside the enclosure"))
    return shape
end

# A component lies apart from the other components and the part inside the enclosure.
function validate(shape::AbstractShape,
        ::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, circle::Circle,
        others::AbstractVector, inner::AbstractShape)
    T = eltype(circle)
    shape ⊆ PerforatedShape(circle, AbstractShape{T}[inner; others]) ||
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
        regions::Vector{CablePart})
    inner = [CablePart[] for component in components]
    resolved = [resolve(EmptyBoundary(), part, own)
                for ((at, part), own) in zip(components, inner)]
    outlines = [resolve(component.first, part.second)
                for (component, part) in zip(components, resolved)]
    copies = [CablePart(placed.source, resolve(at, placed.shape))
              for ((at, part), own) in zip(components, inner) for placed in own]
    circle = Circle(maximum(placed -> support(placed.shape), copies))
    T = eltype(circle)
    for (k, shape) in enumerate(outlines)
        others = AbstractShape{T}[other for (j, other) in enumerate(outlines) if j != k]
        validate(shape, components, circle, others, outline)
    end
    append!(regions, copies)
    return Pair{Any, AbstractShape}(
        Tuple(component.first => part.first
        for (component, part) in zip(components, resolved)),
        circle)
end

function resolve(rows::NamedTuple, scope::Vector{Int},
        components::Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}})
    foreach(component -> resolve(rows, scope, component), components)
    return rows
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

A lay over one region is a conductor that [`flatten`](@ref) reduced. Its region stands for
laid metal, and the helix gives the turns of its current per unit length. A helix that a
lay ratio or a lay angle declares gives them at the outer radius of the region.

$(TYPEDFIELDS)
"""
struct Lay{H <: Helix, R <: Union{Repeat, Region, CablePart}} <: AbstractCablePart
    "Helix that the copies follow."
    helix::H
    "Repeat whose copies the helix lays, or the one region of a flattened conductor."
    part::R
    function Lay(helix::H,
            part::R) where {H <: Helix, R <: Union{Repeat, Region, CablePart}}
        return new{H, R}(helix, part)
    end
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, lay::Lay,
        regions::Vector{CablePart})
    resolved = resolve(outline, lay.part, regions)
    return Pair{AbstractCablePart, AbstractShape}(Lay(lay.helix, resolved.first), resolved.second)
end

# A lay adds the rows of its part.
resolve(rows::NamedTuple, scope::Vector{Int}, lay::Lay) = resolve(rows, scope, lay.part)

"""
$(TYPEDEF)

Gather the primitives of one conductor, or of one dielectric layer, in a container and fill
the space between them with a material. The [`Terminal`](@ref) of a conductor stands around
its group, and a group contains no terminal. The fill region declares the container as its
primitive. The primitive is the container itself, or an offset from the outline of the part
before the group in its stack. The fill takes the container without the outlines of the
outermost regions of its contents, those that lie inside no other content's outline. The
design refuses an empty hollow inside such an outline as a gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
group, and `⊆` tests whether each content lies within it.

$(TYPEDFIELDS)
"""
struct Group{F <: Union{Region, CablePart}, C <: AbstractCablePart} <:
       AbstractCablePart
    "Region of the fill material, whose primitive declares the container."
    fill::F
    "Primitives inside the container."
    contents::C
    function Group(fill::F,
            contents::C) where {F <: Union{Region, CablePart}, C <: AbstractCablePart}
        return new{F, C}(fill, contents)
    end
end

"""
$(TYPEDEF)

Contain components in a filler, such as the cores of a cable or the cables of a pipe. Each
component is a part in its own frame at its [`Placement`](@ref) in the frame of the
enclosure, as `Placement(x, y) => part`. A core of the cable around the enclosure is a
[`Stack`](@ref), and a cable that lies apart from the others is an [`Assembly`](@ref). A
[`Repeat`](@ref) of a part, laid or straight, gives one component for each copy. Each
component is a scope: the terminals declared in it are distinct terminals of the design.
The components lie apart from each other and outside the part inside the enclosure.

The fill region declares the container as its primitive. The primitive is the container
itself, or an offset from the outline of the part before the enclosure in its stack. The
fill takes the container without the outlines of the outermost regions of its components,
those that lie inside no other outline. The design refuses an empty hollow inside such an
outline as a gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
enclosure, and `⊆` tests whether each component lies within it.

$(TYPEDFIELDS)
"""
struct Enclosure{F <: Union{Region, CablePart},
    C <: Union{Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, Repeat, Lay}} <:
       AbstractCablePart
    "Region of the fill material, whose primitive declares the container."
    fill::F
    "Components inside the container: placed parts, or the repeat that places its copies."
    components::C
    function Enclosure(fill::F,
            components::C) where {F <: Union{Region, CablePart},
            C <: Union{Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}, Repeat, Lay}}
        return new{F, C}(fill, components)
    end
end

"""
$(TYPEDSIGNATURES)

Contain the placed parts `components` in the filler of the region `fill`.
"""
function Enclosure(fill::Union{Region, CablePart},
        components::Pair{<:Placement, <:AbstractCablePart}...)
    return Enclosure(fill, components)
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
The fill takes its container minus the contents' outlines. The holes are the outlines of
the outermost regions of the contents, and the resolved contents say which regions those
are. Each region of the contents lies within the container, by `⊆`. The placed fill joins
`regions` after its contents.

# Returns

- The pair of the resolved contents and the outline of the fill.
"""
function resolve(outline::Union{EmptyBoundary, AbstractShape}, fill::Region,
        contents::Union{
            AbstractCablePart, Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}}, regions::Vector{CablePart})
    container = resolve(outline, fill.primitive)
    start = length(regions)
    resolved = resolve(outline, contents, regions)
    for index in (start + 1):length(regions)
        validate(regions[index].shape, fill, container)
    end
    holes = [boundary(regions[start + k].shape)
             for k in findall(resolve(Bool[], resolved.first))]
    push!(regions, CablePart(fill, PerforatedShape(container, holes)))
    return Pair{Any, AbstractShape}(resolved.first, boundary(container))
end
# A resolved fill resolves again as its declaration.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, fill::CablePart,
        contents::Union{
            AbstractCablePart, Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}}, regions::Vector{CablePart})
    return resolve(outline, fill.source, contents, regions)
end

# A resolved part says which of its regions are outermost, inside no other region of the
# part. `outermost` takes one value per region, in the order of the regions. A region, a
# group and an enclosure contain the parts inside them in their stack. The copies of a
# repeat and the components of an enclosure lie beside those parts.
resolve(outermost::Vector{Bool}, ::CablePart) = push!(fill!(outermost, false), true)
function resolve(outermost::Vector{Bool}, group::Group{<:CablePart})
    resolve(outermost, group.contents)
    return push!(fill!(outermost, false), true)
end
function resolve(outermost::Vector{Bool}, enclosure::Enclosure{<:CablePart})
    resolve(outermost, enclosure.components)
    return push!(fill!(outermost, false), true)
end
function resolve(outermost::Vector{Bool}, stack::Stack)
    foreach(item -> resolve(outermost, item), stack.items)
    return outermost
end
function resolve(outermost::Vector{Bool}, assembly::Assembly)
    foreach(part -> resolve(outermost, part), assembly.parts)
    return outermost
end
resolve(outermost::Vector{Bool}, terminal::Terminal) = resolve(outermost, terminal.part)
resolve(outermost::Vector{Bool}, lay::Lay) = resolve(outermost, lay.part)
function resolve(outermost::Vector{Bool}, repeat::Repeat{<:AbstractVector{<:Placement}})
    own = resolve(Bool[], repeat.part)
    foreach(at -> append!(outermost, own), repeat.pattern)
    return outermost
end
function resolve(outermost::Vector{Bool}, components::Tuple{Vararg{Pair{
        <:Placement, <:AbstractCablePart}}})
    foreach(
        component -> append!(outermost, resolve(Bool[], component.second)), components)
    return outermost
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, group::Group,
        regions::Vector{CablePart})
    resolved = resolve(outline, group.fill, group.contents, regions)
    return Pair{AbstractCablePart, AbstractShape}(Group(last(regions), resolved.first), resolved.second)
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, enclosure::Enclosure,
        regions::Vector{CablePart})
    resolved = resolve(outline, enclosure.fill, enclosure.components, regions)
    return Pair{AbstractCablePart, AbstractShape}(
        Enclosure(last(regions), resolved.first), resolved.second)
end

# The fill is the region after its contents.
function resolve(rows::NamedTuple, scope::Vector{Int}, enclosure::Enclosure)
    resolve(rows, scope, enclosure.components)
    return resolve(rows, scope, enclosure.fill)
end
function resolve(rows::NamedTuple, scope::Vector{Int}, group::Group)
    start = length(rows.regions)
    resolve(rows, scope, group.contents)
    validate(group,
        Symbol[row.name for row in rows.terminals if any(>(start), row.regions)])
    return resolve(rows, scope, group.fill)
end

# A group is the primitives of one conductor or of one dielectric layer. The terminal of a
# conductor stands around its group, and a group contains no terminal.
function validate(group::Group, names::Vector{Symbol})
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
boundary(region::Region{<:AbstractPrimitive}) = boundary(region.primitive)
boundary(stack::Stack) = boundary(last(stack.items))
boundary(terminal::Terminal) = boundary(terminal.part)
boundary(lay::Lay) = boundary(lay.part)
boundary(group::Group{<:CablePart}) = boundary(group.fill.shape)
boundary(enclosure::Enclosure) = boundary(enclosure.fill)
boundary(assembly::Assembly) = boundary(last(assembly.parts))
function boundary(repeat::Repeat{<:AbstractVector{<:Placement}, <:CablePart})
    return Circle(maximum(at -> support(resolve(at, repeat.part.shape)), repeat.pattern))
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

# A region is empty when its cross-section has no width. An enclosure or an assembly is
# never empty.
Base.isempty(region::Region) = isempty(region.primitive)
Base.isempty(::Union{Enclosure, Assembly}) = false

# `foreach` calls `f` on each region of a part, from the inside out. A repeat gives the
# region of its part once for each copy, and a group its contents before its fill.
Base.foreach(f, region::Region) = f(region)
Base.foreach(f, placed::CablePart) = f(placed)
Base.foreach(f, stack::Stack) = foreach(item -> foreach(f, item), stack.items)
Base.foreach(f, assembly::Assembly) = foreach(part -> foreach(f, part), assembly.parts)
Base.foreach(f, terminal::Terminal) = foreach(f, terminal.part)
Base.foreach(f, lay::Lay) = foreach(f, lay.part)
function Base.foreach(f, repeat::Repeat{<:AbstractVector{<:Placement}})
    return foreach(at -> foreach(f, repeat.part), repeat.pattern)
end
function Base.foreach(f, group::Group{<:CablePart})
    foreach(f, group.contents)
    return foreach(f, group.fill)
end

# The strands of a resolved part are its conductive regions. Each lies in the frame `at`, with
# the overlength `ℓ` and the turns per unit length `N` of the lays above it, and carries its
# geometric mean radius `g`.
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real,
        placed::CablePart{<:Region{<:Union{AbstractPrimitive, Offset},
            <:CONDUCTOR}})
    push!(strands,
        (S = resolve(at, placed.shape), material = placed.source.material, ℓ = ℓ, N = N,
            g = gmr(placed.shape, placed.source.material.mu_r)))
    return strands
end
resolve(strands::Vector, ::Placement, ::Real, ::Real, ::CablePart) = strands

function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real, stack::Stack)
    foreach(item -> resolve(strands, at, ℓ, N, item), stack.items)
    return strands
end
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real, terminal::Terminal)
    return resolve(strands, at, ℓ, N, terminal.part)
end
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real, group::Group)
    return resolve(strands, at, ℓ, N, group.contents)
end

# The sub-cables of an enclosure or an assembly are no strands of one conductor.
function resolve(::Vector, ::Placement, ::Real, ::Real, part::Union{Enclosure, Assembly})
    throw(ArgumentError(
        "flatten reduces the conductive regions of one conductor; " *
        "a terminal around the sub-cables of a $(nameof(typeof(part))) is no such conductor"))
end

# The part of a repeat lists its conductive regions once, in its own frame, and each copy
# places them. The turns of the part are turns about its own axis. They count for a copy on
# the axis of the repeat, and a helix about another axis only lengthens its regions.
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real,
        repeat::Repeat{<:AbstractVector{<:Placement}})
    own = resolve(NamedTuple[], Placement(0, 0), one(ℓ), zero(N), repeat.part)
    for copy in repeat.pattern, strand in own

        push!(strands,
            (S = resolve(at * copy, strand.S), material = strand.material,
                ℓ = ℓ * strand.ℓ,
                N = N + (iszero(nominal(distance(copy))) ? strand.N : zero(strand.N)),
                g = strand.g))
    end
    return strands
end

# A lay over one region is a conductor that `flatten` reduced. The resistance of the region
# includes the overlength of its metal, and its helix adds the turns of its current.
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real,
        lay::Lay{<:Helix, <:CablePart})
    return resolve(strands, at, ℓ,
        N + inv(lay.helix.dir * pitch(lay.helix, support(lay.part.shape))), lay.part)
end

# A laid member follows the helix at the lay radius `r` of the centroid of its outline, and
# so does each of its regions. The overlengths of nested lays multiply. The turns of the lay
# add to the turns of the member for a copy on the axis of the lay. Elsewhere the turns of
# the member are turns about another axis and do not count.
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real,
        lay::Lay{<:Helix, <:Repeat{<:AbstractVector{<:Placement}}})
    own = resolve(NamedTuple[], Placement(0, 0), one(ℓ), zero(N), lay.part.part)
    c = centroid(boundary(lay.part.part))
    for copy in lay.part.pattern, strand in own

        r = distance(copy(c))
        push!(strands,
            (S = resolve(at * copy, strand.S), material = strand.material,
                ℓ = ℓ * overlength(lay.helix, r) * strand.ℓ,
                N = N + inv(lay.helix.dir * pitch(lay.helix, r)) +
                    (iszero(nominal(distance(copy))) ? strand.N : zero(strand.N)),
                g = strand.g))
    end
    return strands
end

function Base.map(f, region::Region)
    return Region(region.tag, map(f, region.primitive), map(f, region.material))
end
function Base.map(f, placed::CablePart)
    return CablePart(map(f, placed.source), map(f, placed.shape))
end
Base.map(f, stack::Stack) = Stack(map.(f, stack.items))
Base.map(f, terminal::Terminal) = Terminal(terminal.name, map(f, terminal.part))
Base.map(f, repeat::Repeat) = Repeat(map(f, repeat.pattern), map(f, repeat.part))
function Base.map(f, repeat::Repeat{<:AbstractVector{<:Placement}})
    return Repeat([map(f, at) for at in repeat.pattern], map(f, repeat.part))
end
Base.map(f, assembly::Assembly) = Assembly(map.(f, assembly.parts))
Base.map(f, lay::Lay) = Lay(map(f, lay.helix), map(f, lay.part))
Base.map(f, group::Group) = Group(map(f, group.fill), map(f, group.contents))
function Base.map(f, enclosure::Enclosure)
    return Enclosure(map(f, enclosure.fill), map(f, enclosure.components))
end
# `map` of an enclosure of placed parts maps `f` over the placement and the part of each.
function Base.map(f, enclosure::Enclosure{<:Union{Region, CablePart}, <:Tuple})
    return Enclosure(map(f, enclosure.fill),
        map(component -> map(f, component.first) => map(f, component.second),
            enclosure.components))
end
