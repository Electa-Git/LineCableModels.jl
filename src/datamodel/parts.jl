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
`R` per unit length and the geometric mean radius `g`. Its material has the resistivity
``R A(S)``, where ``A(S)`` is the area of `S`, and the relative permeability that gives
``S`` the radius ``g``:

```math
\\mu = \\frac{\\log \\operatorname{gmr}(S, 0) - \\log g}
    {\\log \\operatorname{gmr}(S, 0) - \\log \\operatorname{gmr}(S, 1)},
```

where ``\\operatorname{gmr}(S, \\mu)`` is the [`gmr`](@ref) of `S` at the relative
permeability ``\\mu``.

# Arguments

- `tag`: name of the region within the cable.
- `S`: cross-section of the region.
- `R`: resistance of the conductor at `T0` \\[Ω/m\\].
- `g`: geometric mean radius of the conductor \\[m\\].
- `T0`: reference temperature of the resistance \\[°C\\].
- `alpha`: temperature coefficient of the resistance \\[1/°C\\].
"""
function Region(tag::Symbol, S::AbstractPrimitive, R::Real, g::Real, T0::Real, alpha::Real)
    b = log(gmr(S, 0))
    return Region(tag, S,
        Material(Val(:conductor), R * area(S), 1, (b - log(g)) / (b - log(gmr(S, 1))),
            T0, alpha, 0, 90, 0, 0))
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

# An offset is a distance from the outline of the part before it in its stack, and a first
# part has none.
function resolve(::EmptyBoundary, region::Region{<:Offset}, ::Vector{CablePart})
    throw(ArgumentError(
        "the region :$(region.tag) declares an Offset from the outline of the part before it in its stack, " *
        "and a first part has none; a first part declares its cross-section as a primitive, such as a Circle"))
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

# A leaf of the resolved part takes the next placed region of the cable.
function resolve(rows::NamedTuple, scope::Vector{Int}, ::CablePart)
    push!(rows.regions, rows.placed[length(rows.regions) + 1])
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

# Each part of a stack resolves against the outline of the parts inside it.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, stack::Stack,
        regions::Vector{CablePart})
    items = AbstractCablePart[]
    for item in stack.items
        resolved = resolve(outline, item, regions)
        push!(items, resolved.first)
        outline = resolved.second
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

function resolve(outline::Union{EmptyBoundary, AbstractShape}, terminal::Terminal,
        regions::Vector{CablePart})
    resolved = resolve(outline, terminal.part, regions)
    return Pair{AbstractCablePart, AbstractShape}(Terminal(terminal.name, resolved.first), resolved.second)
end

# The conductive regions of the part leave every terminal inside it and join the terminal of
# its name in the scope of the part. A terminal left without regions has no row. The scope of
# a row lists the numbers of the sub-cables that contain its terminal, below the cable itself.
function resolve(rows::NamedTuple, scope::Vector{Int}, terminal::Terminal)
    start = length(rows.regions)
    resolve(rows, scope, terminal.part)
    conductive = Int[index
                     for index in (start + 1):length(rows.regions)
                     if rows.regions[index].source.material isa CONDUCTOR]
    own = scope[2:end]
    named = Int[index
                for row in rows.terminals
                if row.name == terminal.name && row.scope == own
                for index in row.regions]
    others = NamedTuple[(name = row.name, scope = row.scope,
                            regions = setdiff(row.regions, conductive))
                        for row in rows.terminals
                        if !(row.name == terminal.name && row.scope == own)]
    kept = NamedTuple[others;
                      (name = terminal.name, scope = own,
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

# A member at its placement is a sub-cable, with the next number of `rows.scopes`. The
# terminals declared in it take that number as their innermost scope. The member lists its
# rows in its own frame. The placement then puts the repeats inside it in the enclosing frame.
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

Place sub-cables of different parts in the frame of the part that encloses them. Each member
is a part in its own frame, and its placement puts it in the frame of the assembly. Each
member is a scope: the terminals declared in it are distinct terminals of the design. The
members lie apart from each other and outside the part inside the assembly. The outline of
the assembly is the circle about the center that contains its members.

$(TYPEDFIELDS)
"""
struct Assembly{M <: Tuple{Vararg{Pair{<:Placement, <:AbstractCablePart}}}} <:
       AbstractCablePart
    "Members of the assembly, each a placement and the part placed there."
    members::M
    function Assembly(members::M) where {M <: Tuple{Vararg{Pair{
            <:Placement, <:AbstractCablePart}}}}
        return new{M}(members)
    end
end

# A member lies apart from the other members when there is no part inside the assembly.
function validate(shape::AbstractShape, ::Assembly, circle::Circle,
        others::AbstractVector, ::EmptyBoundary)
    shape ⊆ PerforatedShape(circle, others) || throw(DomainError(shape,
        "a member of an assembly must not overlap another member or the part inside the assembly"))
    return shape
end

# A member lies apart from the other members and the part inside the assembly.
function validate(shape::AbstractShape, ::Assembly, circle::Circle,
        others::AbstractVector, inner::AbstractShape)
    T = eltype(circle)
    shape ⊆ PerforatedShape(circle, AbstractShape{T}[inner; others]) ||
        throw(DomainError(shape,
            "a member of an assembly must not overlap another member or the part inside the assembly"))
    return shape
end

# Each member resolves in its own frame. The members lie apart from each other and outside
# the part inside the assembly. The outline is the circle about the center that contains
# their regions.
function resolve(outline::Union{EmptyBoundary, AbstractShape}, assembly::Assembly,
        regions::Vector{CablePart})
    inner = [CablePart[] for member in assembly.members]
    resolved = [resolve(EmptyBoundary(), part, own)
                for ((at, part), own) in zip(assembly.members, inner)]
    outlines = [resolve(member.first, part.second)
                for (member, part) in zip(assembly.members, resolved)]
    copies = [CablePart(placed.source, resolve(at, placed.shape))
              for ((at, part), own) in zip(assembly.members, inner) for placed in own]
    circle = Circle(maximum(placed -> support(placed.shape), copies))
    T = eltype(circle)
    for (k, shape) in enumerate(outlines)
        others = AbstractShape{T}[other for (j, other) in enumerate(outlines) if j != k]
        validate(shape, assembly, circle, others, outline)
    end
    append!(regions, copies)
    return Pair{AbstractCablePart, AbstractShape}(
        Assembly(Tuple(member.first => part.first
        for (member, part) in zip(assembly.members, resolved))),
        circle)
end

function resolve(rows::NamedTuple, scope::Vector{Int}, assembly::Assembly)
    foreach(member -> resolve(rows, scope, member), assembly.members)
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
the space between them with a material. The fill region declares the container as its
primitive. The primitive is the container itself, or an offset from the outline of the part
before the group in its stack. The fill takes the container without the outlines of the
outermost regions of its contents, those that lie inside no other content's outline. The
design refuses an empty hollow inside such an outline as a gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
group, and `⊆` tests whether each content lies within it. The group presses the round wires
of a strand that cross the container into it. Each wire takes a cross-section of its own
area inside the container, flat beside another wire.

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

Contain sub-cables in a filler, such as the cores of a pipe or the cable of a duct. The fill
region declares the container as its primitive. The primitive is the container itself, or an
offset from the outline of the part before the enclosure in its stack. The fill takes the
container without the outlines of the outermost regions of its contents, those that lie
inside no other content's outline. The design refuses an empty hollow inside such an outline
as a gap.

The container is a primitive or a resolved cross-section. Its outline is the outline of the
enclosure, and `⊆` tests whether each content lies within it.

$(TYPEDFIELDS)
"""
struct Enclosure{F <: Union{Region, CablePart}, C <: AbstractCablePart} <:
       AbstractCablePart
    "Region of the fill material, whose primitive declares the container."
    fill::F
    "Sub-cables inside the container."
    contents::C
    function Enclosure(fill::F,
            contents::C) where {F <: Union{Region, CablePart}, C <: AbstractCablePart}
        return new{F, C}(fill, contents)
    end
end

# A region inside a group or an enclosure lies within the container of its fill.
function validate(shape::AbstractShape, fill::Region, container::AbstractShape)
    shape ⊆ container || throw(DomainError(support(shape),
        "a region inside :$(fill.tag) must lie within its container"))
    return shape
end

# The contents of an enclosure lie within its container, each by `validate`. So do the
# contents of a group other than the round wires of one strand.
function resolve(container::AbstractShape, shapes::Vector, part::Union{Group, Enclosure})
    foreach(shape -> validate(shape, part.fill, container), shapes)
    return shapes
end

"""
$(TYPEDSIGNATURES)

Press the round `wires` of the strand of `group` into `container` and return the outline of
each pressed wire. The wires cross `container` as they lie, and each keeps its area. The
outlines take the number type that the container and the wires promote to.

# Errors

- Throws `DomainError` when the wires have the area of the container within the tolerance,
  or more. The error gives both areas and the radii that fit.
- Throws `DomainError` with the tag of the fill of `group` when the method does not find
  the pressed outlines. The error that says why follows it as its cause.
"""
function resolve(container::Union{Circle, Sector, Ellipse, Rectangle, Polygon, ArcPolygon},
        wires::Vector{<:Circle}, group::Group)
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    outline = Contour(map(x -> convert(T, x), container))
    discs = [map(x -> convert(T, x), wire) for wire in wires]
    Ω, metal = area(outline), sum(area, discs)
    nominal(1 - metal / Ω) > tolerance(one(T)) || throw(DomainError(metal,
        "the $(length(wires)) wires inside :$(group.fill.tag) have the area $metal m², and " *
        "its container has $Ω m². Pressed wires keep their area. They fit with radii below " *
        "$(sqrt(Ω / metal)) times theirs, or in a container of more area than theirs"))
    try
        return resolve(outline, discs)
    catch failure
        failure isa DomainError || rethrow()
        throw(DomainError(group.fill.tag,
            "the wires inside :$(group.fill.tag) take no pressed outlines in its container"))
    end
end

"""
$(TYPEDSIGNATURES)

Return the outlines of the round `wires` of a strand pressed into the region that `outline`
bounds, each of the area of its wire.

The method divides the region into one cell for each wire. The cells are those of the
`power_diagram` of the places ``y_i`` of the wires in the round strand, with weights
``w_i``. The weights give cell ``i`` the area

```math
T_i = a_i + (Ω - \\textstyle\\sum_j a_j)\\,\\frac{c_i - a_i}{π R^2 - \\sum_j a_j}.
```

Here ``a_i`` is the area of wire ``i`` and ``Ω`` the area of the region. ``R`` is the
radius of the circle about the center around the round strand. ``c_i`` is the area of the
cell of wire ``i`` in that circle, at the weights ``r_i^2`` of its radius. Each wire so
takes its area and its share of the voids of the round strand. In that circle the cells
are those of the round strand.

Newton's method finds the weights. The derivative of the area of cell ``i`` by the weight
of site ``j`` is ``-f_{ij}/(2\\lvert y_i-y_j\\rvert)``, with ``f_{ij}`` the length of the face
of the two cells. The first weights are those of the round strand at the area of the
region, about its centroid. A wire can have no cell at these weights. The first weights
are then those of the strand at the size that lies within the region about its centroid.
There each wire lies in its own cell.

The method takes the part ``α`` of a step, the first of 1, 1/2, 1/4, … that meets two
conditions. The least area of a cell stays above 0.3 of the smaller of two areas: the
least before the step and the least ``T_i``. The largest relative distance of an area from
its ``T_i`` falls to ``1-α/2`` of its value or below. The method stops when each area lies
within ``√eps`` of its ``T_i``.

The method then presses each wire into its cell. The wire starts at its place ``y_i``
where that place lies in the cell, and at the centroid of the cell elsewhere. A wire that
its cell leaves round is so the wire of the round strand. In a circle of little less than
the radius ``R``, the pressed wires lie near those of the round strand.

# Errors

- Throws `DomainError` when the centroid of the region lies outside it and a wire has no
  first cell.
- Throws `DomainError` when the cells do not reach their areas.
"""
function resolve(outline::Contour{T}, wires::Vector{Circle{T}}) where {T}
    Ω = area(outline)
    metal = [area(wire) for wire in wires]
    radii = [wire.r for wire in wires]
    R = maximum(support, wires)
    sites = [(wire.at.x, wire.at.y) for wire in wires]
    strand = power_diagram(Contour(Circle(R)), sites, radii .^ 2)
    targets = metal .+
              (Ω - sum(metal)) .* ([area(cell) for cell in strand] .- metal) ./
              (π * R^2 - sum(metal))
    # The cells that the weights give depend on the form of the round strand alone. The
    # sites take the area and the place of the region.
    o = centroid(outline)
    s = sqrt(Ω / (π * R^2))
    y = [o .+ s .* site for site in sites]
    w = (s .* radii) .^ 2
    cells = power_diagram(outline, y, w)
    if any(cell -> isempty(cell.outer), cells)
        o in outline || throw(DomainError(o,
            "the centroid of the container lies outside it, and a wire has no first cell"))
        # The strand within the region about its centroid, at the part `k` of its size.
        # Sites at `o + k (y - o)` with the weights `(k s r)^2` have the cells of the sites
        # `y` with the weights below.
        k = minimum(curve -> hypot((curve(apsides(curve, o).near) .- o)...), outline.outer) /
            (s * R)
        w = [site[1]^2 + site[2]^2 -
             (hypot((o .+ k .* (site .- o))...)^2 - (k * s * r)^2) / k
             for (site, r) in zip(y, radii)]
        cells = power_diagram(outline, y, w)
    end
    A = [isempty(cell.outer) ? zero(Ω) : area(cell) for cell in cells]
    while maximum(abs, nominal.((targets .- A) ./ targets)) > tolerance(one(T))
        J = zeros(T, length(y), length(y))
        for i in eachindex(y), face in filter(curve -> curve isa Segment, cells[i].outer),
            j in eachindex(y)
            j == i && continue
            n = y[j] .- y[i]
            d = hypot(n...)
            c = (y[j][1]^2 + y[j][2]^2 - y[i][1]^2 - y[i][2]^2 - w[j] + w[i]) / 2d
            all(
                t -> abs(nominal((n[1] * face(t)[1] + n[2] * face(t)[2]) / d - c)) <=
                     tolerance(R),
                (0, 1)) || continue
            J[i, i] += hypot((face.q .- face.p)...) / 2d
            J[i, j] -= hypot((face.q .- face.p)...) / 2d
        end
        # A constant added to every weight leaves the cells. The first weight keeps its
        # value.
        δ = [zero(Ω); J[2:end, 2:end] \ (targets .- A)[2:end]]
        spread = maximum(abs, nominal.((targets .- A) ./ targets))
        α = 1.0
        while true
            trial = power_diagram(outline, y, w .+ α .* δ)
            B = [isempty(cell.outer) ? zero(Ω) : area(cell) for cell in trial]
            if nominal(minimum(B)) > 0.3 * nominal(min(minimum(A), minimum(targets))) &&
               maximum(abs, nominal.((targets .- B) ./ targets)) <= (1 - α / 2) * spread
                cells, A, w = trial, B, w .+ α .* δ
                break
            end
            α /= 2
            α > eps() || throw(DomainError(spread,
                "the cells of the wires do not reach their areas"))
        end
    end
    # A wire starts at its place in the round strand where that place lies in its cell, and
    # at the centroid of its cell elsewhere.
    return [resolve(cell, Circle(r, Placement((site in cell ? site : centroid(cell))...)))
            for (cell, site, r) in zip(cells, y, radii)]
end

"""
$(TYPEDSIGNATURES)

Press the round `wire` into the region that `cell` bounds, from the place where it lies,
and return its outline. A cell of no more area than the wire is the outline.

The outline is the cell cut by the circle of radius ``ρ`` about a point ``c``. The cut has
the area ``a`` of the wire and its centroid at ``c``. It is flat along the cell and round
elsewhere. Newton's method finds ``c`` and ``ρ`` from the center and the radius of
the wire. Let ``S`` be the area of the cut and ``m = ∫(x-c)\\,dS`` its first moment about
``c``. The arcs of the circle in the outline of the cut span the angles ``θ``, with
``n = (\\cos θ, \\sin θ)``. Then

```math
\\frac{∂S}{∂ρ} = ρ∫dθ = ρΘ,\\qquad \\frac{∂S}{∂c} = ρ∫n\\,dθ = ρN,\\qquad
\\frac{∂m}{∂ρ} = ρ^2 N,\\qquad \\frac{∂m}{∂c} = ρ^2∫n n^T dθ - S I = ρ^2 Q - S I.
```

A step solves ``H\\,δc = m - ρN(S-a)/Θ`` with ``H = S I - ρ^2(Q - N N^T/Θ)``, and then
``δρ = -((S-a)/ρ + N·δc)/Θ``. ``H`` vanishes for a circle that the cell leaves whole, and
the method adds ``√eps\\,S`` to its diagonal. A step moves ``c`` and ``ρ`` by ``ρ`` at
most. Where the centroid lies within its tolerance of ``c``, the step leaves ``c`` and the
radius alone restores the area.

The method measures the distance of the centroid from ``c`` over the tolerance of the
radius, and the distance of ``S`` from ``a`` over ``√eps\\,a``. It takes the part ``α``
of a step, the first of 1, 1/2, 1/4, …. At that part the larger of the two falls to
``1-α/2`` of its value. It stops when both are at most one.

# Errors

- Throws `DomainError` when the wire does not reach its area about its centroid.
"""
function resolve(cell::Contour{T}, wire::Circle{T}) where {T}
    a = area(wire)
    nominal(area(cell)) <= nominal(a) && return ArcPolygon(cell.outer)
    c, ρ = (wire.at.x, wire.at.y), wire.r
    δc, δρ = (zero(T), zero(T)), zero(T)
    α, rest = 1.0, Inf
    while true
        p, r = c .+ α .* δc, ρ + α * δρ
        trial = cell ∩ Contour(
            Curve{T}[Arc(Placement(p[1], p[2], zero(T)), r, 2π)], Vector{Curve{T}}[])
        Θ, N, Q = zero(T), (zero(T), zero(T)), (zero(T), zero(T), zero(T))
        for arc in filter(curve -> curve isa Arc, trial.outer)
            nominal(arc.r) == nominal(r) && nominal(arc.at.x) == nominal(p[1]) &&
            nominal(arc.at.y) == nominal(p[2]) || continue
            θ = (arc.at.φ, arc.at.φ + arc.span)
            Θ += arc.span
            N = N .+ (sin(θ[2]) - sin(θ[1]), cos(θ[1]) - cos(θ[2]))
            Q = Q .+ ((arc.span + (sin(2θ[2]) - sin(2θ[1])) / 2) / 2,
                (cos(2θ[1]) - cos(2θ[2])) / 4,
                (arc.span - (sin(2θ[2]) - sin(2θ[1])) / 2) / 2)
        end
        # A circle around the whole cell, or beside it, has no arc in the cut.
        if nominal(Θ) > 0
            S = area(trial)
            m = S .* (centroid(trial) .- p)
            far = max(nominal(hypot(m...) / S) / tolerance(nominal(wire.r)),
                abs(nominal(S - a)) / (tolerance(1.0) * nominal(a)))
            if far <= (1 - α / 2) * rest
                far <= 1 && return ArcPolygon(trial.outer)
                c, ρ, rest = p, r, far
                H = (S * (1 + tolerance(1.0)) - ρ^2 * (Q[1] - N[1]^2 / Θ),
                    -ρ^2 * (Q[2] - N[1] * N[2] / Θ),
                    S * (1 + tolerance(1.0)) - ρ^2 * (Q[3] - N[2]^2 / Θ))
                v = m .- (ρ * (S - a) / Θ) .* N
                # A centroid within its tolerance of the center is at rest, and the radius
                # alone restores the area.
                δc = nominal(hypot(m...) / S) <= tolerance(nominal(wire.r)) ?
                     (zero(T), zero(T)) :
                     (H[3] * v[1] - H[2] * v[2], H[1] * v[2] - H[2] * v[1]) ./
                     (H[1] * H[3] - H[2]^2)
                δρ = -((S - a) / ρ + N[1] * δc[1] + N[2] * δc[2]) / Θ
                α = min(1.0, nominal(ρ) / nominal(max(hypot(δc...), abs(δρ))))
                continue
            end
        end
        α /= 2
        α > eps() || throw(DomainError(rest,
            "a wire does not reach its area about its centroid in its cell"))
    end
end

# The resolved courses of a strand with each wire where it lies pressed. `places` lists the
# centroids of the pressed wires, in the order of the regions. A wire keeps the placement of
# its copy in the round strand, which gives its lay. A repeat of one copy inside it moves
# the wire from there to its place. `fill` and `container` are those of the group.
function resolve(places::Vector{<:NTuple{2, Real}},
        repeat::Repeat{<:AbstractVector{<:Placement}, <:CablePart}, ::Region,
        ::AbstractShape)
    return Stack(AbstractCablePart[Repeat([Placement(at.x, at.y)],
                                       Repeat(
                                           [Placement((popfirst!(places) .-
                                                       (at.x, at.y))...)],
                                           repeat.part))
                                   for at in repeat.pattern])
end
function resolve(places::Vector{<:NTuple{2, Real}},
        lay::Lay{<:Helix, <:Repeat{<:AbstractVector{<:Placement}, <:CablePart}},
        fill::Region, container::AbstractShape)
    return Stack(AbstractCablePart[Lay(lay.helix, wire)
                                   for wire in
                                       resolve(places, lay.part, fill, container).items])
end
function resolve(places::Vector{<:NTuple{2, Real}}, terminal::Terminal, fill::Region,
        container::AbstractShape)
    return Terminal(terminal.name, resolve(places, terminal.part, fill, container))
end
function resolve(places::Vector{<:NTuple{2, Real}}, stack::Stack, fill::Region,
        container::AbstractShape)
    return Stack(AbstractCablePart[resolve(places, item, fill, container)
                                   for item in stack.items])
end
# A wire that is a region of its own lies within the container as its declaration places
# it, by `validate`. Its pattern places a copy of a course, and the declaration this wire.
# It lies round at its place.
function resolve(places::Vector{<:NTuple{2, Real}}, wire::CablePart{<:Region, <:Circle},
        fill::Region, container::AbstractShape)
    validate(wire.shape, fill, container)
    return CablePart(wire.source, Circle(wire.shape.r, Placement(popfirst!(places)...)))
end
function resolve(::Vector{<:NTuple{2, Real}}, part::AbstractCablePart, ::Region,
        ::AbstractShape)
    throw(DomainError(nameof(typeof(part)),
        "the wires that a group presses into its container are regions and the copies of the courses of a strand; " *
        "a part of another kind must lie within the container"))
end

"""
$(TYPEDSIGNATURES)

Resolve the fill of the group or enclosure `part` around its `contents`. The fill takes its
container minus the contents' outlines. The holes are the outlines of the outermost regions
of the contents, and the resolved contents say which regions those are. Each region of the
contents lies within the container, by `⊆`. The placed fill joins `regions` after its
contents.

A group presses the round wires of a strand that cross the container into it. Their
regions take the pressed outlines. In the resolved contents each wire is the round wire at
the centroid of its outline, with its lay of the round strand. The group also presses a
wire that is a region of its own, which lies within the container as declared.

The contents of an enclosure do not cross its container.

# Returns

- The pair of the resolved contents and the outline of the fill.
"""
function resolve(
        outline::Union{EmptyBoundary, AbstractShape}, part::Union{Group, Enclosure},
        contents::AbstractCablePart, regions::Vector{CablePart})
    container = resolve(outline, part.fill.primitive)
    start = length(regions)
    resolved = resolve(outline, contents, regions)
    tree = resolved.first
    if !all(index -> regions[index].shape ⊆ container, (start + 1):length(regions))
        outlines = resolve(container,
            [regions[index].shape for index in (start + 1):length(regions)], part)
        for (k, shape) in enumerate(outlines)
            regions[start + k] = CablePart(regions[start + k].source, shape)
        end
        tree = resolve([centroid(shape) for shape in outlines], tree, part.fill, container)
    end
    holes = [boundary(regions[start + k].shape)
             for k in findall(resolve(Bool[], tree))]
    push!(regions, CablePart(part.fill, PerforatedShape(container, holes)))
    return Pair{AbstractCablePart, AbstractShape}(tree, boundary(container))
end

# A first group or enclosure has no part before it in its stack. Its fill does not take an
# offset as its primitive.
function resolve(outline::EmptyBoundary,
        part::Union{Group{<:Region{<:Offset}}, Enclosure{<:Region{<:Offset}}},
        ::AbstractCablePart, regions::Vector{CablePart})
    return resolve(outline, part.fill, regions)
end

# A resolved part says which of its regions are outermost, inside no other region of the
# part. `outermost` takes one value per region, in the order of the regions. A region, a
# group and an enclosure contain the parts inside them in their stack. The copies of a
# repeat and the members of an assembly lie beside those parts.
resolve(outermost::Vector{Bool}, ::CablePart) = push!(fill!(outermost, false), true)
function resolve(outermost::Vector{Bool},
        part::Union{Group{<:CablePart}, Enclosure{<:CablePart}})
    resolve(outermost, part.contents)
    return push!(fill!(outermost, false), true)
end
function resolve(outermost::Vector{Bool}, stack::Stack)
    foreach(item -> resolve(outermost, item), stack.items)
    return outermost
end
resolve(outermost::Vector{Bool}, terminal::Terminal) = resolve(outermost, terminal.part)
resolve(outermost::Vector{Bool}, lay::Lay) = resolve(outermost, lay.part)
function resolve(outermost::Vector{Bool}, repeat::Repeat{<:AbstractVector{<:Placement}})
    own = resolve(Bool[], repeat.part)
    foreach(at -> append!(outermost, own), repeat.pattern)
    return outermost
end
function resolve(outermost::Vector{Bool}, assembly::Assembly)
    foreach(member -> append!(outermost, resolve(Bool[], member.second)), assembly.members)
    return outermost
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, group::Group,
        regions::Vector{CablePart})
    resolved = resolve(outline, group, group.contents, regions)
    return Pair{AbstractCablePart, AbstractShape}(Group(last(regions), resolved.first), resolved.second)
end

function resolve(outline::Union{EmptyBoundary, AbstractShape}, enclosure::Enclosure,
        regions::Vector{CablePart})
    resolved = resolve(outline, enclosure, enclosure.contents, regions)
    return Pair{AbstractCablePart, AbstractShape}(Enclosure(last(regions), resolved.first), resolved.second)
end

# The fill is the region after its contents.
function resolve(rows::NamedTuple, scope::Vector{Int}, enclosure::Enclosure)
    resolve(rows, scope, enclosure.contents)
    return resolve(rows, scope, enclosure.fill)
end
function resolve(rows::NamedTuple, scope::Vector{Int}, group::Group)
    start = length(rows.regions)
    resolve(rows, scope, group.contents)
    validate(group,
        Symbol[row.name for row in rows.terminals if any(>(start), row.regions)])
    return resolve(rows, scope, group.fill)
end

# A group is the primitives of one conductor: the terminals inside it share one name.
function validate(group::Group, names::Vector{Symbol})
    allequal(names) || throw(ArgumentError(
        "the group :$(group.fill.source.tag) holds the terminals $(unique(names)); " *
        "a Group is the primitives of one conductor, under one terminal name"))
    return group
end

# The outline of a resolved part is that of its outermost region, and that of an enclosure is
# the outline of its fill. The copies of a strand and the members of an assembly lie in the
# circle about the center that contains them.
boundary(placed::CablePart) = boundary(placed.shape)
boundary(region::Region{<:AbstractPrimitive}) = boundary(region.primitive)
boundary(stack::Stack) = boundary(last(stack.items))
boundary(terminal::Terminal) = boundary(terminal.part)
boundary(lay::Lay) = boundary(lay.part)
boundary(group::Group{<:CablePart}) = boundary(group.fill.shape)
boundary(enclosure::Enclosure) = boundary(enclosure.fill)
function boundary(assembly::Assembly)
    return Circle(maximum(
        member -> support(resolve(member.first, boundary(member.second))), assembly.members))
end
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
Base.:(==)(a::Assembly, b::Assembly) = a.members == b.members
Base.:(==)(a::Lay, b::Lay) = a.helix == b.helix && a.part == b.part
Base.:(==)(a::Group, b::Group) = a.fill == b.fill && a.contents == b.contents
Base.:(==)(a::Enclosure, b::Enclosure) = a.fill == b.fill && a.contents == b.contents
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
Base.hash(assembly::Assembly, h::UInt) = hash(assembly.members, hash(:Assembly, h))
Base.hash(lay::Lay, h::UInt) = hash(lay.part, hash(lay.helix, hash(:Lay, h)))
function Base.hash(group::Group, h::UInt)
    return hash(group.contents, hash(group.fill, hash(:Group, h)))
end
function Base.hash(enclosure::Enclosure, h::UInt)
    return hash(enclosure.contents, hash(enclosure.fill, hash(:Enclosure, h)))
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
"""
$(TYPEDSIGNATURES)

Map `f` over each member's placement and part.
"""
function Base.map(f, assembly::Assembly)
    Assembly(Tuple(map(f, at) => map(f, part)
    for (at, part) in assembly.members))
end
Base.map(f, lay::Lay) = Lay(map(f, lay.helix), map(f, lay.part))
Base.map(f, group::Group) = Group(map(f, group.fill), map(f, group.contents))
function Base.map(f, enclosure::Enclosure)
    return Enclosure(map(f, enclosure.fill), map(f, enclosure.contents))
end
