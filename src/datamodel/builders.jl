"""
    @design id begin
        parts...
    end

Build the cable `id` from the parts of the block, from the inside out, as
[`build`](@ref)`(CableDesign, id, parts...)` does. Each line is one part. In each line after
the first, `below` is the part of the line before it: `insulation(below, polyethylene; t)`
is the layer around that part.

# Arguments

- `id`: name of the cable.
- `parts`: parts from the inside out, each on its own line of the block.

# Returns

- A [`CableDesign`](@ref).

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
wire = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
    insulation(below, polyethylene; t = 1.0e-3) # [m]
end
@assert r_ex(boundary(wire)) ≈ 5.0e-3
# output
```
"""
macro design(id, block)
    lines = Any[line for line in block.args if !(line isa LineNumberNode)]
    parts = [gensym(:part) for _ in lines]
    # In each line after the first, `below` is the part of the line before it. The first
    # line has the `below` of the block around the macro, where there is one.
    for k in 2:length(lines)
        lines[k] = :(let below = $(parts[k - 1])
            $(lines[k])
        end)
    end
    return esc(:(let
        $((:($part = $line) for (part, line) in zip(parts, lines))...)
        $build($CableDesign, $id, $(parts...))
    end))
end

"""
    @terminal name begin
        parts...
    end

Assign the conductive regions of the parts of the block to the terminal `name`, as
[`Terminal`](@ref)`(name, Group(parts...))` does. In each line after the first, `below` is
the part of the line before it, as in [`@design`](@ref). In the first line of a terminal
inside a block of [`@design`](@ref), `below` is the part before the terminal.

# Arguments

- `name`: name of the terminal, a `Symbol`.
- `parts`: parts of the conductor from the inside out, each on its own line of the block.

# Returns

- A [`Terminal`](@ref).
"""
macro terminal(name, block)
    lines = Any[line for line in block.args if !(line isa LineNumberNode)]
    parts = [gensym(:part) for _ in lines]
    for k in 2:length(lines)
        lines[k] = :(let below = $(parts[k - 1])
            $(lines[k])
        end)
    end
    return esc(:(let
        $((:($part = $line) for (part, line) in zip(parts, lines))...)
        $Terminal($name, $Group($(parts...)))
    end))
end

"""
    @at part (x, y)
    @at part (x, y, φ)
    @at design (x, y) name = index ...

Place `part` at the coordinates `x` and `y` \\[m\\], turned by the angle `φ` \\[rad\\], in
the frame of the duct whose components include it, as `resolve(Placement(x, y, φ), part)`
does. In a [`@system`](@ref) block, the placed design is a cable of the system, and each
`name = index` is the conductor index of one of its terminals.

# Arguments

- `part`: component of a duct, or design of a cable of a system.
- `(x, y)` or `(x, y, φ)`: coordinates \\[m\\] and angle \\[rad\\] of its
  [`Placement`](@ref).
- `name = index`: conductor index of the terminal `name` of the design, as
  [`build`](@ref)`(CableSystem, …)` accepts it in a connection.

# Returns

- The part at its place. With conductor indices, the pair of the [`Placement`](@ref) and
  the design, paired with the connection.
"""
macro at(part, coordinates)
    return :($resolve($Placement($(map(esc, coordinates.args)...)), $(esc(part))))
end
macro at(design, coordinates, connection...)
    indices = [:($(QuoteNode(line.args[1])) => $(esc(line.args[2]))) for line in connection]
    return :(($Placement($(map(
        esc, coordinates.args)...)) => $(esc(design))) => $(Expr(:vect, indices...)))
end

"""
    @duct material key = value ... begin
        parts...
    end

Declare a duct of `material` around the parts of the block, as
[`duct`](@ref)`(material; key = value, ..., components = (parts...,))` does. Each line of the
block is one component: a part that [`@at`](@ref) places, or several, as `cores(...)...`
gives them.

# Arguments

- `material`: material of the fill.
- `key = value`: keywords of [`duct`](@ref), such as `shape` and `tag`.
- `parts`: the components, each on its own line of the block.

# Returns

- An [`Enclosure`](@ref) of the fill region around the parts.

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
wire = core(copper; r = 2.0e-3) # [m]
phase(name) = Group(Terminal(name, wire), insulation(wire, polyethylene; t = 1.0e-3)) # [m]
pair = @design "pair" begin
    @duct polyethylene shape = Circular(7.0e-3) tag = :filler begin # [m]
        @at phase(:a) (-3.5e-3, 0.0)
        @at phase(:b) (3.5e-3, 0.0)
    end
end
@assert r_ex(boundary(pair)) ≈ 7.0e-3
# output
```
"""
macro duct(material, arguments...)
    keywords = [Expr(:kw, assignment.args[1], esc(assignment.args[2]))
                for assignment in arguments[1:(end - 1)]]
    parts = [esc(part) for part in last(arguments).args if !(part isa LineNumberNode)]
    return :($duct($(esc(material)); $(keywords...), components = vcat($(parts...))))
end

"""
    @system id begin
        cables...
    end

Build the system `id` of the cables of a line, as [`build`](@ref)`(CableSystem, …)` does.
Each line of the block is a design that [`@at`](@ref) places, or the cables of a formation,
[`@trefoil`](@ref) or [`@flat`](@ref), with the conductor index of each terminal.

# Arguments

- `id`: name of the system.
- `cables`: the cables, each on its own line of the block.

# Returns

- A [`CableSystem`](@ref).

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
pair = @system "pair" begin
    @at wire (0.0, -1.0) core = 1
    @at wire (0.1, -1.0) core = 2
end
@assert [row.connection for row in pair.terminals] == [1, 2]
# output
```
"""
macro system(id, block)
    lines = [esc(line) for line in block.args if !(line isa LineNumberNode)]
    return quote
        let cables = vcat($(lines...))
            $build($CableSystem, [cable.first.second for cable in cables],
                [cable.first.first for cable in cables];
                connections = [cable.second for cable in cables], id = $(esc(id)))
        end
    end
end

"""
    @trefoil design (x, y) spacing = value name = index ...

In a [`@system`](@ref) block, place three cables of `design` in a trefoil about the point
`(x, y)` \\[m\\], as [`trefoil`](@ref)`(design; spacing, at = Placement(x, y))` places them.
Each `name = index` gives the conductor index of the terminal `name`: one index for the
three cables, or one per cable, such as `(1, 2, 3)` or `1:3`.

# Arguments

- `design`: design of the three cables.
- `(x, y)` or `(x, y, φ)`: coordinates \\[m\\] and angle \\[rad\\] of the center.
- `spacing`: distance between the centers of neighbors \\[m\\].
- `name = index`: conductor index of the terminal `name`, as
  [`build`](@ref)`(CableSystem, …)` accepts it in a connection.

# Returns

- A vector of the three cables, each the pair of its placed design and its connection, as
  [`@at`](@ref) returns one.

# Errors

- Throws `DimensionMismatch` when an index has neither one value nor one per cable.
- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
circuit = @system "circuit" begin
    @trefoil wire (0.0, -1.0) spacing = 0.1 core = (1, 2, 3) # [m]
end
@assert [row.connection for row in circuit.terminals] == [1, 2, 3]
# output
```
"""
macro trefoil(design, coordinates, assignments...)
    formation = [Expr(:kw, a.args[1], esc(a.args[2]))
                 for a in assignments
                 if a.args[1] === :spacing]
    terminals = [a for a in assignments if a.args[1] !== :spacing]
    return :(let design = $(esc(design))
        broadcast(
            (placement,
                indices...) -> (placement => design) => collect(Pair.(
                $(Tuple(a.args[1]
                for a in terminals)), indices)),
            $trefoil(design; $(formation...), at = $Placement($(map(esc, coordinates.args)...))),
            $(map(a -> esc(a.args[2]), terminals)...))
    end)
end

"""
    @flat design (x, y) n = count spacing = value [angle = value] name = index ...

In a [`@system`](@ref) block, place `n` cables of `design` in a flat formation about the
point `(x, y)` \\[m\\], as [`flat`](@ref)`(design; n, spacing, angle, at = Placement(x, y))`
places them. Each `name = index` gives the conductor index of the terminal `name`: one index
for the `n` cables, or one per cable, such as `(1, 2, 3)` or `1:3`.

# Arguments

- `design`: design of the cables.
- `(x, y)` or `(x, y, φ)`: coordinates \\[m\\] and angle \\[rad\\] of the center.
- `n`: number of cables.
- `spacing`: distance between the centers of neighbors \\[m\\].
- `angle`: direction of the line \\[rad\\]. Default: `0`.
- `name = index`: conductor index of the terminal `name`, as
  [`build`](@ref)`(CableSystem, …)` accepts it in a connection.

# Returns

- A vector of the `n` cables, each the pair of its placed design and its connection, as
  [`@at`](@ref) returns one.

# Errors

- Throws `DimensionMismatch` when an index has neither one value nor one per cable.
- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
pair = @system "pair" begin
    @flat wire (0.0, -1.0) n = 2 spacing = 0.1 core = (1, 2) # [m]
end
@assert [row.connection for row in pair.terminals] == [1, 2]
# output
```
"""
macro flat(design, coordinates, assignments...)
    formation = [Expr(:kw, a.args[1], esc(a.args[2]))
                 for a in assignments
                 if a.args[1] in (:n, :spacing, :angle)]
    terminals = [a for a in assignments if !(a.args[1] in (:n, :spacing, :angle))]
    return :(let design = $(esc(design))
        broadcast(
            (placement,
                indices...) -> (placement => design) => collect(Pair.(
                $(Tuple(a.args[1]
                for a in terminals)), indices)),
            $flat(design; $(formation...), at = $Placement($(map(esc, coordinates.args)...))),
            $(map(a -> esc(a.args[2]), terminals)...))
    end)
end

"""
$(TYPEDSIGNATURES)

Declare one solid piece of `material` in the cross-section `shape`. The material is of any
class. A builder of a role, such as [`core`](@ref) or [`filler`](@ref), accepts only the
classes of that role.

# Keywords

- `tag`: name of the region. Default: `:solid`.

# Returns

- A [`Solid`](@ref) of `material` in `shape`.
"""
function solid(material::Material, shape::AbstractShape; tag = :solid)
    return Solid(tag, shape, material)
end

"""
$(TYPEDSIGNATURES)

Declare one layer of `material` around the part inside it. The material is of any class. The
builders of a role, such as [`insulation`](@ref) or [`sheath`](@ref), accept only the classes
of that role.

# Keywords

- `t`: thickness \\[m\\].
- `tag`: name of the region. Default: `:shell`.

# Returns

- A [`Solid`](@ref) whose cross-section is the [`offset`](@ref) of `inner` by `t`.
"""
function shell(inner::Union{AbstractShape, AbstractCablePart}, material::Material;
        t, tag = :shell)
    return Solid(tag, offset(inner, t), material)
end

"""
    core(material, shape; tag = :core)
    core(material; r, tag = :core)

Declare the solid core of a cable, of a conductor `material`. Its cross-section is `shape`,
such as a sector or a tube around a filler, or the circle of radius `r` at the center of the
cable. The material is of the class `:conductor`: there is no method for another class.

# Keywords

- `r`: radius of a round core \\[m\\].
- `tag`: name of the region. Default: `:core`.

# Returns

- A [`Solid`](@ref) of `material`.
"""
function core(material::CONDUCTOR, shape::AbstractShape; tag = :core)
    return solid(material, shape; tag)
end
core(material::CONDUCTOR; r, tag = :core) = core(material, Circular(r); tag)

"""
$(TYPEDSIGNATURES)

Declare a filler of `material` in the cross-section `shape`, such as the oil duct at the
center of a hollow conductor. The material is of the class `:insulator`. It accepts the
keyword of [`solid`](@ref), with the default tag `:filler`.
"""
function filler(material::Material{<:Real, :insulator}, shape::AbstractShape; tag = :filler)
    return solid(material, shape; tag)
end

"""
$(TYPEDSIGNATURES)

Declare a duct: the container `shape`, filled with `material` around the components inside
it. A pipe is a duct with a conductive layer around it.

# Keywords

- `shape`: container of the fill.
- `components`: parts inside the container, each at its place: the parts that
  [`@at`](@ref) or [`cores`](@ref) gives, or the copies that `repeat` gives.
- `tag`: name of the region of the fill. Default: `:duct`.

# Returns

- An [`Enclosure`](@ref) of the fill region around `components`.

# Errors

- Throws `DomainError` when a region of `components` extends beyond the container, or when
  two components overlap.
"""
function duct(material::Material; shape,
        components::AbstractVector{<:AbstractCablePart}, tag = :duct)
    return Enclosure(tag, shape, material, components)
end

"""
$(TYPEDSIGNATURES)

Declare an insulation layer of `material` around the part inside it. The material is of the
class `:insulator`: there is no method for another class.

# Keywords

- `t`: thickness \\[m\\].
- `tag`: name of the region. Default: `:insulation`.

# Returns

- A [`Solid`](@ref) whose cross-section is the [`offset`](@ref) of `inner` by `t`.
"""
function insulation(inner::Union{AbstractShape, AbstractCablePart},
        material::Material{<:Real, :insulator}; t, tag = :insulation)
    return shell(inner, material; t, tag)
end

"""
$(TYPEDSIGNATURES)

Declare a screen layer of `material` around the part inside it. The material is of the class
`:semicon` or `:conductor`. It accepts the keywords of [`insulation`](@ref), with the default
tag `:screen`.
"""
function screen(inner::Union{AbstractShape, AbstractCablePart},
        material::Union{CONDUCTOR, Material{<:Real, :semicon}}; t, tag = :screen)
    return shell(inner, material; t, tag)
end

"""
$(TYPEDSIGNATURES)

Declare a sheath layer of `material` around the part inside it. The material is of the class
`:conductor`. It accepts the keywords of [`insulation`](@ref), with the default tag
`:sheath`.
"""
function sheath(inner::Union{AbstractShape, AbstractCablePart},
        material::CONDUCTOR; t, tag = :sheath)
    return shell(inner, material; t, tag)
end

"""
$(TYPEDSIGNATURES)

Declare a bedding layer of `material` around the part inside it. The material is of the class
`:insulator`. It accepts the keywords of [`insulation`](@ref), with the default tag
`:bedding`.
"""
function bedding(inner::Union{AbstractShape, AbstractCablePart},
        material::Material{<:Real, :insulator}; t, tag = :bedding)
    return shell(inner, material; t, tag)
end

"""
$(TYPEDSIGNATURES)

Declare a jacket layer of `material` around the part inside it. The material is of the class
`:insulator`. It accepts the keywords of [`insulation`](@ref), with the default tag
`:jacket`.
"""
function jacket(inner::Union{AbstractShape, AbstractCablePart},
        material::Material{<:Real, :insulator}; t, tag = :jacket)
    return shell(inner, material; t, tag)
end

"""
$(TYPEDSIGNATURES)

Declare a stranded conductor of `material`, of the class `:conductor`: courses of round wires
or rectangular strands inside the outline declared by `boundary`. A fill occupies `boundary`
outside the wires and sectors, and its region is named `<tag>_fill`.

The first course lies on the part inside the conductor, such as a central wire, a tube or a
filler. With no part inside, it lies about the center of the cable. A course of one wire is
then the wire on the center, and the wires of a larger course touch each other. Each next
course lies on the course inside it, at no offset from its outline. Each course has its own
lay and the angle of its first member. A rectangular strand is bent by a circular pattern
into an annular sector of the same area, around the part inside its course.

The wires are packed into `boundary`. Where each wire lies within `boundary` at the place of
its course, the wires are not moved. Where a round wire crosses it, each wire is moved to a
new place where no wire crosses another wire or `boundary`. Each wire is round, of its own
radius. With the layout [`PowerDiagram`](@ref)`()`, the round wires are pressed into
`boundary` instead, as a round strand is pressed into a sector by rolls. The area of each
wire is then preserved.

A moved wire has the lay of its course. Declare a strand whose wires are moved about the
center of its own frame, with no part inside it. Its `boundary` is a primitive without a
bore.

# Keywords

- `shape`: cross-section of one strand, a circle or a rectangle.
- `n`: number of members in each course, from the inside out.
- `lay`: lay of every course or one per course, as [`helical`](@ref) accepts it. Each
  course is laid at its radius.
- `boundary`: container of the fill.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `start_angle`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: name of the regions of the courses. Default: `:stranded`.
- `packing`: layout by which [`pack`](@ref) places the wires in `boundary`. Default:
  `Circular`, with which each wire is round and is moved only where a wire crosses
  `boundary`. With a layout such as [`PowerDiagram`](@ref)`()`, the wires have other
  outlines.

# Returns

- A [`Stranded`](@ref) part: the wires of the courses, each on its helix, in their fill.

# Errors

- Throws `DimensionMismatch` when `lay` or `start_angle` has neither one value nor one per course.
- Throws [`OverlapError`](@ref) when a course does not fit on the course inside it.
- Throws `DomainError` when round wires do not fit in `boundary` at their radii, or when
  a rectangular strand crosses `boundary`.
- Throws `DomainError` when the pressed wires have at least the area of `boundary`.
- Throws `DomainError` when a rectangular strand has no part inside its course to bend
  around.
"""
function stranded(inner::Union{Nothing, AbstractShape},
        material::CONDUCTOR; shape,
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator; electric = (; rho = Inf)), start_angle = 0, tag = :stranded,
        packing = Circular)
    wire = Solid(tag, shape, material)
    strand = typeof(wire)[]
    # The outline on which the next course lies: that of the part inside the conductor,
    # then the circle around the courses declared so far.
    seat = inner
    seat === nothing && !(shape isa Circular) &&
        throw(DomainError(shape,
            "a strand that is not round bends around the part inside its course, and the " *
            "conductor has none: declare that part before the conductor"))
    for (count, ratio, angle) in broadcast(tuple, n, lay, start_angle)
        pattern = seat === nothing ? CircularPattern(count, shape; start_angle = angle) :
                  CircularPattern(count, seat, shape; start_angle = angle)
        course = repeat(wire, pattern)
        strand = [strand; helical.(course, ratio, pattern.r)]
        seat = Circular(maximum(part -> far(part.shape), strand))
    end
    return Stranded(Symbol(tag, "_fill"), boundary, fill, packing, strand)
end
function stranded(inner::AbstractCablePart, material::CONDUCTOR; keywords...)
    return stranded(boundary(inner), material; keywords...)
end
stranded(material::CONDUCTOR; keywords...) = stranded(nothing, material; keywords...)

"""
$(TYPEDSIGNATURES)

Declare a rope: courses of the part `member` inside the outline declared by `boundary`.
The member is a part such as a stranded conductor. The courses lie as those of
[`stranded`](@ref) do. A course of one member with no part inside it is the member on the
center of the cable. A fill occupies `boundary` outside the members, and its region is
named `<tag>_fill`.

A wire follows the lay of its course and the lays inside its member, which each lengthen it.

# Keywords

- `n`: number of members in each course, from the inside out.
- `lay`: lay of every course or one per course, as [`helical`](@ref) accepts it. Each
  course is laid at its radius.
- `boundary`: container of the fill.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `start_angle`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: prefix of the name of the fill region. Default: `:rope`.

# Returns

- A [`Stranded`](@ref) part: the members of the courses, each on its helix, in their fill.

# Errors

- Throws `DimensionMismatch` when `lay` or `start_angle` has neither one value nor one per course.
- Throws [`OverlapError`](@ref) when a course does not fit on the course inside it.
- Throws `DomainError` when a member crosses `boundary`.
"""
rope(member::AbstractCablePart; keywords...) = rope(boundary(member), member; keywords...)
# The outline of the member is taken before the keyword `boundary` hides the function.
function rope(outline::AbstractShape, member::AbstractCablePart;
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator; electric = (; rho = Inf)), start_angle = 0, tag = :rope)
    members, R = AbstractCablePart[], far(outline)
    for (count, ratio, angle) in broadcast(tuple, n, lay, start_angle)
        pattern = isempty(members) ? CircularPattern(count, outline; start_angle = angle) :
                  CircularPattern(count, Circular(R), outline; start_angle = angle)
        course = repeat(member, pattern)
        append!(members, helical.(course, ratio, pattern.r))
        R = pattern.r + far(outline)
    end
    return Stranded(Symbol(tag, "_fill"), boundary, fill, members)
end

"""
$(TYPEDSIGNATURES)

Place the cores `members` on a circle about the center of the part that encloses them.
Each core has the terminals of its own. Core ``k = 0, \\ldots, n - 1`` of ``n`` lies at the
angle ``\\phi_k = \\phi_0 + 2 \\pi k / n`` on the circle of radius ``r``, turned by that
angle.

# Keywords

- `r`: radius of the circle through the centers of the cores \\[m\\]. Cores declared about
  the center, such as sectors, have `r = 0`.
- `start_angle`: angle of the first core \\[rad\\]. Default: `0`.

# Returns

- A vector of the cores, each at its place. They are the components of a [`duct`](@ref).
"""
function cores(members::Union{Tuple, AbstractVector}; r::Real, start_angle::Real = 0)
    T = float(mapreduce(eltype, promote_type, members;
        init = promote_type(typeof(r), typeof(start_angle))))
    pattern = CircularPattern(length(members); r = convert(T, r), start_angle)
    # A core moves as a rigid body and is placed as a circle is, whatever its outline.
    places = placements(pattern, Circular(one(T)))
    return [resolve(at, member) for (at, member) in zip(places, members)]
end

"""
$(TYPEDSIGNATURES)

Place equal cores on a circle about the center of the part that encloses them: one copy of
`core` for each of the `names`, in their order. `core` has one terminal, such as
`Group(Terminal(:core, conductor), insulation)`, and the terminal of each copy has the name of that
copy. The places are those of the method for a list of cores.

# Keywords

- `r`: radius of the circle through the centers of the cores \\[m\\]. A core declared about
  the center, such as a sector, has `r = 0`.
- `start_angle`: angle of the first core \\[rad\\]. Default: `0`.

# Returns

- A vector of the cores, each at its place. They are the components of a [`duct`](@ref).

# Errors

- Throws `ArgumentError` when `core` does not have one terminal.
"""
function cores(core::AbstractCablePart, names::Union{Tuple, AbstractVector};
        r::Real, start_angle::Real = 0)
    parts = core isa Group ? core.parts : [core]
    terminal = findall(part -> part isa Terminal, parts)
    length(terminal) == 1 &&
    all(part -> part isa Union{Terminal, Solid, Stranded}, parts) ||
        throw(ArgumentError(
            "cores repeats a core of one terminal, such as Group(Terminal(:core, conductor), " *
            "insulation); give a list of the cores where each has several"))
    copies = map(names) do name
        copy = AbstractCablePart{eltype(core)}[parts...]
        copy[only(terminal)] = Terminal(name, parts[only(terminal)].part)
        return Group(copy...)
    end
    return cores(copies; r, start_angle)
end

"""
$(TYPEDSIGNATURES)

Declare a course of round wires of `material`, of the class `:conductor`, laid on the part
inside it. The wires lie at no offset from the outline of that part. The layer that they
occupy is completed by a fill, as thick as their diameter. Its region is named `<tag>_fill`.
The tag is the role of the course, such as `:screen` or `:armor`.

# Keywords

- `shape`: cross-section of one wire, a [`Circular`](@ref).
- `n`: number of wires.
- `lay`: lay of the course, as [`helical`](@ref) accepts it, at the radius of the course.
- `gap_frac`: smallest clearance between neighbors, as a fraction of the diameter of a wire
  \\[dimensionless\\]. Default: `0`, with which the circles of the wires can touch. Wires on a
  helix do not overlap with `gap_frac = overlength(lay, r) - 1`, where `r` is the radius of
  the course \\[m\\].
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the wires. Default: `:wires`.

# Returns

- A [`Stranded`](@ref) part: the wires, each on its helix, in their fill.

# Errors

- Throws [`OverlapError`](@ref) when the wires do not fit on their course at the clearance `gap_frac`.
"""
function wires(inner::Union{AbstractShape, AbstractCablePart}, material::CONDUCTOR;
        shape::Circular, n::Integer, lay, gap_frac::Real = 0,
        fill = Material(:insulator; electric = (; rho = Inf)), tag = :wires)
    pattern = CircularPattern(n, boundary(inner), shape; gap_frac)
    course = repeat(Solid(tag, shape, material), pattern)
    return Stranded(Symbol(tag, "_fill"), offset(inner, 2shape.r), fill,
        helical.(course, lay, pattern.r))
end

"""
$(TYPEDSIGNATURES)

Declare a tape of `material`, of any class, wound on the part inside it, as `n` strips side by side on one
course. The cross-section of a strip is a rectangle of width `w` and thickness `t`. Each
strip is bent by a circular pattern of `n` members into an annular sector of the same area
on the outline of that part. The layer that the tape occupies is completed by a fill, as
thick as the tape. Its region is named `<tag>_fill`.

# Keywords

- `w`: width of a strip \\[m\\].
- `t`: thickness of the tape \\[m\\].
- `n`: number of strips. Default: 1.
- `lay`: lay of the tape, as [`helical`](@ref) accepts it, at the radius of the course.
- `gap_frac`: smallest clearance between neighbors, as a fraction of the width of a strip
  \\[dimensionless\\]. Default: `0`, with which the strips can close the circle. Strips on a
  helix do not overlap with `gap_frac = overlength(lay, r) - 1`, where `r` is the radius of
  the course \\[m\\].
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the strips. Default: `:tape`.

# Returns

- A [`Stranded`](@ref) part: the `n` strips, each on its helix, in their fill.

# Errors

- Throws [`OverlapError`](@ref) when the strips do not fit on their course at the clearance `gap_frac`.
"""
function tape(inner::Union{AbstractShape, AbstractCablePart}, material::Material;
        w, t, n::Integer = 1, lay, gap_frac::Real = 0,
        fill = Material(:insulator; electric = (; rho = Inf)), tag = :tape)
    strip = Rectangular(w, t)
    pattern = CircularPattern(n, boundary(inner), strip; gap_frac)
    course = repeat(Solid(tag, strip, material), pattern)
    return Stranded(Symbol(tag, "_fill"), offset(inner, t), fill,
        helical.(course, lay, pattern.r))
end

"""
$(TYPEDSIGNATURES)

Return the placements of three cables of `design` in a trefoil formation about `at`. The
centers lie on the vertices of an equilateral triangle of side `spacing`, at ``90°``,
``210°`` and ``330°`` on the circle of radius ``s / \\sqrt{3}``, where ``s`` is `spacing`
\\[m\\]. Each cable has the rotation of `at`.

# Keywords

- `spacing`: distance between the centers of neighbors \\[m\\]. The cables touch when it equals
  the outer diameter of `design`.
- `at`: [`Placement`](@ref) of the center of the formation. Default: the origin.

# Returns

- A vector of [`Placement`](@ref)s, one per cable, for [`build`](@ref)`(CableSystem, …)`.

# Errors

- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.
"""
function trefoil(design::CableDesign{T}; spacing::Real, at::Placement = Placement(0, 0)) where {T}
    radius = far(boundary(design))
    spacing + tolerance(radius) >= 2radius || throw(DomainError(spacing,
        "a trefoil of the cable $(design.id) takes a spacing of at least its outer " *
        "diameter, $(2radius) m"))
    S = promote_type(T, typeof(spacing))
    course = placements(
        CircularPattern(3; r = spacing / sqrt(S(3)), start_angle = S(π) / 2),
        Circular(radius))
    return [at * Placement(member.x, member.y) for member in course]
end

"""
$(TYPEDSIGNATURES)

Return the placements of `n` cables of `design` in a flat formation about `at`: the centers
on a line in the direction `angle`, `spacing` apart, at the placements of a
[`LinearPattern`](@ref). The direction `0` is horizontal and `π / 2` vertical. Each cable
has the rotation of `at`.

# Keywords

- `n`: number of cables.
- `spacing`: distance between the centers of neighbors \\[m\\]. The cables touch when it equals
  the outer diameter of `design`.
- `angle`: direction of the line \\[rad\\]. Default: `0`.
- `at`: [`Placement`](@ref) of the center of the formation. Default: the origin.

# Returns

- A vector of [`Placement`](@ref)s, one per cable, for [`build`](@ref)`(CableSystem, …)`.

# Errors

- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.
"""
function flat(design::CableDesign; n::Integer, spacing::Real, angle::Real = 0,
        at::Placement = Placement(0, 0))
    pattern, member = LinearPattern(n, spacing, angle), Circular(far(boundary(design)))
    return [at * place for place in placements(validate(pattern, member), member)]
end
