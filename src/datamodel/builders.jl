"""
    @design id begin
        parts...
    end

Build the cable `id` from the parts of the block, from the inside out, as
[`build`](@ref)`(CableDesign, id, parts...)` does.

# Arguments

- `id`: name of the cable.
- `parts`: declared parts from the inside out, each on its own line of the block.

# Returns

- A [`CableDesign`](@ref).

# Examples

```jldoctest
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
polyethylene = Material(:insulator, 1.0e14, 2.3)
wire = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
    insulation(polyethylene; t = 1.0e-3) # [m]
end
@assert r_ex(wire.outer) ≈ 5.0e-3
# output
```
"""
macro design(id, block)
    parts = [esc(part) for part in block.args if !(part isa LineNumberNode)]
    return :($build($CableDesign, $(esc(id)), $(parts...)))
end

"""
    @terminal name begin
        parts...
    end

Assign the conductive regions of the parts of the block to the terminal `name`, as
[`Terminal`](@ref)`(name, Stack(parts...))` does.

# Arguments

- `name`: name of the terminal, a `Symbol`.
- `parts`: declared parts from the inside out, each on its own line of the block.

# Returns

- A [`Terminal`](@ref).
"""
macro terminal(name, block)
    parts = [esc(part) for part in block.args if !(part isa LineNumberNode)]
    return :($Terminal($(esc(name)), $Stack($(parts...))))
end

"""
    @at part (x, y)
    @at part (x, y, φ)
    @at design (x, y) name = index ...

Place `part` at the coordinates `x` and `y` \\[m\\], turned by the angle `φ` \\[rad\\], in
the frame of the assembly that lists it, as `Placement(x, y, φ) => part` does. In a
[`@system`](@ref) block, the placed design is a cable of the system, and each `name = index`
gives the conductor index of one of its terminals.

# Arguments

- `part`: member of an assembly, or design of a cable of a system.
- `(x, y)` or `(x, y, φ)`: coordinates \\[m\\] and angle \\[rad\\] of its
  [`Placement`](@ref).
- `name = index`: conductor index of the terminal `name` of the design, as
  [`build`](@ref)`(CableSystem, …)` takes it in a connection.

# Returns

- The pair of the [`Placement`](@ref) and the part. With conductor indices, the pair of
  that pair and the connection.
"""
macro at(part, coordinates)
    return :($Placement($(map(esc, coordinates.args)...)) => $(esc(part)))
end
macro at(design, coordinates, connection...)
    indices = [Expr(:kw, line.args[1], esc(line.args[2])) for line in connection]
    return :(($Placement($(map(
        esc, coordinates.args)...)) => $(esc(design))) => $(Expr(:tuple, Expr(:parameters, indices...))))
end

"""
    @assembly begin
        members...
    end

Place the members of the block in the frame of the part that encloses them, as
[`Assembly`](@ref) does. Each line of the block is one member, placed with [`@at`](@ref).

# Arguments

- `members`: pairs of a [`Placement`](@ref) and a part, each on its own line of the block.

# Returns

- An [`Assembly`](@ref).
"""
macro assembly(block)
    members = [esc(member) for member in block.args if !(member isa LineNumberNode)]
    return :($Assembly(($(members...),)))
end

"""
    @system id line_length = value begin
        cables...
    end

Build the system `id` of the cables of a line, as [`build`](@ref)`(CableSystem, …)` does.
Each line of the block is one cable: a design placed with [`@at`](@ref), with the conductor
index of each of its terminals.

# Arguments

- `id`: name of the system.
- `line_length`: length of the line \\[m\\].
- `cables`: the cables, each on its own line of the block.

# Returns

- A [`CableSystem`](@ref).

# Examples

```jldoctest
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
pair = @system "pair" line_length = 1000.0 begin
    @at wire (0.0, -1.0) core = 1
    @at wire (0.1, -1.0) core = 2
end
@assert [row.connection for row in pair.terminals] == [1, 2]
# output
```
"""
macro system(id, line_length, block)
    lines = [esc(line) for line in block.args if !(line isa LineNumberNode)]
    keyword = Expr(:kw, line_length.args[1], esc(line_length.args[2]))
    return quote
        let cables = ($(lines...),)
            $build($CableSystem, [cable.first.second for cable in cables],
                [cable.first.first for cable in cables];
                connections = [cable.second for cable in cables], id = $(esc(id)),
                $keyword)
        end
    end
end

"""
$(TYPEDSIGNATURES)

Declare a solid round conductor of `material` at the center of the cable.

# Keywords

- `r`: radius \\[m\\].
- `tag`: name of the region. Default: `:core`.

# Returns

- A [`Region`](@ref) with a [`Circle`](@ref) of radius `r`.
"""
core(material::Material; r, tag = :core) = Region(tag, Circle(r), material)

"""
$(TYPEDSIGNATURES)

Declare a solid conductor of `material` in the cross-section `shape`, such as a sector or a
tube around a filler.

# Keywords

- `shape`: cross-section of the conductor: a primitive, or an [`Offset`](@ref) from the
  outline of the part inside it.
- `tag`: name of the region. Default: `:core`.

# Returns

- A [`Region`](@ref) of `material` in `shape`.
"""
solid(material::Material; shape, tag = :core) = Region(tag, shape, material)

"""
$(TYPEDSIGNATURES)

Declare a filler of `material` in the cross-section `shape`, such as the oil duct at the
center of a hollow conductor. It takes the keywords of [`solid`](@ref), with the default tag
`:filler`.
"""
filler(material::Material; shape, tag = :filler) = Region(tag, shape, material)

"""
$(TYPEDSIGNATURES)

Declare a duct: the container `shape`, filled with `material` around the sub-cables inside
it. A pipe is a duct with a conductive layer around it.

# Keywords

- `shape`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of the
  part before the duct in its stack.
- `contents`: sub-cables inside the container, such as an [`Assembly`](@ref) or a
  [`Repeat`](@ref) of a part.
- `tag`: name of the region of the fill. Default: `:duct`.

# Returns

- An [`Enclosure`](@ref) of the fill region around `contents`.

# Errors

- The design throws `DomainError` when a region of `contents` leaves the container.
"""
function duct(material::Material; shape, contents::AbstractCablePart, tag = :duct)
    return Enclosure(Region(tag, shape, material), contents)
end

"""
$(TYPEDSIGNATURES)

Declare an insulation layer of `material` around the part inside it.

# Keywords

- `t`: thickness \\[m\\].
- `tag`: name of the region. Default: `:insulation`.

# Returns

- A [`Region`](@ref) at the [`Offset`](@ref) `t` from the outline of the part inside it.
"""
insulation(material::Material; t, tag = :insulation) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a screen layer of `material` around the part inside it, such as a semiconducting
screen. It takes the keywords of [`insulation`](@ref), with the default tag `:screen`.
"""
screen(material::Material; t, tag = :screen) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a sheath layer of `material` around the part inside it. It takes the keywords of
[`insulation`](@ref), with the default tag `:sheath`.
"""
sheath(material::Material; t, tag = :sheath) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a bedding layer of `material` around the part inside it. It takes the keywords of
[`insulation`](@ref), with the default tag `:bedding`.
"""
bedding(material::Material; t, tag = :bedding) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a jacket layer of `material` around the part inside it. It takes the keywords of
[`insulation`](@ref), with the default tag `:jacket`.
"""
jacket(material::Material; t, tag = :jacket) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a stranded conductor of `material`: courses of round wires or rectangular strands
inside the outline that `boundary` declares. A fill takes `boundary` without the wires and
sectors, and its region takes the name `<tag>_fill`.

The first course lies on the part inside the conductor, such as a central wire, a tube or a
filler. With no part inside, it lies about the center of the cable. A course of one wire is
then the wire on the center, and the wires of a larger course touch each other. Each next
course lies on the course inside it, at no offset from its outline. Each course has its own
lay and the angle of its first member. A circular pattern bends a rectangular strand into an
annular sector of the same area, around the part inside its course.

The group packs the wires into `boundary`. Where each wire lies within `boundary` as its
course places it, the wires keep their places. Where a round wire crosses it, each wire
takes a new place where no wire crosses another wire or `boundary`, round and of its
radius. With the layout [`PowerDiagram`](@ref)`()`, the group presses the round wires
into `boundary` instead, as rolls press a round strand into a sector. Each wire then
keeps its area.

A wire that moves keeps the lay of its course. Declare a strand whose wires move about the
center of its own frame, with no part inside it. Its `boundary` is a primitive without a
bore.

# Keywords

- `shape`: cross-section of one strand, a circle or a rectangle.
- `n`: number of members in each course, from the inside out.
- `lay`: lay of every course or one per course, as [`Helix`](@ref) takes it.
- `boundary`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of
  the part inside the conductor.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `φ0`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: name of the regions of the courses. Default: `:stranded`.
- `packing`: declaration of how the group places the wires, applied to the courses.
  Default: [`Packing`](@ref), which keeps each wire round. A layout such as
  [`PowerDiagram`](@ref)`()` gives the wires other outlines. With `identity` the group moves
  nothing.

# Returns

- A [`Group`](@ref) of the fill region around the [`Packing`](@ref) of a [`Stack`](@ref)
  of the [`Lay`](@ref) of each course.

# Errors

- Throws `DimensionMismatch` when `lay` or `φ0` gives neither one value nor one per course.
- Throws `DomainError` when a course does not fit on the course inside it.
- Throws `DomainError` when round wires do not fit in `boundary` at their radii, or when
  a rectangular strand crosses `boundary`.
- Throws `DomainError` when the pressed wires have at least the area of `boundary`.
- Throws `DomainError` when a rectangular strand has no part inside its course to bend
  around.
"""
function stranded(material::Material; shape,
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator, Inf), φ0 = 0, tag = :stranded, packing = Packing)
    courses = broadcast(n, lay, φ0) do count, ratio, angle
        return Lay(Helix(ratio),
            Repeat(CircularPattern(count; r = Offset(0), φ0 = angle),
                Region(tag, shape, material)))
    end
    return Group(Region(Symbol(tag, "_fill"), boundary, fill), packing(Stack(courses...)))
end

"""
$(TYPEDSIGNATURES)

Declare a rope: courses of the part `member` inside the outline that `boundary` declares.
The member is a part such as a stranded conductor. The courses lie as those of
[`stranded`](@ref) do. A course of one member with no part inside it is the member on the
center of the cable. A fill takes `boundary` without the members, and its region takes the
name `<tag>_fill`.

The lay of a course and the lays inside its members both lengthen a wire. The lay of a
course gives its turns to every wire of its members. A lay inside a member gives turns to
the conductor only for the member on the center of the cable.

# Keywords

- `n`: number of members in each course, from the inside out.
- `lay`: lay of every course or one per course, as [`Helix`](@ref) takes it.
- `boundary`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of
  the part inside the rope.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `φ0`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: prefix of the name of the fill region. Default: `:rope`.

# Returns

- A [`Group`](@ref) of the fill region around a [`Stack`](@ref) of the [`Lay`](@ref) of
  each course.

# Errors

- Throws `DimensionMismatch` when `lay` or `φ0` gives neither one value nor one per course.
- Throws `DomainError` when a course does not fit on the course inside it, or when a member
  crosses `boundary`.
"""
function rope(member::AbstractCablePart;
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator, Inf), φ0 = 0, tag = :rope)
    courses = broadcast(n, lay, φ0) do count, ratio, angle
        return Lay(Helix(ratio),
            Repeat(CircularPattern(count; r = Offset(0), φ0 = angle), member))
    end
    return Group(Region(Symbol(tag, "_fill"), boundary, fill), Stack(courses...))
end

"""
$(TYPEDSIGNATURES)

Declare equal cores on a circle about the center of the part that encloses them. Each core
is the part of the terminal `member` under a name of its own, so each is a conductor of its
own. Core ``k = 0, \\ldots, n - 1`` of ``n`` names lies at the angle
``\\phi_k = \\phi_0 + 2 \\pi k / n`` on the circle of radius ``r``, turned by that angle.

# Keywords

- `r`: radius of the circle through the centers of the cores \\[m\\]. Cores declared about
  the center, such as sectors, take `r = 0`.
- `names`: name of the terminal of each core.
- `φ0`: angle of the first core \\[rad\\]. Default: `0`.

# Returns

- An [`Assembly`](@ref) of one member per name, each a [`Terminal`](@ref) of that name
  around the part of `member`.

# Errors

- The design throws `DomainError` when two cores overlap.
"""
function cores(member::Terminal; r::Real, names, φ0::Real = 0)
    angles = φ0 .+ 2π .* (0:(length(names) - 1)) ./ length(names)
    return Assembly(Tuple(Placement(r * cos(φ), r * sin(φ), φ) => Terminal(name, member.part)
    for (name, φ) in zip(names, angles)))
end

"""
$(TYPEDSIGNATURES)

Declare a course of round wires of `material` laid on the part inside it. The wires lie at
no offset from the outline of that part. A fill completes the layer that they occupy, as
thick as their diameter. Its region takes the name `<tag>_fill`. The tag gives the role of
the course, such as `:screen` or `:armor`.

# Keywords

- `shape`: cross-section of one wire, a [`Circle`](@ref).
- `n`: number of wires.
- `lay`: lay of the course, as [`Helix`](@ref) takes it.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the wires. Default: `:wires`.

# Returns

- A [`Group`](@ref) of the fill region around the [`Lay`](@ref) of the wires.

# Errors

- Throws `DomainError` when the wires do not fit on their course.
"""
function wires(material::Material; shape::Circle, n::Integer, lay,
        fill = Material(:insulator, Inf), tag = :wires)
    course = Lay(Helix(lay),
        Repeat(CircularPattern(n; r = Offset(0)), Region(tag, shape, material)))
    return Group(Region(Symbol(tag, "_fill"), Offset(2shape.r), fill), course)
end

"""
$(TYPEDSIGNATURES)

Declare a tape of `material` wound on the part inside it, as `n` strips side by side on one
course. The cross-section of a strip is a rectangle of width `w` and thickness `t`. A circular
pattern of `n` members bends each strip into an annular sector of the same area on the outline
of that part. A fill completes the layer that the tape occupies, as thick as the tape. Its
region takes the name `<tag>_fill`.

# Keywords

- `w`: width of a strip \\[m\\].
- `t`: thickness of the tape \\[m\\].
- `n`: number of strips. Default: 1.
- `lay`: lay of the tape, as [`Helix`](@ref) takes it.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the strips. Default: `:tape`.

# Returns

- A [`Group`](@ref) of the fill region around the [`Lay`](@ref) of a
  [`Repeat`](@ref) of the `n` strips.

# Errors

- Throws `DomainError` when the strips do not fit on their course.
"""
function tape(material::Material; w, t, n::Integer = 1, lay,
        fill = Material(:insulator, Inf), tag = :tape)
    course = Lay(Helix(lay),
        Repeat(CircularPattern(n; r = Offset(0)), Region(tag, Rectangle(w, t), material)))
    return Group(Region(Symbol(tag, "_fill"), Offset(t), fill), course)
end

"""
$(TYPEDSIGNATURES)

Return the placements of three cables of `design` in a trefoil formation about `at`. The
centers lie on the vertices of an equilateral triangle of side `spacing`, at ``90°``,
``210°`` and ``330°`` on the circle of radius ``s / \\sqrt{3}``, where ``s`` is `spacing`
\\[m\\]. Each cable keeps the rotation of `at`.

# Keywords

- `spacing`: distance between the centers of neighbors \\[m\\]. The cables touch when it equals
  the outer diameter of `design`.
- `at`: [`Placement`](@ref) of the center of the formation. Default: the origin.

# Returns

- A vector of [`Placement`](@ref)s, one per cable, for [`build`](@ref)`(CableSystem, …)`.

# Errors

- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.
"""
function trefoil(design::CableDesign; spacing::Real, at::Placement = Placement(0, 0))
    radius = support(design.outer)
    spacing + tolerance(radius) >= 2radius || throw(DomainError(spacing,
        "a trefoil of the cable $(design.id) takes a spacing of at least its outer " *
        "diameter, $(2radius) m"))
    course = placements(CircularPattern(3; r = spacing / sqrt(3), φ0 = π / 2),
        Circle(radius))
    return [at * Placement(member.x, member.y) for member in course.placements]
end

"""
$(TYPEDSIGNATURES)

Return the placements of `n` cables of `design` in a flat formation about `at`: the centers on
a line in the direction `φ`, `spacing` apart, as [`LinearPattern`](@ref) places them. The
direction `0` is horizontal and `π / 2` vertical. Each cable keeps the rotation of `at`.

# Keywords

- `n`: number of cables.
- `spacing`: distance between the centers of neighbors \\[m\\]. The cables touch when it equals
  the outer diameter of `design`.
- `φ`: direction of the line \\[rad\\]. Default: `0`.
- `at`: [`Placement`](@ref) of the center of the formation. Default: the origin.

# Returns

- A vector of [`Placement`](@ref)s, one per cable, for [`build`](@ref)`(CableSystem, …)`.

# Errors

- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.
"""
function flat(design::CableDesign; n::Integer, spacing::Real, φ::Real = 0,
        at::Placement = Placement(0, 0))
    course = placements(LinearPattern(n, spacing, φ), Circle(support(design.outer)))
    return [at * member for member in course.placements]
end
