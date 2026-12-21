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
the frame of the enclosure whose components include it, as `Placement(x, y, φ) => part`
does. In a [`@system`](@ref) block, the placed design is a cable of the system, and each
`name = index` is the conductor index of one of its terminals.

# Arguments

- `part`: component of an enclosure, or design of a cable of a system.
- `(x, y)` or `(x, y, φ)`: coordinates \\[m\\] and angle \\[rad\\] of its
  [`Placement`](@ref).
- `name = index`: conductor index of the terminal `name` of the design, as
  [`build`](@ref)`(CableSystem, …)` accepts it in a connection.

# Returns

- The pair of the [`Placement`](@ref) and the part. With conductor indices, the pair of
  that pair and the connection.
"""
macro at(part, coordinates)
    return :($Placement($(map(esc, coordinates.args)...)) => $(esc(part)))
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
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
polyethylene = Material(:insulator, 1.0e14, 2.3)
phase = Stack(core(copper; r = 2.0e-3), insulation(polyethylene; t = 1.0e-3)) # [m]
pair = @design "pair" begin
    @duct polyethylene shape = Circular(7.0e-3) tag = :filler begin # [m]
        @at Terminal(:a, phase) (-3.5e-3, 0.0)
        @at Terminal(:b, phase) (3.5e-3, 0.0)
    end
end
@assert r_ex(pair.outer) ≈ 7.0e-3
# output
```
"""
macro duct(material, arguments...)
    keywords = [Expr(:kw, assignment.args[1], esc(assignment.args[2]))
                for assignment in arguments[1:(end - 1)]]
    parts = [esc(part) for part in last(arguments).args if !(part isa LineNumberNode)]
    return :($duct($(esc(material)); $(keywords...), components = ($(parts...),)))
end

"""
    @system id line_length = value begin
        cables...
    end

Build the system `id` of the cables of a line, as [`build`](@ref)`(CableSystem, …)` does.
Each line of the block is a design that [`@at`](@ref) places, or the cables of a formation,
[`@trefoil`](@ref) or [`@flat`](@ref), with the conductor index of each terminal.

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
        let cables = vcat($(lines...))
            $build($CableSystem, [cable.first.second for cable in cables],
                [cable.first.first for cable in cables];
                connections = [cable.second for cable in cables], id = $(esc(id)),
                $keyword)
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
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
circuit = @system "circuit" line_length = 1000.0 begin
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
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
wire = @design "bare_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
end
pair = @system "pair" line_length = 1000.0 begin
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

Declare a solid round conductor of `material` at the center of the cable.

# Keywords

- `r`: radius \\[m\\].
- `tag`: name of the region. Default: `:core`.

# Returns

- A [`Region`](@ref) with a [`Circular`](@ref) of radius `r`.
"""
core(material::Material; r, tag = :core) = Region(tag, Circular(r), material)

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
center of a hollow conductor. It accepts the keywords of [`solid`](@ref), with the default
tag `:filler`.
"""
filler(material::Material; shape, tag = :filler) = Region(tag, shape, material)

"""
$(TYPEDSIGNATURES)

Declare a duct: the container `shape`, filled with `material` around the components inside
it. A pipe is a duct with a conductive layer around it.

# Keywords

- `shape`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of the
  part before the duct in its stack.
- `components`: parts inside the container. They are a tuple of the placed parts that
  [`@at`](@ref) gives, or a [`Repeat`](@ref) of a part.
- `tag`: name of the region of the fill. Default: `:duct`.

# Returns

- An [`Enclosure`](@ref) of the fill region around `components`.

# Errors

- Building the design throws `DomainError` when a region of `components` extends beyond the
  container.
"""
function duct(material::Material; shape, components::Union{Tuple, Repeat},
        tag = :duct)
    return Enclosure(Region(tag, shape, material), components)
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
screen. It accepts the keywords of [`insulation`](@ref), with the default tag `:screen`.
"""
screen(material::Material; t, tag = :screen) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a sheath layer of `material` around the part inside it. It accepts the keywords of
[`insulation`](@ref), with the default tag `:sheath`.
"""
sheath(material::Material; t, tag = :sheath) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a bedding layer of `material` around the part inside it. It accepts the keywords of
[`insulation`](@ref), with the default tag `:bedding`.
"""
bedding(material::Material; t, tag = :bedding) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a jacket layer of `material` around the part inside it. It accepts the keywords of
[`insulation`](@ref), with the default tag `:jacket`.
"""
jacket(material::Material; t, tag = :jacket) = Region(tag, Offset(t), material)

"""
$(TYPEDSIGNATURES)

Declare a stranded conductor of `material`: courses of round wires or rectangular strands
inside the outline declared by `boundary`. A fill occupies `boundary` outside the wires
and sectors, and its region is named `<tag>_fill`.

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
- `lay`: lay of every course or one per course, as [`Helix`](@ref) accepts it.
- `boundary`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of
  the part inside the conductor.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `start_angle`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: name of the regions of the courses. Default: `:stranded`.
- `packing`: declaration of the placement of the wires in the group, applied to the courses.
  Default: [`Packing`](@ref), with which each wire is round. With a layout such as
  [`PowerDiagram`](@ref)`()`, the wires have other outlines. With `identity`, each wire is
  left at the place of its course.

# Returns

- A [`Group`](@ref) of the fill region around the [`Packing`](@ref) of a [`Stack`](@ref)
  of the laid [`Repeat`](@ref) of each course.

# Errors

- Throws `DimensionMismatch` when `lay` or `start_angle` has neither one value nor one per course.
- Throws `DomainError` when a course does not fit on the course inside it.
- Throws `DomainError` when round wires do not fit in `boundary` at their radii, or when
  a rectangular strand crosses `boundary`.
- Throws `DomainError` when the pressed wires have at least the area of `boundary`.
- Throws `DomainError` when a rectangular strand has no part inside its course to bend
  around.
"""
function stranded(material::Material; shape,
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator, Inf), start_angle = 0, tag = :stranded, packing = Packing)
    courses = broadcast(n, lay, start_angle) do count, ratio, angle
        return Repeat(
            CircularPattern(count; r = Offset(0), start_angle = angle, lay = Helix(ratio)),
            Region(tag, shape, material))
    end
    return Group(Region(Symbol(tag, "_fill"), boundary, fill), packing(Stack(courses...)))
end

"""
$(TYPEDSIGNATURES)

Declare a rope: courses of the part `member` inside the outline declared by `boundary`.
The member is a part such as a stranded conductor. The courses lie as those of
[`stranded`](@ref) do. A course of one member with no part inside it is the member on the
center of the cable. A fill occupies `boundary` outside the members, and its region is
named `<tag>_fill`.

A wire is lengthened by the lay of its course and by the lays inside its member. The turns
of the lay of a course apply to each wire of its members. The turns of a lay inside a member
apply to the conductor only for the member on the center of the cable.

# Keywords

- `n`: number of members in each course, from the inside out.
- `lay`: lay of every course or one per course, as [`Helix`](@ref) accepts it.
- `boundary`: container of the fill: a primitive, or an [`Offset`](@ref) from the outline of
  the part inside the rope.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `start_angle`: angle of the first member of every course \\[rad\\], or one angle per course.
  Default: `0`.
- `tag`: prefix of the name of the fill region. Default: `:rope`.

# Returns

- A [`Group`](@ref) of the fill region around a [`Stack`](@ref) of the laid
  [`Repeat`](@ref) of each course.

# Errors

- Throws `DimensionMismatch` when `lay` or `start_angle` has neither one value nor one per course.
- Throws `DomainError` when a course does not fit on the course inside it, or when a member
  crosses `boundary`.
"""
function rope(member::AbstractCablePart;
        n::Union{Tuple{Vararg{Integer}}, AbstractVector{<:Integer}}, lay, boundary,
        fill = Material(:insulator, Inf), start_angle = 0, tag = :rope)
    courses = broadcast(n, lay, start_angle) do count, ratio, angle
        return Repeat(
            CircularPattern(count; r = Offset(0), start_angle = angle, lay = Helix(ratio)),
            member)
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
  the center, such as sectors, have `r = 0`.
- `names`: name of the terminal of each core.
- `start_angle`: angle of the first core \\[rad\\]. Default: `0`.

# Returns

- A tuple of one placed part per name, each a [`Terminal`](@ref) of that name around the
  part of `member`. They are the components of an [`Enclosure`](@ref).

# Errors

- Building the design throws `DomainError` when two cores overlap.
"""
function cores(member::Terminal{T}; r::Real, names, start_angle::Real = 0) where {T}
    angles = start_angle .+ 2T(π) .* (0:(length(names) - 1)) ./ length(names)
    return Tuple(Placement(r * cos(φ), r * sin(φ), φ) => Terminal(name, member.part)
    for (name, φ) in zip(names, angles))
end

"""
$(TYPEDSIGNATURES)

Declare a course of round wires of `material` laid on the part inside it. The wires lie at
no offset from the outline of that part. The layer that they occupy is completed by a fill,
as thick as their diameter. Its region is named `<tag>_fill`. The tag is the role of the
course, such as `:screen` or `:armor`.

# Keywords

- `shape`: cross-section of one wire, a [`Circular`](@ref).
- `n`: number of wires.
- `lay`: lay of the course, as [`Helix`](@ref) accepts it.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the wires. Default: `:wires`.

# Returns

- A [`Group`](@ref) of the fill region around the laid [`Repeat`](@ref) of the wires.

# Errors

- Throws `DomainError` when the wires do not fit on their course.
"""
function wires(material::Material; shape::Circular, n::Integer, lay,
        fill = Material(:insulator, Inf), tag = :wires)
    course = Repeat(CircularPattern(n; r = Offset(0), lay = Helix(lay)),
        Region(tag, shape, material))
    return Group(Region(Symbol(tag, "_fill"), Offset(2shape.r), fill), course)
end

"""
$(TYPEDSIGNATURES)

Declare a tape of `material` wound on the part inside it, as `n` strips side by side on one
course. The cross-section of a strip is a rectangle of width `w` and thickness `t`. Each
strip is bent by a circular pattern of `n` members into an annular sector of the same area
on the outline of that part. The layer that the tape occupies is completed by a fill, as
thick as the tape. Its region is named `<tag>_fill`.

# Keywords

- `w`: width of a strip \\[m\\].
- `t`: thickness of the tape \\[m\\].
- `n`: number of strips. Default: 1.
- `lay`: lay of the tape, as [`Helix`](@ref) accepts it.
- `fill`: material of the fill. Default: an insulator with infinite resistivity and unit
  relative permittivity and permeability.
- `tag`: name of the regions of the strips. Default: `:tape`.

# Returns

- A [`Group`](@ref) of the fill region around the laid [`Repeat`](@ref) of the `n`
  strips.

# Errors

- Throws `DomainError` when the strips do not fit on their course.
"""
function tape(material::Material; w, t, n::Integer = 1, lay,
        fill = Material(:insulator, Inf), tag = :tape)
    course = Repeat(CircularPattern(n; r = Offset(0), lay = Helix(lay)),
        Region(tag, Rectangular(w, t), material))
    return Group(Region(Symbol(tag, "_fill"), Offset(t), fill), course)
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
    radius = far(design.outer)
    spacing + tolerance(radius) >= 2radius || throw(DomainError(spacing,
        "a trefoil of the cable $(design.id) takes a spacing of at least its outer " *
        "diameter, $(2radius) m"))
    course = placements(CircularPattern(3; r = spacing / sqrt(3), start_angle = T(π) / 2),
        Circular(radius))
    return [at * Placement(member.x, member.y) for member in course.placements]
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
    pattern, member = LinearPattern(n, spacing, angle), Circular(far(design.outer))
    course = placements(validate(pattern, member), member)
    return [at * place for place in course.placements]
end
