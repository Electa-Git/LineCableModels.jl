"""
$(TYPEDEF)

One section of the route of a line: line parameters, a length, and the node to which each
conductor is connected at the two ends of the section. A route is a vector of sections, in order
from its first end to its last.

A node is an integer. At a joint, the conductors of the two sections with the same node are
connected. The node 0 is the earth, and a conductor connected to it has zero voltage at that end. A
node of one side of a joint only is open, and so is a node of one end of the route only: the
conductors connected to it have no other current there.

`Section(line, line_length)` connects each conductor to the node of its row at the two ends.
[`bothends`](@ref), [`singlepoint`](@ref), [`crossbonded`](@ref) and [`transposed`](@ref) build
routes with the usual connections of the sheaths and the phases.

$(TYPEDFIELDS)

# Errors

- Throws `DomainError` where `line_length` is not positive and finite.
- Throws `DimensionMismatch` where `first` or `last` does not contain one node per row of `line`.

# Examples

A cable of 3 km with sheaths grounded at its two ends, followed by 9 km of an overhead line of three
conductors. The cores are the rows 1, 3 and 5 of the cable, and the three conductors are connected to
them:

```julia
route = [bothends(cable, 3e3, :sheath); Section(overhead, 9e3, [1, 3, 5])]
circuit = ExactPi(route)
```
"""
struct Section{T <: Real, L <: LineParameters}
    "Line parameters of the section, per conductor."
    line::L
    "Length of the section \\[m\\]."
    line_length::T
    "Node of each row of `line` at the first end of the section."
    first::Vector{Int}
    "Node of each row of `line` at the last end of the section."
    last::Vector{Int}
    function Section(line::L, line_length::Real, first = axes(line.Z, 1),
            last = first) where {S <: Real, L <: LineParameters{S}}
        isfinite(line_length) && line_length > zero(line_length) ||
            throw(DomainError(line_length, "line_length must be positive and finite"))
        length(first) == length(last) == size(line.Z, 1) || throw(DimensionMismatch(
            "a section of $(size(line.Z, 1)) conductors has $(length(first)) nodes at its " *
            "first end and $(length(last)) at its last"))
        T = promote_type(S, typeof(float(line_length)))
        return new{T, L}(line, line_length, first, last)
    end
end

# One section per length. For one number the comprehension has no dimension, and `vec` gives it one.
sections(line::LineParameters, lengths) = vec([Section(line, ℓ) for ℓ in lengths])

# The rows of a terminal, in the order of the cables. The label of a bundle joins those of its
# conductors by `+`.
function conductors(line::LineParameters, name::Symbol)
    rows = findall(label -> any(endswith(":$name"), eachsplit(label, "+")), line.terminals)
    isempty(rows) && throw(ArgumentError(
        "no conductor of the line is a terminal :$name. Its conductors are " *
        "$(join(line.terminals, ", ")). A terminal on connection index 0 is eliminated by " *
        "`compute`: connect it to an index of its own"))
    return rows
end

function earthed(line::LineParameters, nodes::Vector{Int}, names)
    nodes = copy(nodes)
    foreach(name -> nodes[conductors(line, name)] .= 0, names)
    return nodes
end

"""
    bothends(line, lengths, names...)
    bothends(route, names...)

Ground conductors at the two ends of a route. At the joints between its sections they are
continuous. For the sheaths of a cable this is the solid bonding [CIGRE2020](@cite).

# Arguments

- `line`: line parameters with the conductors to ground as rows of their own.
- `lengths`: length of the section, or lengths of the sections in order \\[m\\].
- `route`: sections already connected, in place of `line` and `lengths`.
- `names`: terminals to ground, as declared in the design of the cables.

# Returns

- The route, a vector of [`Section`](@ref).

# Errors

- Throws `ArgumentError` where the line has no terminal of a name.

# Examples

```julia
route = bothends(line, 12e3, :sheath)                # grounded at the two ends of 12 km
route = repeat(bothends(line, 4e3, :sheath), 3)      # and at two joints between them
route = repeat(bothends(overhead, 400.0, :shield), 30)   # a shield wire grounded at each tower
```
"""
function bothends(route::AbstractVector{<:Section}, names::Symbol...)
    route = singlepoint(route, names...)
    x = route[end]
    route[end] = Section(x.line, x.line_length, x.first, earthed(x.line, x.last, names))
    return route
end

function bothends(line::LineParameters, lengths, names::Symbol...)
    return bothends(sections(line, lengths), names...)
end

"""
    singlepoint(line, lengths, names...)
    singlepoint(route, names...)

Ground conductors at the first end of a route and leave them open at its last end. At the joints
between its sections they are continuous. For the sheaths of a cable this is the single-point bonding
[CIGRE2020](@cite).

# Arguments

- `line`: line parameters with the conductors to ground as rows of their own.
- `lengths`: length of the section, or lengths of the sections in order \\[m\\].
- `route`: sections already connected, in place of `line` and `lengths`.
- `names`: terminals to ground, as declared in the design of the cables.

# Returns

- The route, a vector of [`Section`](@ref).

# Errors

- Throws `ArgumentError` where the line has no terminal of a name.

# Examples

Sections of 500 m, each with its sheaths grounded at one end, and an earth continuity conductor
grounded at each joint:

```julia
section = bothends(singlepoint(line, 500.0, :sheath), :ecc)
circuit = ExactPi(repeat(section, 24))
```
"""
function singlepoint(route::AbstractVector{<:Section}, names::Symbol...)
    route = copy(route)
    x = route[begin]
    route[begin] = Section(x.line, x.line_length, earthed(x.line, x.first, names), x.last)
    return route
end

function singlepoint(line::LineParameters, lengths, names::Symbol...)
    return singlepoint(sections(line, lengths), names...)
end

# Up to three conductors are one circuit. With more, the circuits have to be given, because a double
# circuit taken as one circuit of six phases remains coupled.
function singlecircuit(n::Int)
    n > 3 && throw(ArgumentError(
        "$n conductors can be more than one circuit. Give the conductors of each, as in " *
        "[[1, 2, 3], [4, 5, 6]]. One circuit of $n phases is [1:$n]"))
    return [1:n]
end

# The conductors of each circuit exchange their nodes cyclically, by `step` positions per section.
function rotated(route::AbstractVector{<:Section}, name::Symbol, circuits, step::Int)
    length(route) > 1 || throw(ArgumentError(
        "a route of one section has no joint at which the conductors :$name are exchanged. Give " *
        "the length of each section, as in (500, 500, 500)"))
    return map(enumerate(route)) do (k, x)
        rows = conductors(x.line, name)
        sort(reduce(vcat, circuits)) == eachindex(rows) || throw(ArgumentError(
            "circuits = $circuits must contain each of the $(length(rows)) conductors :$name " *
            "once, by its position among them"))
        first, last = copy(x.first), copy(x.last)
        for circuit in circuits, nodes in (first, last)

            nodes[rows[circuit]] = circshift(nodes[rows[circuit]], step * (k - 1))
        end
        return Section(x.line, x.line_length, first, last)
    end
end

"""
    crossbonded(line, lengths, name, circuits)
    crossbonded(route, name, circuits)

Cross-bond the sheaths of a route: exchange them cyclically at each joint and ground them at the two
ends [CIGRE2020](@cite). At a joint, the sheath of each cable is connected to that of the cable after
it in the next section. The sheath of the last cable is connected to that of the first.

A major section contains three minor sections, and its sheaths are grounded at its ends.
`crossbonded(line, lengths, name)` with three lengths is one major section, and `repeat` gives a
sectionalized cross-bonding. With all minor sections of the route in `lengths`, the cross-bonding is
continuous.

# Arguments

- `line`: line parameters with the sheaths as rows of their own.
- `lengths`: lengths of the minor sections in order \\[m\\].
- `route`: sections already connected, in place of `line` and `lengths`.
- `name`: terminal of the sheaths, as declared in the design of the cables.
- `circuits`: sheaths of each circuit, by their positions among the conductors of that name. They are
  exchanged in the order given. Default: one circuit, for up to three sheaths.

# Returns

- The route, a vector of [`Section`](@ref).

# Errors

- Throws `ArgumentError` where the route has one section, where the line has no terminal of that name,
  where it has more than three and `circuits` is not given, or where a conductor of that name is in no
  circuit or in more than one.

# Examples

```julia
major = crossbonded(line, (480.0, 510.0, 495.0), :sheath)
circuit = ExactPi(repeat(major, 8))
major = crossbonded(line, fill(500.0, 3), :sheath, [[1, 2, 3], [4, 5, 6]])   # double circuit
```
"""
function crossbonded(route::AbstractVector{<:Section}, name::Symbol,
        circuits = singlecircuit(length(conductors(route[begin].line, name))))
    return rotated(bothends(route, name), name, circuits, 1)
end

function crossbonded(line::LineParameters, lengths, name::Symbol, circuits...)
    return crossbonded(sections(line, lengths), name, circuits...)
end

"""
    transposed(line, lengths, name, circuits)
    transposed(route, name, circuits)

Transpose the phases of a route: exchange the positions of its conductors cyclically at each joint.
From one section to the next, the first position is taken by the second phase, the second by the third,
and the last by the first. After as many sections of equal length as phases, the couplings between the
phases are equal.

The exchange is in the direction opposite to that of [`crossbonded`](@ref). In a route with both, each
sheath circuit lies around a different phase in each of three sections. The conductors of the other
names keep their positions. To move whole cables with continuous sheaths, transpose the route by each
of its terminals.

# Arguments

- `line`: line parameters of the conductors.
- `lengths`: lengths of the sections in order \\[m\\].
- `route`: sections already connected, in place of `line` and `lengths`.
- `name`: terminal of the phases, as declared in the design of the cables.
- `circuits`: phases of each circuit, by their positions among the conductors of that name. They are
  exchanged in the order given. Default: one circuit, for up to three phases.

# Returns

- The route, a vector of [`Section`](@ref).

# Errors

- Throws `ArgumentError` where the route has one section, where the line has no terminal of that name,
  where it has more than three and `circuits` is not given, or where a conductor of that name is in no
  circuit or in more than one.

# Examples

```julia
route = transposed(line, (40e3, 40e3, 40e3), :phase)
route = transposed(line, fill(40e3, 3), :phase, [[1, 2, 3], [6, 5, 4]])   # double circuit
major = transposed(crossbonded(line, fill(500.0, 3), :sheath), :core)
route = transposed(transposed(bothends(line, fill(500.0, 3), :sheath), :core), :sheath)
```
"""
function transposed(route::AbstractVector{<:Section}, name::Symbol,
        circuits = singlecircuit(length(conductors(route[begin].line, name))))
    return rotated(route, name, circuits, -1)
end

function transposed(line::LineParameters, lengths, name::Symbol, circuits...)
    return transposed(sections(line, lengths), name, circuits...)
end
