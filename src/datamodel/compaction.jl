# Compaction: the round wires of a strand pressed into the container of their group. A
# group presses its strand where the declaration says so, by a `Compaction` around the
# wires. This file has the node, the layouts of pressed wires and every method on them.

"""
$(TYPEDEF)

Lay out the pressed wires of a strand as the cells of a power diagram of their places in
the round strand. Each wire keeps its area, and takes its share of the voids of the round
strand. A wire is flat beside another wire or a straight side of the container, and round
elsewhere. `compact` gives the rule.

A layout applied to a part declares the [`Compaction`](@ref) of that part.
"""
struct PowerDiagram
    PowerDiagram() = new()
end

"""
$(TYPEDEF)

Declare that a group presses the wires of its strand into its container. The compaction is
the contents of the [`Group`](@ref), around the round regions and the courses of round
wires of the strand. The regions of the wires take the pressed outlines that the layout
gives. In the resolved part each wire is the round wire at the centroid of its outline,
with its lay of the round strand.

A group without a compaction presses nothing, and its contents lie within its container.

$(TYPEDFIELDS)
"""
struct Compaction{L <: PowerDiagram, P <: AbstractCablePart} <: AbstractCablePart
    "Layout of the pressed wires in the container."
    layout::L
    "Wires of the strand: round regions and courses of round wires."
    part::P
    function Compaction(layout::L,
            part::P) where {L <: PowerDiagram, P <: AbstractCablePart}
        return new{L, P}(layout, part)
    end
end

(layout::PowerDiagram)(part::AbstractCablePart) = Compaction(layout, part)

# The fill of the group declares the container, and the compaction is its contents.
function resolve(::Union{EmptyBoundary, AbstractShape}, ::Compaction, ::Vector{CablePart})
    throw(ArgumentError(
        "a Compaction is the contents of a Group, whose fill declares the container of the pressed wires"))
end

"""
$(TYPEDSIGNATURES)

Resolve a group that presses the wires of its strand into its container. The wires resolve
as they lie in the round strand, and `compact` gives each its pressed outline by
the layout of the compaction. The regions of the wires take these outlines. The fill takes
the container minus the outlines, and joins `regions` after the wires.

# Returns

- The pair of the resolved group and the outline of its fill. Its contents are the
  compaction of the resolved wires, each round at the centroid of its outline.
"""
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        group::Group{<:Region, <:Compaction}, regions::Vector{CablePart})
    container = resolve(outline, group.fill.primitive)
    start = length(regions)
    wires = resolve(outline, group.contents.part, regions).first
    outlines = compact(group.contents.layout, container,
        [regions[index].shape for index in (start + 1):length(regions)], group.fill)
    for (k, shape) in enumerate(outlines)
        regions[start + k] = CablePart(regions[start + k].source, shape)
    end
    pressed = compact([centroid(shape) for shape in outlines], wires)
    holes = [boundary(regions[start + k].shape)
             for k in findall(resolve(Bool[], pressed))]
    push!(regions, CablePart(group.fill, PerforatedShape(container, holes)))
    return Pair{AbstractCablePart, AbstractShape}(
        Group(last(regions), Compaction(group.contents.layout, pressed)),
        boundary(container))
end

# A resolved compaction is its wires for the tables of a design, for the strands of a
# terminal and for the walks of a part.
function resolve(rows::NamedTuple, scope::Vector{Int}, compaction::Compaction)
    return resolve(rows, scope, compaction.part)
end
function resolve(outermost::Vector{Bool}, compaction::Compaction)
    resolve(outermost, compaction.part)
end
function resolve(strands::Vector, at::Placement, ℓ::Real, N::Real, compaction::Compaction)
    return resolve(strands, at, ℓ, N, compaction.part)
end
boundary(compaction::Compaction) = boundary(compaction.part)
Base.foreach(f, compaction::Compaction) = foreach(f, compaction.part)
Base.map(f, compaction::Compaction) = Compaction(compaction.layout, map(f, compaction.part))
function Base.:(==)(a::Compaction, b::Compaction)
    return a.layout == b.layout && a.part == b.part
end
function Base.hash(compaction::Compaction, h::UInt)
    return hash(compaction.part, hash(compaction.layout, hash(:Compaction, h)))
end

# The flattened form of a group of pressed wires is that of the group of its wires, round
# at their places.
function flatten(items::Vector{AbstractCablePart}, group::Group{<:CablePart, <:Compaction})
    return flatten(items, Group(group.fill, group.contents.part))
end

"""
$(TYPEDSIGNATURES)

Press the round `wires` of a strand into `container` by the layout `layout`, and return the
outline of each pressed wire. Each wire keeps its area. The outlines take the number type
that the container and the wires promote to. `fill` is the fill region of the group, whose
tag the errors give.

# Errors

- Throws `DomainError` when the wires have the area of the container within the tolerance,
  or more. The error gives both areas and the radii that fit.
- Throws `DomainError` with the tag of `fill` when the method does not find the pressed
  outlines. The error that says why follows it as its cause.
- Throws `ArgumentError` for contents other than round wires, and for a container with a
  bore.
"""
function compact(layout::PowerDiagram,
        container::Union{Circle, Sector, Ellipse, Rectangle, Polygon, ArcPolygon},
        wires::Vector{<:Circle}, fill::Region)
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    outline = Contour(map(x -> convert(T, x), container))
    discs = [map(x -> convert(T, x), wire) for wire in wires]
    Ω, metal = area(outline), sum(area, discs)
    nominal(1 - metal / Ω) > tolerance(one(T)) || throw(DomainError(metal,
        "the $(length(wires)) wires inside :$(fill.tag) have the area $metal m², and " *
        "its container has $Ω m². Pressed wires keep their area. They fit with radii below " *
        "$(sqrt(Ω / metal)) times theirs, or in a container of more area than theirs"))
    try
        return compact(layout, outline, discs)
    catch failure
        failure isa DomainError || rethrow()
        throw(DomainError(fill.tag,
            "the wires inside :$(fill.tag) take no pressed outlines in its container"))
    end
end

function compact(::PowerDiagram, container::AbstractShape, shapes::Vector, fill::Region)
    throw(ArgumentError(
        "the compaction inside :$(fill.tag) presses round wires into a circle, a sector, an ellipse, a rectangle, " *
        "a polygon or an arc polygon; it has $(length(shapes)) regions of the types " *
        "$(unique(nameof.(typeof.(shapes)))) in a container of the type $(nameof(typeof(container)))"))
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
function compact(::PowerDiagram, outline::Contour{T}, wires::Vector{Circle{T}}) where {T}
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
    return [compact(cell, Circle(r, Placement((site in cell ? site : centroid(cell))...)))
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
function compact(cell::Contour{T}, wire::Circle{T}) where {T}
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
# the wire from there to its place.
function compact(places::Vector{<:NTuple{2, Real}},
        repeat::Repeat{<:AbstractVector{<:Placement}, <:CablePart})
    return Stack(AbstractCablePart[Repeat([Placement(at.x, at.y)],
                                       Repeat(
                                           [Placement((popfirst!(places) .-
                                                       (at.x, at.y))...)],
                                           repeat.part))
                                   for at in repeat.pattern])
end
function compact(places::Vector{<:NTuple{2, Real}},
        lay::Lay{<:Helix, <:Repeat{<:AbstractVector{<:Placement}, <:CablePart}})
    return Stack(AbstractCablePart[Lay(lay.helix, wire)
                                   for wire in compact(places, lay.part).items])
end
function compact(places::Vector{<:NTuple{2, Real}}, terminal::Terminal)
    return Terminal(terminal.name, compact(places, terminal.part))
end
function compact(places::Vector{<:NTuple{2, Real}}, stack::Stack)
    return Stack(AbstractCablePart[compact(places, item) for item in stack.items])
end
# A wire that is a region of its own, beside the courses of its strand, lies round at its
# place.
function compact(places::Vector{<:NTuple{2, Real}}, wire::CablePart{<:Region, <:Circle})
    return CablePart(wire.source, Circle(wire.shape.r, Placement(popfirst!(places)...)))
end
function compact(::Vector{<:NTuple{2, Real}}, part::AbstractCablePart)
    throw(DomainError(nameof(typeof(part)),
        "the wires that a group presses into its container are regions and the copies of the courses of a strand; " *
        "a part of another kind must lie within the container"))
end
