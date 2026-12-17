# A group packs the wires of its strand into its container where the declaration says so,
# by a `Packing` around the wires. This file has the node, every method on it and the rule
# that places round wires. A layout that gives the wires other outlines has a file of its
# own, such as `compaction.jl`.

"""
$(TYPEDEF)

Declare that the wires of the strand of a group are placed inside its container. The packing
is the contents of the [`Group`](@ref), around the round regions and the courses of round
wires of the strand. `pack` assigns each wire its outline in the container, and the regions
of the wires have these outlines. In the resolved part each wire is the round wire at the
centroid of its outline, with its lay of the round strand.

The parameter `L` is the kind of outline of the wires. `Packing(part)` has `Circular`, and
each wire has its own radius. Where each wire lies within the container at the place of its
course, the wires are not moved. Where one wire crosses the container, each wire is moved to
a new place, and no wire crosses another wire or the container. `Packing(layout, part)` has
the type of a layout, such as [`PowerDiagram`](@ref), with which the wires have other
outlines.

In a group without a packing, the contents are as declared and lie within its container.

$(TYPEDFIELDS)
"""
struct Packing{L, T <: Real, P <: AbstractCablePart{T}} <: AbstractCablePart{T}
    "Wires of the strand: round regions and courses of round wires."
    part::P
    """
    Placement of each resolved wire from its course to the centroid of its outline, in their
    order. It is empty where the wires lie on their courses.
    """
    places::Vector{Placement{T}}
    function Packing{L}(part::P,
            places::Vector{Placement{T}} = Placement{T}[]) where {
            L, T <: Real, P <: AbstractCablePart{T}}
        return new{L, T, P}(part, places)
    end
end

Packing(part::AbstractCablePart) = Packing{Circular}(part)

# The fill of the group declares the container, and the packing is its contents.
function resolve(::Union{EmptyBoundary, AbstractShape}, ::Packing, ::NamedTuple)
    throw(ArgumentError(
        "a Packing is the contents of a Group, whose fill declares the container of the wires"))
end

"""
$(TYPEDSIGNATURES)

Resolve a group with the wires of its strand packed into its container. The wires are
resolved as they lie in the round strand, and `pack` assigns each its outline in the
container. Where `pack` returns other outlines than their own, the regions of the
wires have those outlines. The fill occupies the container minus the outlines, and it
follows the wires in `regions`.

# Returns

- The pair of the resolved group and the outline of its fill. Its contents are the packing
  of the resolved wires, each round at the centroid of its outline.
"""
function resolve(outline::Union{EmptyBoundary, AbstractShape},
        group::Group{T, <:Region{T}, <:Packing{L, T}}, tables::NamedTuple) where {
        T <: Real, L}
    (; regions, outermost) = tables
    container = resolve(outline, group.fill.primitive)
    start, courses = length(regions), length(tables.repeats)
    wires = resolve(outline, group.contents.part, tables).first
    shapes = [regions[index].shape for index in (start + 1):length(regions)]
    # Inference knows the container and the outlines of the wires only as
    # `AbstractShape{T}`. A direct call makes Julia compile `pack` for those abstract types.
    # That code calls functions of Base, such as `float`, on numbers of abstract type. A
    # package such as StaticArrays or Makie adds methods to them, and Julia then discards
    # that code and its precompiled copy. Julia infers no call of a function read from a
    # `Ref{Any}`, so it compiles `pack` at run time for the concrete types alone.
    # `test/workload.jl` fails on a recompiled method of the package.
    outlines = Ref{Any}(pack)[](
        group.contents, container, shapes, group.fill)::Vector{<:AbstractShape{T}}
    if outlines !== shapes
        for (k, shape) in enumerate(outlines)
            regions[start + k] = CablePart(regions[start + k].source, shape)
        end
        # A course keeps its wires, each at the centroid of its new outline.
        for c in (courses + 1):length(tables.repeats)
            (; copies) = tables.repeats[c]
            tables.repeats[c] = (
                placements = Placement{T}[Placement(
                                              centroid(regions[only(copy)].shape)::Tuple{
                                              T, T}...)
                                          for copy in copies],
                copies = copies)
        end
    end
    packing = outlines === shapes ? Packing{L}(wires) :
              validate(
        Packing{L}(wires,
            Placement{T}[Placement(((centroid(shape)::Tuple{T, T}) .-
                                    (centroid(wire)::Tuple{T, T}))...)
                         for (shape, wire) in zip(outlines, shapes)]),
        wires)
    holes = AbstractShape{T}[boundary(regions[k].shape)
                             for k in (start + 1):length(regions) if outermost[k]]
    push!(regions, CablePart(group.fill, PerforatedShape(container, holes)))
    push!(fill!(outermost, false), true)
    return Pair{AbstractCablePart{T}, AbstractShape{T}}(
        validate(Group(last(regions), packing), tables, start),
        boundary(container))
end

# A resolved packing is its wires for the strands of a terminal and for the walks of a part.
# The lay of a packed wire is that of its course. Its strand is the round wire at its place, which
# its center gives alone.
function strands(packing::Packing{L, T}) where {L, T <: Real}
    table = strands(packing.part)
    isempty(packing.places) && return table
    metal = Bool[]
    foreach(wire -> push!(metal, wire.source.material isa CONDUCTOR), packing.part)
    return Strand{T}[merge(strand,
                         (S = Circular((strand.S::Circular{T}).r,
                             Placement(at(centroid(strand.S::Circular{T}))...)),))
                     for (strand, at) in zip(table, packing.places[metal])]
end
boundary(packing::Packing) = boundary(packing.part)
Base.foreach(f, packing::Packing) = foreach(f, packing.part)
Base.isempty(packing::Packing) = isempty(packing.part)
function Base.map(f::F, packing::Packing{L}) where {F, L}
    part = map(f, packing.part)
    return Packing{L}(part, Placement{eltype(part)}[map(f, at) for at in packing.places])
end
function Base.:(==)(a::Packing{L}, b::Packing{L}) where {L}
    return a.part == b.part && a.places == b.places
end
function Base.hash(packing::Packing{L}, h::UInt) where {L}
    return hash(packing.places, hash(packing.part, hash(L, hash(:Packing, h))))
end

"""
$(TYPEDSIGNATURES)

Place the round `wires` of a strand inside `container`, and return the outline of each wire,
a circle of its radius. Where each wire lies within `container` at the place of its course,
the method returns `wires` itself. Where one wire crosses `container`, each wire is moved to
a new place, and no wire crosses another wire or `container`. The new outlines have the
number type to which the container and the wires promote. `fill` is the fill region of the
group, and its tag is part of the error messages.

# Errors

- Throws `DomainError` with the tag of `fill` when the method does not find places for the
  wires. Its message contains the reason, either the size at which the wires lie apart or
  the centroid of `container` outside it.
"""
function pack(::Packing{Circular},
        container::Union{
            Circular, SectorShaped, Elliptic, Rectangular, Polygonal, ArcPolygon},
        wires::Vector{<:Circular}, fill::Region)
    all(wire -> wire ⊆ container, wires) && return wires
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    try
        return pack(Contour(map(x -> convert(T, x), container)),
            [map(x -> convert(T, x), wire) for wire in wires])
    catch failure
        failure isa DomainError || rethrow()
        throw(DomainError(fill.tag,
            "the wires inside :$(fill.tag) take no places in its container: $(failure.msg)"))
    end
end

# A packing moves round wires alone. Other contents, and the contents of a container with
# a bore, lie within the container as their declaration places them.
function pack(::Packing{Circular}, container::AbstractShape, shapes::Vector,
        fill::Region)
    foreach(shape -> validate(shape, fill, container), shapes)
    return shapes
end

"""
$(TYPEDSIGNATURES)

Return the round `wires` of a strand at places in the region that `outline` bounds, where
no wire crosses another wire or the outline. The radius of each wire is unchanged.

The method first lays each wire on a copy of the outline, scaled about the centroid of
the region by ``ρ/R``. Here ``ρ`` is the distance of the wire from the center of the round
strand. ``R`` is the radius of the circle about that center around the strand.

The angle ``θ`` of a wire in the round strand is counted from the direction of the first
point of the outline, as seen from the centroid. The wire lies at the part ``θ/2π`` of the
length of its copy, from that first point. Inside one curve of the outline, the part of its
length is the part of its parameter. The wire on the center lies on the centroid. A strand
and a container turned together so have the same first places, turned.

The outer course so follows the outline, and the wires lie apart at some part ``s`` of
their radii.

The wires are then grown in stages. Each stage raises ``s`` by 2 %, and
`pack(outline, places, radii)` moves the wires the least that parts them at that size. The
rise of the next stage is halved where the wires do not part. The growth ends at ``s = 1``,
where each wire has its radius, or when the rise falls below 0.02 %.

A growth that ends below ``s = 1`` is started again from other first places: each wire is
moved along its copy by 1/72 of its length. The method returns the places of the first of
twelve such starts that ends at ``s = 1``.

# Errors

- Throws `DomainError` when the centroid of the region lies outside it: the copies of the
  outline about it then extend outside the region.
- Throws `DomainError` when the growth ends below ``s = 1`` from each of the twelve
  starts. The error message contains the largest ``s`` of the twelve.
"""
function pack(outline::Contour{T}, wires::Vector{Circular{T}}) where {T}
    o = centroid(outline)
    o in outline || throw(DomainError(o,
        "the centroid of the container lies outside it, and this layout places the " *
        "courses on copies of its outline about the centroid"))
    origin = outline.outer[1](zero(T))
    φ = atan(origin[2] - o[2], origin[1] - o[1])
    radii = [wire.r for wire in wires]
    R = maximum(support, wires)
    ends = cumsum([turn(curve).length for curve in outline.outer])
    reached = zero(nominal(R))
    for start in 0:11
        places = map(wires) do wire
            iszero(nominal(wire.at.x)) && iszero(nominal(wire.at.y)) && return o
            θ = (atan(wire.at.y, wire.at.x) - φ) / 2T(π) + start / 72
            along = (θ - floor(nominal(θ))) * ends[end]
            piece = min(searchsortedfirst(ends, along; by = nominal), length(ends))
            from = ends[piece] - turn(outline.outer[piece]).length
            return o .+
                   (distance(wire.at) / R) .*
                   (outline.outer[piece]((along - from) / (ends[piece] - from)) .- o)
        end
        all(in(outline), places) || continue
        s = one(T)
        for i in eachindex(places), j in (i + 1):length(places)

            s = min(s, hypot((places[i] .- places[j])...) / (radii[i] + radii[j]))
        end
        for (place, r) in zip(places, radii), curve in outline.outer

            s = min(s, hypot((place .- curve(apsides(curve, place).near))...) / r)
        end
        # Wires on one first place lie apart at no size.
        nominal(s) > 0 || continue
        rise = 0.02
        while nominal(s) < 1 && rise > 2e-4
            grown = min(one(T), s * (1 + rise))
            parted = pack(outline, places, grown .* radii)
            if parted === nothing
                rise /= 2
            else
                places, s = parted, grown
            end
        end
        nominal(s) < 1 ||
            return [Circular(wire.r, Placement(place...))
                    for (wire, place) in zip(wires, places)]
        reached = max(reached, nominal(s))
    end
    throw(DomainError(reached,
        "at their radii the wires cross. They lie apart with radii of $reached times theirs"))
end

"""
$(TYPEDSIGNATURES)

Move the round wires of `radii` at `places` until no wire crosses another wire or the
outline, and return their places. Return `nothing` when the wires still cross after 60
moves, or when a wire is moved out of the region.

A gap is the distance of two wires less their radii. The distance of a wire from a curve
of the outline less its radius is a gap too. A move is the least one, in the sum of the
squares of the displacements ``δ``, with which each gap ``g_k`` is opened to first order:
``g_k + a_k·δ ≥ ε``. Here ``a_k`` is the gradient of the gap by the places, and ``ε`` is
``10^{-9}`` of the least radius. The gaps under the least radius are counted.

Hildreth's method finds the move. It visits each gap, one after the other. For gap ``k``
it adds ``Δ a_k`` to ``δ`` and ``Δ`` to the multiplier ``λ_k``, with

```math
Δ = \\max\\left(-λ_k,\\ \\frac{ε - g_k - a_k·δ}{|a_k|^2}\\right).
```

It stops when no ``Δ`` exceeds ``10^{-10}`` of the least radius, or after 300 rounds. The
displacement of each wire in a move is at most a quarter of the least radius.
"""
function pack(outline::Contour{T}, places::Vector{NTuple{2, T}},
        radii::Vector{T})::Union{Nothing, Vector{NTuple{2, T}}} where {T}
    reach = minimum(radii)
    for move in 0:60
        pairs = Tuple{Int, Int, T, NTuple{2, T}}[]
        for i in eachindex(places), j in (i + 1):length(places)

            d = hypot((places[i] .- places[j])...)
            nominal(d - radii[i] - radii[j]) < nominal(reach) && push!(pairs,
                (i, j, d - radii[i] - radii[j], (places[i] .- places[j]) ./ d))
        end
        walls = Tuple{Int, T, NTuple{2, T}}[]
        for i in eachindex(places), curve in outline.outer

            foot = curve(apsides(curve, places[i]).near)
            d = hypot((places[i] .- foot)...)
            nominal(d - radii[i]) < nominal(reach) &&
                push!(walls, (i, d - radii[i], (places[i] .- foot) ./ d))
        end
        all(gap -> nominal(gap[3]) >= 0, pairs) &&
            all(gap -> nominal(gap[2]) >= 0, walls) && return places
        δ = fill((zero(T), zero(T)), length(places))
        λ, μ = zeros(T, length(pairs)), zeros(T, length(walls))
        for round in 1:300
            worst = zero(T)
            for (k, (i, j, g, a)) in enumerate(pairs)
                Δ = max(-λ[k],
                    (reach / 1e9 - g - a[1] * (δ[i][1] - δ[j][1]) -
                     a[2] * (δ[i][2] - δ[j][2])) / 2)
                λ[k] += Δ
                δ[i] = δ[i] .+ Δ .* a
                δ[j] = δ[j] .- Δ .* a
                worst = max(worst, abs(Δ))
            end
            for (k, (i, g, a)) in enumerate(walls)
                Δ = max(-μ[k], reach / 1e9 - g - a[1] * δ[i][1] - a[2] * δ[i][2])
                μ[k] += Δ
                δ[i] = δ[i] .+ Δ .* a
                worst = max(worst, abs(Δ))
            end
            nominal(worst) < nominal(reach) / 1e10 && break
        end
        far = hypot(δ[argmax([hypot(nominal.(shift)...) for shift in δ])]...)
        part = nominal(far) > nominal(reach) / 4 ? reach / 4far : one(T)
        places = [place .+ part .* shift for (place, shift) in zip(places, δ)]
        all(in(outline), places) || break
    end
    return nothing
end

# The packed wires are regions and the copies of the courses of a strand.
function validate(packing::Packing,
        ::Union{CablePart{T, <:Region{T}, <:Circular{T}},
            Repeat{T, <:AbstractVector{Placement{T}}, <:CablePart{T}},
            Lay{T, <:Repeat{T, <:AbstractVector{Placement{T}}, <:CablePart{T}}}}) where {T <:
                                                                                         Real}
    return packing
end
validate(packing::Packing, stack::Stack) = foldl(validate, stack.items; init = packing)
function validate(::Packing, part::AbstractCablePart)
    throw(DomainError(nameof(typeof(part)),
        "the wires that a group packs into its container are regions and the copies of the courses of a strand; " *
        "a part of another kind must lie within the container"))
end
