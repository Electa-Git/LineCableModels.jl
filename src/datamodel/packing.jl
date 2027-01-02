# `pack` places the round wires of a strand inside a container. This file has the rule that
# moves round wires. A layout that gives the wires other outlines has a file of its own, such
# as `compaction.jl`.

"""
$(TYPEDSIGNATURES)

Place the round `wires` of a strand inside `container` as round wires, and return them with
their outlines there. Each wire keeps its radius, its material and the lay of its helices.
Where each wire lies within `container` and apart from the other wires as it is given, the
wires are not moved. Where one wire crosses `container` or another wire, each wire is moved to
a new place, and no wire crosses another wire or `container`. The circles of the helices are
then moved with the wires, and the declared lay holds on the moved circle. The wires have the
number type to which the container and the wires promote.

Wires that are not round, and the wires of a container with a bore, are returned as they
are given.

# Errors

- Throws `DomainError` with the tags of the wires when the method does not find places for
  them. Its message contains the reason, either the size at which the wires lie apart or
  the centroid of `container` outside it.
"""
function pack(::Type{Circular},
        container::Union{
            Circular, SectorShaped, Elliptic, Rectangular, Polygonal, ArcPolygon},
        wires::AbstractVector{<:Solid{<:Real, <:Circular}})
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    outline = map(Base.Fix1(convert, T), container)
    wires = [map(Base.Fix1(convert, T), wire) for wire in wires]
    discs = [wire.shape for wire in wires]
    fits = all(disc -> disc ⊆ outline, discs) &&
           all(k -> all(j -> isdisjoint(discs[j], discs[k]), 1:(k - 1)), eachindex(discs))
    tags = unique(wire.tag for wire in wires)
    try
        return fits ? wires : pack(outline, wires, pack(Contour(outline), discs))
    catch failure
        failure isa DomainError || rethrow()
        throw(DomainError(tags,
            "the wires $tags take no places in their container: $(failure.msg)"))
    end
end

pack(::Type{Circular}, ::AbstractShape, wires::AbstractVector{<:Solid}) = wires

# The `wires` of a strand with their cross-sections `shapes` in the region of `outline`. A
# layout maps the circle around the round strand to the region: the center to the centroid,
# and each length by the root of the ratio of the two areas. The circles of the helices are
# mapped with it, so that the path of a wire encloses the same part of the area.
function pack(outline::Union{AbstractShape{T}, Contour{T}}, wires::Vector{<:Solid{T}},
        shapes::Vector{<:AbstractShape{T}}) where {T <: Real}
    o = centroid(outline)::Complex{T}
    s = sqrt(area(outline)::T / T(π)) / maximum(wire -> far(wire.shape), wires)
    return [Solid{T}(wire.tag, shape, wire.material,
                (Circular(s * circle.r, Placement(o + s * circle.at(0))) => lay
                for (circle, lay) in wire.helices))
            for (wire, shape) in zip(wires, shapes)]
end

"""
    Stranded(tag, container, material, layout, wires)

Return the stranded part of the `wires` that [`pack`](@ref) places in `container` by
`layout`, in the filler `tag` of `material`. The wires are first brought to the number type to
which the container and the wires promote. `pack` returns round wires inside a container
without a bore, or throws: these wires are not tested against the container again. Any
other wires are tested as the parts of any stranded part are.
"""
function Stranded(tag::Symbol, container::AbstractShape, material::Material, layout,
        wires::AbstractVector{<:Solid})
    # The wire on the center has no helix, and its number type can differ from that of the
    # wires around it. The new vector has the type of its wires, by which `pack` selects its
    # method for round wires.
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    strand = [convert(AbstractCablePart{T}, wire) for wire in wires]
    return Stranded{promote_type(T, eltype(material))}(
        tag, container, material, layout, strand)
end
function Stranded{T}(tag::Symbol,
        container::Union{
            Circular, SectorShaped, Elliptic, Rectangular, Polygonal, ArcPolygon},
        material::Material, layout,
        wires::AbstractVector{<:Solid{<:Real, <:Circular}}) where {T <: Real}
    placed = pack(layout, container, wires)
    inside = AbstractCablePart{T}[convert(AbstractCablePart{T}, wire) for wire in placed]
    holes = AbstractShape{T}[boundary(wire) for wire in inside]
    C = container isa AbstractShape{T} ? container : map(Base.Fix1(convert, T), container)
    return Stranded{T}(
        Solid(tag, PerforatedShape(C, holes), convert(Material{T}, material)), inside)
end
function Stranded{T}(tag::Symbol, container::AbstractShape, material::Material, layout,
        wires::AbstractVector{<:Solid}) where {T <: Real}
    return Stranded(tag, container, material, pack(layout, container, wires))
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
    origin = first(outline.paths)[1](zero(T))
    φ = angle(origin - o)
    radii = [wire.r for wire in wires]
    R = maximum(far, wires)
    ends = cumsum([perimeter(curve) for curve in first(outline.paths)])
    reached = zero(nominal(R))
    for start in 0:11
        places = map(wires) do wire
            iszero(nominal(wire.at(0))) && return o
            θ = (angle(wire.at(0)) - φ) / 2T(π) + start / 72
            along = (θ - floor(nominal(θ))) * ends[end]
            piece = min(searchsortedfirst(ends, along; by = nominal), length(ends))
            from = ends[piece] - perimeter(first(outline.paths)[piece])
            return o +
                   distance(wire.at) / R *
                   (first(outline.paths)[piece]((along - from) / (ends[piece] - from)) - o)
        end
        all(in(outline), places) || continue
        s = one(T)
        for i in eachindex(places), j in (i + 1):length(places)

            s = min(s, abs(places[i] - places[j]) / (radii[i] + radii[j]))
        end
        for (place, r) in zip(places, radii), curve in first(outline.paths)

            s = min(s, distance(curve, place) / r)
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
            return [Circular(wire.r, Placement(place))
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
function pack(outline::Contour{T}, places::Vector{Complex{T}},
        radii::Vector{T})::Union{Nothing, Vector{Complex{T}}} where {T}
    reach = minimum(radii)
    for move in 0:60
        pairs = Tuple{Int, Int, T, Complex{T}}[]
        for i in eachindex(places), j in (i + 1):length(places)

            d = abs(places[i] - places[j])
            nominal(d - radii[i] - radii[j]) < nominal(reach) && push!(pairs,
                (i, j, d - radii[i] - radii[j], (places[i] - places[j]) / d))
        end
        walls = Tuple{Int, T, Complex{T}}[]
        for i in eachindex(places), curve in first(outline.paths)

            foot = curve(apsides(curve, places[i]).near)
            d = abs(places[i] - foot)
            nominal(d - radii[i]) < nominal(reach) &&
                push!(walls, (i, d - radii[i], (places[i] - foot) / d))
        end
        all(gap -> nominal(gap[3]) >= 0, pairs) &&
            all(gap -> nominal(gap[2]) >= 0, walls) && return places
        δ = zeros(Complex{T}, length(places))
        λ, μ = zeros(T, length(pairs)), zeros(T, length(walls))
        for round in 1:300
            worst = zero(T)
            for (k, (i, j, g, a)) in enumerate(pairs)
                Δ = max(-λ[k],
                    (reach / 1e9 - g - real(conj(a) * (δ[i] - δ[j]))) / 2)
                λ[k] += Δ
                δ[i] += Δ * a
                δ[j] -= Δ * a
                worst = max(worst, abs(Δ))
            end
            for (k, (i, g, a)) in enumerate(walls)
                Δ = max(-μ[k], reach / 1e9 - g - real(conj(a) * δ[i]))
                μ[k] += Δ
                δ[i] += Δ * a
                worst = max(worst, abs(Δ))
            end
            nominal(worst) < nominal(reach) / 1e10 && break
        end
        far = abs(δ[argmax(abs.(nominal.(δ)))])
        part = nominal(far) > nominal(reach) / 4 ? reach / 4far : one(T)
        places = places .+ part .* δ
        all(in(outline), places) || break
    end
    return nothing
end
