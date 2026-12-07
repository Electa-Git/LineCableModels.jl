"""
$(TYPEDEF)

Represent a region bounded by one closed path of segments, circular arcs and elliptic arcs.

$(TYPEDFIELDS)
"""
struct ArcPolygon{T <: Real} <: AbstractPrimitive{T}
    "Closed path of curves that bounds the region, counterclockwise, in the frame of the cable."
    outer::Vector{Curve{T}}
    @doc """
    $(TYPEDSIGNATURES)

    Construct a region from its counterclockwise `outer` path, with coordinates in \\[m\\]
    and angles in \\[rad\\], through `validate`.

    `ArcPolygon{T}(outer)` does not check the path. It is used for a path that the
    package derives from a checked one, such as a placed outline.
    """
    function ArcPolygon(outer::Vector{Curve{T}}) where {T <: Real}
        return validate(new{T}(outer))
    end
    # A path that the package derives from a checked one takes no check of its ends.
    function ArcPolygon{T}(outer::Vector{Curve{T}}) where {T <: Real}
        return new{T}(outer)
    end
end

"""
$(TYPEDSIGNATURES)

Check that the outline of `shape` is one closed path, by the checks of `Contour`, and
return `shape`.
Coordinates are in \\[m\\] and angles in \\[rad\\].
"""
function validate(shape::ArcPolygon{T}) where {T}
    Contour(shape.outer, Vector{Curve{T}}[])
    return shape
end

"""
$(TYPEDSIGNATURES)

Return `shape.outer` as the outer path with no holes.
Coordinates are in \\[m\\] and angles in \\[rad\\].
"""
function Contour(shape::ArcPolygon{T}) where {T}
    return Contour{T}(shape.outer, Vector{Curve{T}}[])
end

area(shape::ArcPolygon) = area(Contour(shape))
centroid(shape::ArcPolygon) = centroid(Contour(shape))
perimeter(shape::ArcPolygon) = perimeter(Contour(shape))
boundary(shape::ArcPolygon) = shape

function Base.issubset(B::AbstractShape, A::Union{
        Rectangular, Polygonal, ArcPolygon, SectorShaped})
    container = Contour(A)
    return all(curve -> curve ⊆ container, Contour(B).outer)
end

function Base.issubset(B::AbstractShape, A::Elliptic{T}) where {T}
    container = Contour(A)
    content = Contour(B)
    normals = sort!(
        reduce(vcat,
            vec([map(curve -> mod(direction(curve, t) - T(π) / 2, 2T(π)), path)
                 for t in (0, 1), path in (container.outer, content.outer)]));
        by = nominal)
    push!(normals, first(normals) + 2T(π))
    for k in 1:(length(normals) - 1)
        φ = normals[k]
        radius = support(container, φ)
        nominal(support(content, φ)) <= nominal(radius) + tolerance(radius) || return false
    end
    for k in 1:(length(normals) - 1)
        low, high = normals[k], normals[k + 1]
        nominal(high) > nominal(low) || continue
        while true
            left = low + (high - low) / 3
            right = high - (high - low) / 3
            (nominal(left) == nominal(low) || nominal(right) == nominal(high) ||
             nominal(left) == nominal(right)) && break
            if nominal(support(container, left) - support(content, left)) <
               nominal(support(container, right) - support(content, right))
                high = right
            else
                low = left
            end
        end
        φ = argmin(
            angle -> nominal(support(container, angle) - support(content, angle)),
            (low, (low + high) / 2, high))
        radius = support(container, φ)
        nominal(support(content, φ)) <= nominal(radius) + tolerance(radius) || return false
    end
    return true
end

"""
$(TYPEDSIGNATURES)

Return `true` when the interiors of `B` and of the circle `hole` are disjoint. The
distance of `B` from the center of the circle is then at least its radius ``r`` less the
tolerance ``√eps(float(r))max(1,r)``. Lengths are in \\[m\\]. A content that touches the
hole lies apart from it, as a content that touches its container lies within it.
"""
function Base.isdisjoint(B::AbstractShape, hole::Circular)
    radius = hole.r
    return nominal(distance(resolve(Placement(-hole.at.x, -hole.at.y), B))) +
           tolerance(radius) >= nominal(radius)
end

"""
$(TYPEDSIGNATURES)

Return `true` when the interiors of `B` and `hole` are disjoint, by a direction ``ψ`` that
separates them: ``support(hole,ψ)≤-support(B,ψ+π)+tol``. The directions are the outward
normals of the segments of the hole and the reversed normals of the segments of `B`. The
test is exact for polygonal outlines. The directions are those of segments alone: beside an
arc of a hole other than a circle, the method returns `false`. Lengths are in \\[m\\],
angles in \\[rad\\], and the tolerance is that of a circular hole.
"""
function Base.isdisjoint(B::AbstractShape, hole::AbstractShape)
    content = Contour(B)
    outline = Contour(hole)
    directions = [atan(-(edge.q[1] - edge.p[1]), edge.q[2] - edge.p[2])
                  for edge in outline.outer if edge isa Segment]
    append!(directions,
        [atan(-(edge.q[1] - edge.p[1]), edge.q[2] - edge.p[2]) + π
         for edge in content.outer if edge isa Segment])
    apart = false
    for ψ in directions
        radius = support(content, ψ + π)
        apart |= nominal(support(outline, ψ)) <= -nominal(radius) + tolerance(radius)
    end
    return apart
end

"""
$(TYPEDSIGNATURES)

Return whether ``B⊆A.outer`` and `B` lies apart from every hole of `A`, by `isdisjoint`.
Lengths are in \\[m\\].
"""
function Base.issubset(B::AbstractShape, A::PerforatedShape)
    # Inference knows each hole only as an `AbstractShape`. A direct call makes Julia
    # compile `isdisjoint` for those abstract types. That code calls functions of Base, such
    # as `float`, on numbers of abstract type. A package such as StaticArrays or Makie adds
    # methods to them, and Julia then discards that code and its precompiled copy. Julia
    # infers no call of a function read from a `Ref{Any}`, so it compiles `isdisjoint` at
    # run time for the concrete types alone. `test/workload.jl` fails on a recompiled method
    # of the package.
    return B ⊆ A.outer &&
           all(hole -> Ref{Any}(isdisjoint)[](B, hole)::Bool, A.holes)
end

"""
$(TYPEDSIGNATURES)

Place the outline by ``P\\mapsto\\mathrm{at}(P)`` for segment ends and
``c\\mapsto\\mathrm{at}\\,c`` for arc placements. Coordinates are in \\[m\\]
and rotations in \\[rad\\]. The normal offset \\[m\\] of each elliptic arc is unchanged.
"""
function resolve(at::Placement, shape::ArcPolygon)
    T = promote_type(eltype(at), eltype(shape))
    return ArcPolygon{T}(Curve{T}[resolve(at, curve) for curve in shape.outer])
end

Base.:(==)(a::ArcPolygon, b::ArcPolygon) = a.outer == b.outer
Base.hash(shape::ArcPolygon, h::UInt) = hash(shape.outer, hash(:ArcPolygon, h))

"""
$(TYPEDSIGNATURES)

Map the curves' coordinates \\[m\\], radii \\[m\\], angles \\[rad\\] and normal offsets \\[m\\] of `shape` by ``x\\mapsto f(x)``.
"""
function Base.map(f, shape::ArcPolygon)
    outer = [map(f, curve) for curve in shape.outer]
    T = mapreduce(eltype, promote_type, outer)
    return ArcPolygon{T}(Vector{Curve{T}}(outer))
end

"""
$(TYPEDSIGNATURES)

Construct four counterclockwise segments from
``\\mathrm{at}((-w/2,-h/2))`` around `rectangle`.
Width, height and coordinates are in \\[m\\].
"""
function Contour(rectangle::Rectangular{T}) where {T}
    w, h, at = rectangle.w, rectangle.h, rectangle.at
    points = [at((-w / 2, -h / 2)), at((w / 2, -h / 2)),
        at((w / 2, h / 2)), at((-w / 2, h / 2))]
    return Contour{T}(Curve{T}[Segment(points[k], points[mod1(k + 1, 4)]) for k in 1:4],
        Vector{Curve{T}}[])
end

"""
$(TYPEDSIGNATURES)

Construct four counterclockwise arcs of `circle`, whose radius and center coordinates
are in \\[m\\]. Arc ``k = 0, \\ldots, 3`` starts at ``\\phi + k \\pi / 2`` and spans
``\\pi / 2`` \\[rad\\], where ``\\phi`` is the placement's rotation \\[rad\\]. The
contour has no holes.
"""
function Contour(circle::Circular{T}) where {T}
    c = circle.at
    outer = Curve{T}[Arc(Placement(c.x, c.y, c.φ + k * T(π) / 2), circle.r, T(π) / 2)
                     for k in 0:3]
    return Contour{T}(outer, Vector{Curve{T}}[])
end

"""
$(TYPEDSIGNATURES)

Construct four counterclockwise arcs on each circle of `annulus`. The outer path lies on its
outer circle and the one hole on its inner circle. Radii and center coordinates are in
\\[m\\]. Both paths start at the placement's rotation and each arc spans a quarter turn
\\[rad\\]. With a zero inner radius, the contour is that of a circle, with no hole.
"""
function Contour(annulus::Tubular{T}) where {T}
    disc = Contour(Circular(annulus.ro, annulus.at))
    iszero(nominal(annulus.ri)) && return disc
    return Contour{T}(disc.outer, [Contour(Circular(annulus.ri, annulus.at)).outer])
end

"""
$(TYPEDSIGNATURES)

Construct the closed path of `sector`, whose radii and center coordinates are in \\[m\\] and
whose angular span and placement rotation are in \\[rad\\]. A partial turn of span
``\\Delta\\phi`` about the rotation ``\\phi`` begins with the outer arc from
``\\phi - \\Delta\\phi / 2`` with span ``\\Delta\\phi`` and the radial edge. It ends with
the inner arc from ``\\phi + \\Delta\\phi / 2`` with span ``-\\Delta\\phi`` and the closing
radial edge. With a zero inner radius, two segments join the outer arc to the center. For a
full turn, the contour is that of a circle or annulus.

With displaced sides or fillets, let ``α=span/2``, ``g=apex\\sin α`` and ``ρ=fillet``. The
upper fillet centers ``c`` satisfy ``(\\sin α,-\\cos α)\\cdot c=g+ρ``, with ``|c|=ro-ρ`` at
the back and ``ri+ρ`` at the base. The contacts are their projections on the side and on its
circle. The tip center is ``(apex+ρ/\\sin α,0)``. The lower contacts are their reflections,
and every curve is moved to the frame of the cable by the placement.
"""
function Contour(sector::SectorShaped{T}) where {T}
    c = sector.at
    if !(iszero(sector.apex) && iszero(nominal(sector.fillet)))
        α = sector.span / 2
        g = sector.apex * sin(α)
        ρ = sector.fillet
        β = α - asin((g + ρ) / (sector.ro - ρ))
        outer = Arc(Placement(c.x, c.y, c.φ - β), sector.ro, 2β)
        if iszero(nominal(ρ))
            if iszero(nominal(sector.ri))
                tip = c((sector.apex, zero(sector.apex)))
                return Contour{T}(
                    Curve{T}[outer, Segment(outer(1), tip),
                        Segment(tip, outer(0))], Vector{Curve{T}}[])
            end
            γ = α - asin(g / sector.ri)
            inner = Arc(Placement(c.x, c.y, c.φ + γ), sector.ri, -2γ)
            return Contour{T}(
                Curve{T}[outer, Segment(outer(1), inner(0)), inner,
                    Segment(inner(1), outer(0))],
                Vector{Curve{T}}[])
        end
        # The upper side has inward normal (sin α, -cos α).
        # Its inner parallel meets the back circle at the back fillet's center.
        d = sqrt((sector.ro - ρ)^2 - (g + ρ)^2)
        x = d * cos(α) + (g + ρ) * sin(α)
        y = d * sin(α) - (g + ρ) * cos(α)
        upper = c((x, y))
        lower = c((x, -y))
        upper_back = Arc(Placement(upper..., c.φ + β), ρ, α + T(π) / 2 - β)
        lower_back = Arc(Placement(lower..., c.φ - α - T(π) / 2), ρ, α + T(π) / 2 - β)
        if nominal(sector.ri) > zero(nominal(sector.ri))
            d = sqrt((sector.ri + ρ)^2 - (g + ρ)^2)
            x = d * cos(α) + (g + ρ) * sin(α)
            y = d * sin(α) - (g + ρ) * cos(α)
            upper = c((x, y))
            lower = c((x, -y))
            γ = α - asin((g + ρ) / (sector.ri + ρ))
            upper_base = Arc(Placement(upper..., c.φ + α + T(π) / 2),
                ρ, γ + T(π) / 2 - α)
            inner = Arc(Placement(c.x, c.y, c.φ + γ), sector.ri, -2γ)
            lower_base = Arc(Placement(lower..., c.φ + π - γ),
                ρ, γ + T(π) / 2 - α)
            return Contour{T}(
                Curve{T}[outer, upper_back,
                    Segment(upper_back(1), upper_base(0)), upper_base, inner, lower_base,
                    Segment(lower_base(1), lower_back(0)), lower_back],
                Vector{Curve{T}}[])
        end
        tip = c((sector.apex + ρ / sin(α), zero(ρ)))
        tip_arc = Arc(Placement(tip..., c.φ + α + T(π) / 2), ρ, π - sector.span)
        return Contour{T}(
            Curve{T}[outer, upper_back,
                Segment(upper_back(1), tip_arc(0)), tip_arc,
                Segment(tip_arc(1), lower_back(0)), lower_back],
            Vector{Curve{T}}[])
    end
    if sector.span == 2π
        if iszero(nominal(sector.ri))
            return Contour(Circular(sector.ro, c))
        end
        return Contour(Tubular(sector.ri, sector.ro, c))
    end
    outer = Arc(Placement(c.x, c.y, c.φ - sector.span / 2), sector.ro, sector.span)
    if iszero(nominal(sector.ri))
        center = (c.x, c.y)
        inward = Segment(outer(1), center)
        outward = Segment(center, outer(0))
        return Contour{T}(Curve{T}[outer, inward, outward], Vector{Curve{T}}[])
    end
    inner = Arc(Placement(c.x, c.y, c.φ + sector.span / 2), sector.ri, -sector.span)
    inward = Segment(outer(1), inner(0))
    outward = Segment(inner(1), outer(0))
    return Contour{T}(Curve{T}[outer, inward, inner, outward], Vector{Curve{T}}[])
end

"""
$(TYPEDSIGNATURES)

Construct the contour of `shape`, whose dimensions and positions are in \\[m\\] and angles
in \\[rad\\]. It is the contour of `shape.outer`, with `Contour(hole).outer` appended to its
holes for each member of `shape.holes`. Each path runs counterclockwise about the region it
bounds.
"""
function Contour(shape::PerforatedShape{T}) where {T}
    contour = Contour(shape.outer)
    holes = copy(contour.holes)
    append!(holes, [(Contour(hole)::Contour{T}).outer for hole in shape.holes])
    return Contour{T}(contour.outer, holes)
end

"""
$(TYPEDSIGNATURES)

Construct the four counterclockwise elliptic quadrants of `ellipse`,
``φ0=kπ/2``, ``span=π/2`` \\[rad\\], for ``k=0,…,3``.
Semi-axes and center coordinates are in \\[m\\].
"""
function Contour(ellipse::Elliptic{T}) where {T}
    return Contour{T}(
        Curve{T}[EllipticArc(ellipse.at, ellipse.a, ellipse.b, k * T(π) / 2,
                     T(π) / 2) for k in 0:3],
        Vector{Curve{T}}[])
end

"""
$(TYPEDSIGNATURES)

Construct the placed edges ``Segment(at(v_i),at(v_{i+1}))`` \\[m\\] of `polygon`. The last
edge ends at the first vertex. The contour has no holes.
"""
function Contour(polygon::Polygonal{T}) where {T}
    points = [polygon.at(vertex) for vertex in polygon.vertices]
    return Contour{T}(
        Curve{T}[Segment(points[i], points[mod1(i + 1, length(points))])
                 for i in eachindex(points)],
        Vector{Curve{T}}[])
end

"""
$(TYPEDSIGNATURES)

Return the distance across the metal of `shape` \\[m\\], which is the distance across the
region that its contour bounds. It is twice the depth at which the inward parallel of its
outline first degenerates.
"""
dimension(shape::AbstractShape) = dimension(Contour(shape))
