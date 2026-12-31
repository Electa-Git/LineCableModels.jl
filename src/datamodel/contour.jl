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
    function ArcPolygon{T}(outer) where {T <: Real}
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
    Contour([shape.outer])
    return shape
end

"""
$(TYPEDSIGNATURES)

Return `shape.outer` as the one path.
Coordinates are in \\[m\\] and angles in \\[rad\\].
"""
function Contour(shape::ArcPolygon{T}) where {T}
    return Contour{T}([shape.outer])
end

function Base.issubset(B::AbstractShape, A::AbstractShape)
    container = Contour(A)
    return all(curve -> curve ⊆ container, first(Contour(B).paths))
end

function Base.issubset(B::AbstractShape, A::Elliptic{T}) where {T}
    container = Contour(A)
    content = Contour(B)
    normals = sort!(
        reduce(vcat,
            vec([map(curve -> mod(angle(-im * direction(curve, t)), 2T(π)), path)
                 for t in (0, 1), path in (first(container.paths), first(content.paths))]));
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
    return nominal(distance(B, hole.at(0))) + tolerance(radius) >= nominal(radius)
end
# Two circles: the distance of the circle `B` from a point outside it is the distance of
# its center less its radius.
function Base.isdisjoint(B::Circular, hole::Circular)
    radius = hole.r
    return nominal(abs(B.at(0) - hole.at(0)) - B.r) + tolerance(radius) >= nominal(radius)
end
Base.isdisjoint(B::Circular, hole::AbstractShape) = isdisjoint(hole, B)
# Sectors about one center, such as the strips of a screen, lie apart in angle or in radius.
# A corner that is displaced or rounded lies within the sharp sector. The insulation of a sector can
# reach beyond it: its sides then meet on the other side of the center, at a negative `apex`.
function Base.isdisjoint(B::SectorShaped, hole::SectorShaped)
    r = max(B.ro, hole.ro)
    θ = abs(rem2pi(nominal(B.at.φ - hole.at.φ), RoundNearest))
    return min(nominal(B.apex), nominal(hole.apex)) >= 0 &&
           abs(nominal(B.at(0) - hole.at(0))) <= tolerance(r) &&
           (θ + tolerance(θ) >= nominal(B.span + hole.span) / 2 ||
            nominal(B.ro) <= nominal(hole.ri) + tolerance(r) ||
            nominal(hole.ro) <= nominal(B.ri) + tolerance(r)) ||
           invoke(isdisjoint, Tuple{AbstractShape, AbstractShape}, B, hole)
end

"""
$(TYPEDSIGNATURES)

Return `true` when the interiors of `B` and `hole` are disjoint. They are disjoint when a
direction ``ψ`` separates them: ``support(hole,ψ)≤-support(B,ψ+π)+tol``. The first direction
goes from the centroid of the hole to that of `B`. The others are the outward normals of the
chords of the edges of the hole, and the reversed normals of those of `B`. The chord of a
segment is the segment, and the chord of an arc joins its ends. One of these directions
separates two convex polygons that lie apart, and two equal strips of one course. Bent strips
of adjacent courses can lie apart without such a direction, and the method then returns the
`isdisjoint` of the two contours.
Lengths are in \\[m\\], angles in \\[rad\\], and the tolerance is that of a circular hole.

# Errors

- Throws `DomainError` for two ellipses that none of the directions separates.
"""
function Base.isdisjoint(B::AbstractShape, hole::AbstractShape)
    content = Contour(B)
    outline = Contour(hole)
    directions = [angle(centroid(B) - centroid(hole))]
    append!(directions, [angle(-im * (edge(1) - edge(0))) for edge in first(outline.paths)])
    append!(directions, [angle(im * (edge(1) - edge(0))) for edge in first(content.paths)])
    return any(directions) do ψ
        radius = support(content, ψ + π)
        nominal(support(outline, ψ)) <= -nominal(radius) + tolerance(radius)
    end || isdisjoint(content, outline)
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

"""
$(TYPEDEF)

Represent a wire that was pressed into a container: the region inside its pressed outline,
with the wire before it was pressed. `pack` returns it with a layout such as
[`PowerDiagram`](@ref).

$(TYPEDFIELDS)
"""
struct PackedShape{T <: Real, P <: AbstractPrimitive{T}} <: AbstractPrimitive{T}
    "Closed path of curves that bounds the pressed wire, counterclockwise, in the frame of the cable."
    outer::Vector{Curve{T}}
    "Wire before it was pressed, at the centroid of the pressed outline."
    primary::P
    function PackedShape{T}(outer, primary::P) where {T <: Real, P <: AbstractPrimitive{T}}
        return new{T, P}(outer, primary)
    end
end

"""
$(TYPEDSIGNATURES)

Return `shape.outer` as the one path.
Coordinates are in \\[m\\] and angles in \\[rad\\].
"""
Contour(shape::PackedShape{T}) where {T} = Contour{T}([shape.outer])

"""
$(TYPEDSIGNATURES)

Place the pressed outline and its wire by `at`. Coordinates are in \\[m\\] and rotations
in \\[rad\\].
"""
function resolve(at::Placement, shape::PackedShape)
    T = promote_type(eltype(at), eltype(shape))
    return PackedShape{T}(Curve{T}[resolve(at, curve) for curve in shape.outer],
        resolve(at, shape.primary))
end

"""
$(TYPEDSIGNATURES)

Construct four counterclockwise segments from
``\\mathrm{at}((-w/2,-h/2))`` around `rectangle`.
Width, height and coordinates are in \\[m\\].
"""
function Contour(rectangle::Rectangular{T}) where {T}
    w, h, at = rectangle.w, rectangle.h, rectangle.at
    points = [at(complex(x, y) / 2) for (x, y) in ((-w, -h), (w, -h), (w, h), (-w, h))]
    return Contour{T}([Curve{T}[Segment{T}(points[k], points[mod1(k + 1, 4)]) for k in 1:4]])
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
    outer = Curve{T}[Arc{T}(Placement{T}(c.x, c.y, c.φ + k * T(π) / 2), circle.r, T(π) / 2)
                     for k in 0:3]
    return Contour{T}([outer])
end

"""
$(TYPEDSIGNATURES)

Construct four counterclockwise arcs on the outer circle of `annulus`, its outer path, and
four clockwise arcs on its inner circle, its one hole. Radii and center coordinates are in
\\[m\\]. Both paths start at the placement's rotation and each arc spans a quarter turn
\\[rad\\]. With a zero inner radius, the contour is that of a circle, with no hole.
"""
function Contour(annulus::Tubular{T}) where {T}
    disc = Contour(Circular{T}(annulus.ro, annulus.at))
    iszero(nominal(annulus.ri)) && return disc
    return Contour{T}([first(disc.paths),
        first(reverse(Contour(Circular{T}(annulus.ri, annulus.at))).paths)])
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
        outer = Arc{T}(Placement{T}(c.x, c.y, c.φ - β), sector.ro, 2β)
        if iszero(nominal(ρ))
            if iszero(nominal(sector.ri))
                tip = c(sector.apex)
                return Contour{T}([
                    Curve{T}[outer, Segment{T}(outer(1), tip),
                    Segment{T}(tip, outer(0))]])
            end
            γ = α - asin(g / sector.ri)
            inner = Arc{T}(Placement{T}(c.x, c.y, c.φ + γ), sector.ri, -2γ)
            return Contour{T}([
                Curve{T}[outer, Segment{T}(outer(1), inner(0)), inner,
                Segment{T}(inner(1), outer(0))]])
        end
        # The upper side has inward normal (sin α, -cos α).
        # Its inner parallel meets the back circle at the back fillet's center.
        d = sqrt((sector.ro - ρ)^2 - (g + ρ)^2)
        x = d * cos(α) + (g + ρ) * sin(α)
        y = d * sin(α) - (g + ρ) * cos(α)
        upper = c(complex(x, y))
        lower = c(complex(x, -y))
        upper_back = Arc{T}(Placement{T}(reim(upper)..., c.φ + β), ρ, α + T(π) / 2 - β)
        lower_back = Arc{T}(
            Placement{T}(reim(lower)..., c.φ - α - T(π) / 2), ρ, α + T(π) / 2 - β)
        if nominal(sector.ri) > zero(nominal(sector.ri))
            d = sqrt((sector.ri + ρ)^2 - (g + ρ)^2)
            x = d * cos(α) + (g + ρ) * sin(α)
            y = d * sin(α) - (g + ρ) * cos(α)
            upper = c(complex(x, y))
            lower = c(complex(x, -y))
            γ = α - asin((g + ρ) / (sector.ri + ρ))
            upper_base = Arc{T}(Placement{T}(reim(upper)..., c.φ + α + T(π) / 2),
                ρ, γ + T(π) / 2 - α)
            inner = Arc{T}(Placement{T}(c.x, c.y, c.φ + γ), sector.ri, -2γ)
            lower_base = Arc{T}(Placement{T}(reim(lower)..., c.φ + π - γ),
                ρ, γ + T(π) / 2 - α)
            return Contour{T}([
                Curve{T}[outer, upper_back,
                Segment{T}(upper_back(1), upper_base(0)), upper_base, inner, lower_base,
                Segment{T}(lower_base(1), lower_back(0)), lower_back]])
        end
        # The sides meet in a corner that is not convex from the half-round on, or whose arc has no
        # length within the tolerance at which an outline closes.
        if nominal(ρ) * (π - nominal(sector.span)) <= tolerance(sector.ro)
            tip = c(sector.apex)
            return Contour{T}([
                Curve{T}[outer, upper_back, Segment{T}(upper_back(1), tip),
                Segment{T}(tip, lower_back(0)), lower_back]])
        end
        tip = c(sector.apex + ρ / sin(α))
        tip_arc = Arc{T}(Placement{T}(reim(tip)..., c.φ + α + T(π) / 2), ρ, π - sector.span)
        return Contour{T}([
            Curve{T}[outer, upper_back,
            Segment{T}(upper_back(1), tip_arc(0)), tip_arc,
            Segment{T}(tip_arc(1), lower_back(0)), lower_back]])
    end
    # The sector is a ring when its two sides touch. The span of a tape as wide as its circle is
    # the full turn within rounding. A span with an uncertainty or a derivative keeps its sides,
    # because they move with it.
    if sector.span == nominal(sector.span) &&
       (2π - nominal(sector.span)) * nominal(sector.ro) <= tolerance(sector.ro)
        if iszero(nominal(sector.ri))
            return Contour(Circular{T}(sector.ro, c))
        end
        return Contour(Tubular{T}(sector.ri, sector.ro, c))
    end
    outer = Arc{T}(Placement{T}(c.x, c.y, c.φ - sector.span / 2), sector.ro, sector.span)
    if iszero(nominal(sector.ri))
        center = c(0)
        inward = Segment{T}(outer(1), center)
        outward = Segment{T}(center, outer(0))
        return Contour{T}([Curve{T}[outer, inward, outward]])
    end
    inner = Arc{T}(Placement{T}(c.x, c.y, c.φ + sector.span / 2), sector.ri, -sector.span)
    inward = Segment{T}(outer(1), inner(0))
    outward = Segment{T}(inner(1), outer(0))
    return Contour{T}([Curve{T}[outer, inward, inner, outward]])
end

"""
$(TYPEDSIGNATURES)

Construct the contour of `shape`, whose dimensions and positions are in \\[m\\] and angles
in \\[rad\\]. It is the contour of `shape.outer`, with the paths of `reverse(Contour(hole))`
appended for each member of `shape.holes`. The outline of each hole runs clockwise, and
the inner path of a hole that is an annulus counterclockwise.
"""
function Contour(shape::PerforatedShape{T}) where {T}
    paths = copy(Contour(shape.outer).paths)
    for hole in shape.holes
        append!(paths, reverse(Contour(hole)::Contour{T}).paths)
    end
    return Contour{T}(paths)
end

"""
$(TYPEDSIGNATURES)

Construct the four counterclockwise elliptic quadrants of `ellipse`,
``φ0=kπ/2``, ``span=π/2`` \\[rad\\], for ``k=0,…,3``.
Semi-axes and center coordinates are in \\[m\\].
"""
function Contour(ellipse::Elliptic{T}) where {T}
    return Contour{T}([
        Curve{T}[EllipticArc(ellipse.at, ellipse.a, ellipse.b, k * T(π) / 2,
                     T(π) / 2) for k in 0:3]])
end

"""
$(TYPEDSIGNATURES)

Construct the placed edges ``Segment(at(v_i),at(v_{i+1}))`` \\[m\\] of `polygon`. The last
edge ends at the first vertex. The contour has no holes.
"""
function Contour(polygon::Polygonal{T}) where {T}
    points = [polygon.at(vertex) for vertex in polygon.vertices]
    return Contour{T}([
        Curve{T}[Segment(points[i], points[mod1(i + 1, length(points))])
                 for i in eachindex(points)]])
end

"""
$(TYPEDSIGNATURES)

Return the distance across the metal of `shape` \\[m\\], which is the distance across the
region that its contour bounds. It is twice the depth at which the inward parallel of its
outline first degenerates.
"""
dimension(shape::AbstractShape) = dimension(Contour(shape))
dimension(circle::Circular) = 2circle.r
function dimension(annulus::Tubular)
    iszero(nominal(annulus.ri)) ? 2annulus.ro : annulus.ro - annulus.ri
end
dimension(bar::Rectangular) = min(bar.w, bar.h)
