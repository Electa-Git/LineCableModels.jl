"""
$(TYPEDEF)

Supertype of the exact cross-sections of the parts of a cable, in the floating type `T`.

A geometric quantity of a cross-section, such as its area, perimeter, support, distance,
parallels or moments, is one computation over its contour, `Contour(shape)`. A method of
such a quantity on one type of cross-section, such as `area` of a `Circular`, reads the
fields of that type. It returns the value of the computation over the contour.
"""
abstract type AbstractShape{T <: Real} end

"""
$(TYPEDEF)

Supertype of the cross-sections declared by a part. A primitive has its dimensions and its
placement, or its path of curves in the frame of the part. Each primitive has its `Contour`,
its [`boundary`](@ref), and the method `resolve(at, primitive)` that places it in the frame
`at`. A circle, an annulus and a sector also have [`r_in`](@ref) and [`r_ex`](@ref).
"""
abstract type AbstractPrimitive{T <: Real} <: AbstractShape{T} end

"""
$(TYPEDEF)

Represent a circular cross-section, such as a solid conductor or a round wire.

$(TYPEDFIELDS)
"""
struct Circular{T <: Real} <: AbstractPrimitive{T}
    "Radius \\[m\\]."
    r::T
    "Placement of the center in the cable cross-section."
    at::Placement{T}
    function Circular{T}(r::T, at::Placement{T}) where {T <: Real}
        return validate(new{T}(r, at))
    end
end

"""
$(TYPEDSIGNATURES)

Construct a circle of radius `r` \\[m\\] centered at the origin.
"""
Circular(r::Real) = Circular(r, Placement(zero(r), zero(r)))

"""
$(TYPEDSIGNATURES)

Construct a circle of radius `r` \\[m\\] at the placement `at`, in the type that both
promote to with `Float64`.

# Errors

- Throws `DomainError` when `r` is not positive and finite.
"""
function Circular(r::Real, at::Placement)
    T = promote_type(Float64, typeof(r), eltype(at))
    return Circular{T}(convert(T, r), convert(Placement{T}, at))
end

function validate(circle::Circular)
    isfinite(circle.r) && circle.r > zero(circle.r) ||
        throw(DomainError(circle.r, "Circular.r must be positive and finite"))
    return circle
end

"""
$(TYPEDEF)

Represent an annular cross-section, such as a tubular conductor or an insulation layer.

$(TYPEDFIELDS)
"""
struct Tubular{T <: Real} <: AbstractPrimitive{T}
    "Inner radius \\[m\\]."
    ri::T
    "Outer radius \\[m\\]."
    ro::T
    "Placement of the center in the cable cross-section."
    at::Placement{T}
    function Tubular{T}(ri::T, ro::T, at::Placement{T}) where {T <: Real}
        return validate(new{T}(ri, ro, at))
    end
end

"""
$(TYPEDSIGNATURES)

Construct an annulus between the radii `ri` and `ro` \\[m\\], centered at the origin.
"""
Tubular(ri::Real, ro::Real) = Tubular(ri, ro, Placement(zero(ri), zero(ro)))

"""
$(TYPEDSIGNATURES)

Construct an annulus between the radii `ri` and `ro` \\[m\\] at the placement `at`, in the
type that they promote to with `Float64`.

# Errors

- Throws `DomainError` when `ri` is negative or not finite, or when `ro` is not finite or
  lies below `ri` by more than `tolerance(ro)`, on `nominal` values. An annulus whose radii
  are equal has no width.
"""
function Tubular(ri::Real, ro::Real, at::Placement)
    T = promote_type(Float64, typeof(ri), typeof(ro), eltype(at))
    return Tubular{T}(convert(T, ri), convert(T, ro), convert(Placement{T}, at))
end

function validate(annulus::Tubular)
    isfinite(annulus.ri) && annulus.ri >= zero(annulus.ri) ||
        throw(DomainError(annulus.ri, "Tubular.ri must be nonnegative and finite"))
    isfinite(annulus.ro) &&
    nominal(annulus.ro) + tolerance(annulus.ro) >= nominal(annulus.ri) ||
        throw(DomainError(annulus.ro,
            "Tubular.ro must be finite and must not lie below Tubular.ri"))
    return annulus
end

# An annulus that follows a part begins at or outside the part's outer radius.
function validate(annulus::Tubular, inner::Union{Circular, Tubular})
    radius = r_ex(inner)
    annulus.ri + tolerance(radius) >= radius || throw(DomainError(annulus.ri,
        "Tubular.ri must not be less than $radius m, the outer radius of the part inside it"))
    return annulus
end

"""
$(TYPEDEF)

Represent a rectangular cross-section: a container, or a strand before it is bent onto its
course by a circular pattern. The width of a strand lies along the course and its height
across it.

$(TYPEDFIELDS)
"""
struct Rectangular{T <: Real} <: AbstractPrimitive{T}
    "Width along the local x-axis \\[m\\]."
    w::T
    "Height along the local y-axis \\[m\\]."
    h::T
    "Placement of the center in the cable cross-section."
    at::Placement{T}
    function Rectangular{T}(w::T, h::T, at::Placement{T}) where {T <: Real}
        return validate(new{T}(w, h, at))
    end
end

"""
$(TYPEDSIGNATURES)

Construct a rectangle of width `w` and height `h` \\[m\\] centered at the origin, in the
type that they promote to with `Float64`.

# Errors

- Throws `DomainError` when `w` or `h` is not positive and finite.
"""
Rectangular(w::Real, h::Real) = Rectangular(w, h, Placement(zero(w), zero(h)))

"""
$(TYPEDSIGNATURES)

Construct a rectangle of width `w` and height `h` \\[m\\] at the placement `at`, in the
type that they promote to with `Float64`.

# Errors

- Throws `DomainError` when `w` or `h` is not positive and finite.
"""
function Rectangular(w::Real, h::Real, at::Placement)
    T = promote_type(Float64, typeof(w), typeof(h), eltype(at))
    return Rectangular{T}(convert(T, w), convert(T, h), convert(Placement{T}, at))
end

function validate(rectangle::Rectangular)
    isfinite(rectangle.w) && rectangle.w > zero(rectangle.w) ||
        throw(DomainError(rectangle.w, "Rectangular.w must be positive and finite"))
    isfinite(rectangle.h) && rectangle.h > zero(rectangle.h) ||
        throw(DomainError(rectangle.h, "Rectangular.h must be positive and finite"))
    return rectangle
end

"""
$(TYPEDEF)

Declare a distance outward from the outline of the part inside, against which the offset is
resolved. As the cross-section of a region, it is a layer of that thickness around the
outline, such as an insulation, a semiconducting screen or a jacket. As the radius of a
[`CircularPattern`](@ref), it is the clearance between the outline and the members.

$(TYPEDFIELDS)
"""
struct Offset{T <: Real}
    "Distance outward from the outline \\[m\\]."
    t::T
    function Offset{T}(t::T) where {T <: Real}
        return validate(new{T}(t))
    end
end

"""
$(TYPEDSIGNATURES)

Declare the distance `t` \\[m\\] outward from the outline of the part inside.

# Errors

- Throws `DomainError` when `t` is negative or not finite.
"""
function Offset(t::Real)
    T = promote_type(Float64, typeof(t))
    return Offset{T}(convert(T, t))
end

function validate(offset::Offset)
    isfinite(offset.t) && offset.t >= zero(offset.t) ||
        throw(DomainError(offset.t, "Offset.t must be nonnegative and finite"))
    return offset
end

"""
$(TYPEDEF)

Represent a sector: the region between the inner radius ``r_i`` and the outer radius ``r_o``
over the angular span ``\\Delta\\phi``, symmetric about the x-axis of its placement. The
sides meet at `apex` and each convex corner has radius `fillet` \\[m\\]. A rectangular
strand of width ``w`` and height ``h`` is bent by a circular pattern into an annular sector
of the same area:

```math
\\frac{\\Delta\\phi}{2}\\left(r_o^2 - r_i^2\\right) = w h.
```

$(TYPEDFIELDS)
"""
struct SectorShaped{T <: Real} <: AbstractPrimitive{T}
    "Inner radius \\[m\\], zero when the sides meet."
    ri::T
    "Outer radius \\[m\\]."
    ro::T
    "Angular span \\[rad\\]."
    span::T
    "Distance \\[m\\] from the center to the meeting point of the sides, zero if radial."
    apex::T
    "Radius \\[m\\] of the arc that rounds each convex corner, zero for sharp corners."
    fillet::T
    "Placement of the center of curvature. Its x-axis is the symmetry axis of the sector."
    at::Placement{T}
    function SectorShaped{T}(ri::T, ro::T, span::T, apex::T, fillet::T,
            at::Placement{T}) where {T <: Real}
        return validate(new{T}(ri, ro, span, apex, fillet, at))
    end
end

"""
$(TYPEDSIGNATURES)

Construct a sector from its radii, apex distance and fillet radius \\[m\\], angular
span \\[rad\\] and placement, in the type that they promote to with `Float64`.

# Errors

- Throws `DomainError` for the first field outside the bounds of a sector, or for a
  fillet that does not fit.
"""
function SectorShaped(
        ri::Real, ro::Real, span::Real, apex::Real, fillet::Real, at::Placement)
    T = promote_type(Float64, typeof(ri), typeof(ro), typeof(span), typeof(apex),
        typeof(fillet), eltype(at))
    return SectorShaped{T}(
        convert(T, ri), convert(T, ro), convert(T, span), convert(T, apex),
        convert(T, fillet), convert(Placement{T}, at))
end

function validate(sector::SectorShaped)
    isfinite(nominal(sector.ri)) && nominal(sector.ri) >= zero(nominal(sector.ri)) ||
        throw(DomainError(sector.ri, "SectorShaped.ri must be nonnegative and finite"))
    isfinite(nominal(sector.ro)) && nominal(sector.ro) > nominal(sector.ri) ||
        throw(DomainError(sector.ro, "SectorShaped.ro must be finite and exceed SectorShaped.ri"))
    zero(nominal(sector.span)) < nominal(sector.span) <= 2π ||
        throw(DomainError(sector.span, "SectorShaped.span must lie in (0, 2π]"))
    isfinite(nominal(sector.apex)) && nominal(sector.apex) >= zero(nominal(sector.apex)) &&
    (nominal(sector.span) >= π ||
     nominal(sector.apex) < nominal(sector.ro) * cos(nominal(sector.span) / 2)) ||
        throw(DomainError(sector.apex,
            "SectorShaped.apex must be nonnegative and finite, and below ro cos(span / 2) when span < π"))
    nominal(sector.apex) < nominal(sector.ro) ||
        throw(DomainError(sector.apex,
            "SectorShaped.apex must be below ro: the sides meet inside the outer circle"))
    iszero(nominal(sector.ri)) || nominal(sector.apex) < nominal(sector.ri) ||
        throw(DomainError(sector.apex,
            "SectorShaped.apex must be below ri when ri is positive: the sides meet inside the inner circle"))
    isfinite(nominal(sector.fillet)) &&
    nominal(sector.fillet) >= zero(nominal(sector.fillet)) ||
        throw(DomainError(sector.fillet, "SectorShaped.fillet must be nonnegative and finite"))
    if nominal(sector.fillet) > zero(nominal(sector.fillet))
        nominal(sector.apex) * sin(nominal(sector.span) / 2) + 2nominal(sector.fillet) <
        nominal(sector.ro) ||
            throw(DomainError(sector.fillet,
                "SectorShaped.fillet must satisfy apex sin(span / 2) + 2 fillet < ro"))
        if iszero(nominal(sector.ri))
            nominal(sector.fillet) * (csc(nominal(sector.span) / 2) - 1) +
            nominal(sector.apex) <
            nominal(sector.ro) - 2nominal(sector.fillet) ||
                throw(DomainError(sector.fillet,
                    "SectorShaped.fillet must satisfy fillet (csc(span / 2) - 1) + apex < ro - 2 fillet"))
        else
            nominal(sector.ri) + 2nominal(sector.fillet) < nominal(sector.ro) ||
                throw(DomainError(sector.fillet,
                    "SectorShaped.fillet must satisfy ri + 2 fillet < ro"))
            nominal(sector.span) >= π ||
                nominal(sector.fillet) * (csc(nominal(sector.span) / 2) - 1) +
                nominal(sector.apex) < nominal(sector.ri) ||
                throw(DomainError(sector.fillet,
                    "SectorShaped.fillet must satisfy fillet (csc(span / 2) - 1) + apex < ri when span < π"))
        end
    end
    return sector
end

"""
$(TYPEDEF)

Represent an ellipse with semi-axes `a` and `b` along the axes of its placement.

$(TYPEDFIELDS)
"""
struct Elliptic{T <: Real} <: AbstractPrimitive{T}
    "Semi-axis along the local x-axis \\[m\\]."
    a::T
    "Semi-axis along the local y-axis \\[m\\]."
    b::T
    "Placement of the center and axes."
    at::Placement{T}
    @doc """
    $(TYPEDSIGNATURES)

    Construct an ellipse through `validate`, with semi-axes in \\[m\\].
    """
    function Elliptic{T}(a::T, b::T, at::Placement{T}) where {T <: Real}
        return validate(new{T}(a, b, at))
    end
end

"""
$(TYPEDSIGNATURES)

Construct an ellipse at the origin with semi-axes `a` and `b` \\[m\\], promoted with `Float64`.
"""
function Elliptic(a::Real, b::Real)
    T = promote_type(Float64, typeof(a), typeof(b))
    return Elliptic{T}(convert(T, a), convert(T, b), Placement(zero(T), zero(T)))
end

"""
$(TYPEDSIGNATURES)

Construct an ellipse at `at` with semi-axes `a` and `b` \\[m\\], promoted with `Float64`.
"""
function Elliptic(a::Real, b::Real, at::Placement)
    T = promote_type(Float64, typeof(a), typeof(b), eltype(at))
    return Elliptic{T}(convert(T, a), convert(T, b), convert(Placement{T}, at))
end

"""
$(TYPEDSIGNATURES)

Check that the semi-axes ``a`` and ``b`` \\[m\\] are positive and finite, and return
`ellipse`.
Throw `DomainError` for a semi-axis outside these bounds.
"""
function validate(ellipse::Elliptic)
    isfinite(nominal(ellipse.a)) && nominal(ellipse.a) > zero(nominal(ellipse.a)) ||
        throw(DomainError(ellipse.a, "Elliptic.a must be positive and finite"))
    isfinite(nominal(ellipse.b)) && nominal(ellipse.b) > zero(nominal(ellipse.b)) ||
        throw(DomainError(ellipse.b, "Elliptic.b must be positive and finite"))
    return ellipse
end

"""
$(TYPEDEF)

Represent a simple polygon with counterclockwise vertices in its placement's frame.

$(TYPEDFIELDS)
"""
struct Polygonal{T <: Real} <: AbstractPrimitive{T}
    "Counterclockwise vertices in the local frame \\[m\\]."
    vertices::Vector{Tuple{T, T}}
    "Placement of the local frame."
    at::Placement{T}
    @doc """
    $(TYPEDSIGNATURES)

    Construct a polygon with no check, with vertex coordinates in \\[m\\]. It is used for a
    polygon that the package derives from a checked one, such as a placed polygon.
    """
    function Polygonal{T}(vertices::Vector{Tuple{T, T}}, at::Placement{T}) where {T <: Real}
        return new{T}(vertices, at)
    end
end

"""
$(TYPEDSIGNATURES)

Construct a polygon at the origin from `vertices` \\[m\\], promoted with `Float64`,
through `validate`.
"""
function Polygonal(vertices::AbstractVector{<:Tuple{Real, Real}})
    T = mapreduce(vertex -> promote_type(map(typeof, vertex)...), promote_type, vertices;
        init = Float64)
    return validate(Polygonal{T}(Tuple{T, T}[convert.(T, vertex) for vertex in vertices],
        Placement(zero(T), zero(T))))
end

"""
$(TYPEDSIGNATURES)

Construct a polygon from local `vertices` \\[m\\] at `at`, promoted with `Float64`,
through `validate`.
"""
function Polygonal(vertices::AbstractVector{<:Tuple{Real, Real}}, at::Placement)
    T = mapreduce(vertex -> promote_type(map(typeof, vertex)...), promote_type, vertices;
        init = promote_type(Float64, eltype(at)))
    return validate(Polygonal{T}(Tuple{T, T}[convert.(T, vertex) for vertex in vertices],
        convert(Placement{T}, at)))
end

"""
$(TYPEDSIGNATURES)

Check for at least three finite vertices, a positive `area` \\[m²\\], and edges that
meet only at adjacent shared ends. Segment intersections use the signs of
``(Q-P)\\times(R-P)``. Return `polygon`, or throw `DomainError`.
"""
function validate(polygon::Polygonal)
    vertices = polygon.vertices
    n = length(vertices)
    n >= 3 || throw(DomainError(vertices, "Polygonal needs at least three vertices"))
    all(isfinite(nominal(x)) for vertex in vertices for x in vertex) ||
        throw(DomainError(vertices, "Polygonal coordinates must be finite"))
    nominal(area(polygon)) > 0 ||
        throw(DomainError(vertices, "Polygonal signed area must be positive"))
    for i in 1:n
        P, Q = vertices[i], vertices[mod1(i + 1, n)]
        any(!iszero(nominal(x)) for x in Q .- P) ||
            throw(DomainError(vertices, "Polygonal edges must have distinct ends"))
        for j in (i + 1):n
            R, S = vertices[j], vertices[mod1(j + 1, n)]
            if j == i + 1 || (i == 1 && j == n)
                a, b, c = j == i + 1 ? (P, Q, S) : (R, S, Q)
                cross = (b[1] - a[1]) * (c[2] - b[2]) -
                        (b[2] - a[2]) * (c[1] - b[1])
                dot = sum((b .- a) .* (c .- b))
                iszero(nominal(cross)) && nominal(dot) <= zero(nominal(dot)) &&
                    throw(DomainError(vertices, "Polygonal adjacent edges must not overlap"))
                continue
            end
            crosses = ((Q[1] - P[1]) * (R[2] - P[2]) - (Q[2] - P[2]) * (R[1] - P[1]),
                (Q[1] - P[1]) * (S[2] - P[2]) - (Q[2] - P[2]) * (S[1] - P[1]),
                (S[1] - R[1]) * (P[2] - R[2]) - (S[2] - R[2]) * (P[1] - R[1]),
                (S[1] - R[1]) * (Q[2] - R[2]) - (S[2] - R[2]) * (Q[1] - R[1]))
            if min(nominal(P[1]), nominal(Q[1])) <= max(nominal(R[1]), nominal(S[1])) &&
               min(nominal(R[1]), nominal(S[1])) <= max(nominal(P[1]), nominal(Q[1])) &&
               min(nominal(P[2]), nominal(Q[2])) <= max(nominal(R[2]), nominal(S[2])) &&
               min(nominal(R[2]), nominal(S[2])) <= max(nominal(P[2]), nominal(Q[2])) &&
               nominal(crosses[1]) * nominal(crosses[2]) <= 0 &&
               nominal(crosses[3]) * nominal(crosses[4]) <= 0
                throw(DomainError(vertices, "Polygonal edges must not cross or touch"))
            end
        end
    end
    return polygon
end

"""
$(TYPEDEF)

Represent a cross-section with holes: the outer cross-section without the cross-sections
inside it, such as the fill between the wires of a course. `PerforatedShape(outer, holes)`
constructs it in the type that `outer` and `holes` promote to.

$(TYPEDFIELDS)
"""
struct PerforatedShape{
    T <: Real, O <: AbstractShape{T}, H <: AbstractVector{<:AbstractShape{T}}} <:
       AbstractShape{T}
    "Outer cross-section."
    outer::O
    "Outlines removed from the outer one. They lie inside it, and each lies outside the others."
    holes::H
end

function PerforatedShape(outer::AbstractShape, holes::AbstractVector)
    T = mapreduce(eltype, promote_type, holes; init = eltype(outer))
    return PerforatedShape(map(x -> convert(T, x), outer),
        AbstractShape{T}[map(x -> convert(T, x), hole) for hole in holes])
end

"""
$(TYPEDEF)

Represent the outline at the center of a cable, before its first part. The cross-section of
the first part is the declared one.
"""
struct EmptyBoundary
    EmptyBoundary() = new()
end

Base.eltype(::AbstractShape{T}) where {T} = T
Base.eltype(::Offset{T}) where {T} = T

"""
    issubset(B::AbstractShape, A::AbstractShape)

Return whether the outline `B` lies within the region of `A`, written `B ⊆ A`.
For a circle or annulus `A`, translate `B` to the frame centered on `A` as
`C = resolve(Placement(-A.at.x, -A.at.y), B)`. Compare ``support(C)≤r_ex(A)+tol``
and ``distance(C)+tol≥r_in(A)``, each tolerance computed from the radius it compares.

For a rectangle, polygon, arc polygon or sector `A`, each curve of the outer path of `B`
lies within the contour of `A`. That is `⊆` of a curve and a contour. The test is exact for
any outline of segments and arcs, and it is false for a content in a pocket of `A`. The
method throws `DomainError` for an elliptic arc of `B` beside an elliptic arc of another
ellipse in `A`.

For an ellipse `A`, compare ``support(B,φ)≤support(A,φ)+tol`` at the outward normals of both
contours, one at each end of every curve. Between two consecutive normals both supports are
smooth. A ternary search finds the least ``g(φ)=support(A,φ)-support(B,φ)`` between them,
and the test compares it too. The comparison of a support ``x`` \\[m\\] is made with the
tolerance ``√eps(float(x))max(1,x)``.

The arithmetic is done in the promoted coordinate type. Decisions and the stop criterion are
made on `nominal` values. A perforated `B` is tested by its outer boundary.
"""
function Base.issubset(B::AbstractShape, A::Union{Circular, Tubular})
    C = resolve(Placement(-A.at.x, -A.at.y), B)
    outer = nominal(r_ex(A))
    inner = nominal(r_in(A))
    return nominal(support(C)) <= outer + tolerance(outer) &&
           nominal(distance(C)) + tolerance(inner) >= inner
end

"""
$(TYPEDSIGNATURES)

Return whether the outline of `B` touches the circle `A`. Translate `B` to the frame
centered on `A` as `C = resolve(Placement(-A.at.x, -A.at.y), B)`. Compare ``support(C)`` and
``distance(C)`` with the radius ``r`` of `A` within the tolerance
``√eps(float(r))max(1,r)``. Lengths are in \\[m\\], and the comparisons are made on
`nominal` values. `⊆` and `isdisjoint` compare a content with a circle of its container
within the same tolerance. A content that they accept within that tolerance of the circle
touches it.
"""
function istangent(B::AbstractShape, A::Circular)
    C = resolve(Placement(-A.at.x, -A.at.y), B)
    radius = nominal(A.r)
    return abs(nominal(support(C)) - radius) <= tolerance(radius) ||
           abs(nominal(distance(C)) - radius) <= tolerance(radius)
end

"""
    area(shape)

Return the cross-sectional area of `shape` \\[m²\\]:

```math
A_\\mathrm{circle} = \\pi r^2, \\qquad
A_\\mathrm{annulus} = \\pi \\left(r_o^2 - r_i^2\\right), \\qquad
A_\\mathrm{rectangle} = w h, \\qquad
A_\\mathrm{sector} = \\frac{\\Delta\\phi}{2} \\left(r_o^2 - r_i^2\\right),
```

where ``r`` is the radius of a circle and ``r_i`` and ``r_o`` are inner and outer radii
\\[m\\]. The width and height of a rectangle are ``w`` and ``h`` \\[m\\], and
``\\Delta\\phi`` \\[rad\\] is the angular span of a sector. A [`PerforatedShape`](@ref)
has the area of its outer cross-section less the areas of its holes. The area of a sector
with displaced sides or fillets, and of an arc polygon, is the area of its contour by
Green's theorem.

The area of an ellipse is ``A=πab``, and that of a polygon
``A=\\sum_i(x_i y_{i+1}-y_i x_{i+1})/2``.
The area of a layer is the area inside its outer parallel less that of the wrapped outline:
``Pt+πt²`` for a convex outline of perimeter ``P``.
"""
area(circle::Circular) = π * circle.r^2
area(annulus::Tubular) = π * (annulus.ro^2 - annulus.ri^2)
area(rectangle::Rectangular) = rectangle.w * rectangle.h
function area(sector::SectorShaped)
    if iszero(sector.apex) && iszero(nominal(sector.fillet))
        return sector.span * (sector.ro^2 - sector.ri^2) / 2
    end
    return area(Contour(sector))
end
function area(shape::PerforatedShape{T}) where {T}
    return area(shape.outer) - sum(hole -> area(hole)::T, shape.holes; init = zero(T))
end

"""
    centroid(shape)
    centroid(shapes)

Return the centroid `(x, y)` of `shape`, or of the disjoint `shapes` together, in the cable
cross-section \\[m\\]. For an annular sector, the centroid lies on its symmetry axis at the
distance

```math
d = \\frac{4 \\sin(\\Delta\\phi / 2) \\left(r_o^3 - r_i^3\\right)}
    {3 \\Delta\\phi \\left(r_o^2 - r_i^2\\right)}
```

from its center of curvature, where ``\\Delta\\phi`` is its angular span and ``r_i`` and ``r_o``
are its inner and outer radii. A circle and an annulus have their centroid at their center. A
[`PerforatedShape`](@ref) of area ``A`` has the centroid

```math
\\mathbf c = \\mathbf c_o - \\frac{1}{A} \\sum_h A_h \\left(\\mathbf c_h - \\mathbf c_o\\right),
```

where ``\\mathbf c_o`` is the centroid of its outer cross-section, and ``A_h`` and
``\\mathbf c_h`` are the area and centroid of each hole. A rectangle's centroid is its
center. The centroid of a rounded sector or of an arc polygon is that of its contour.

An ellipse's centroid is its center. The centroid of a polygon is
``c=\\sum_i(v_i+v_{i+1})(v_i\\times v_{i+1})/(6A)`` in its frame, then placed by its
placement. Disjoint shapes of areas ``A_i`` and centroids ``\\mathbf c_i`` have together the
centroid

```math
\\mathbf c = \\mathbf c_1 + \\frac{1}{A} \\sum_i A_i \\left(\\mathbf c_i - \\mathbf c_1\\right),
```

where ``A = \\sum_i A_i`` and ``\\mathbf c_1`` is the centroid of `first(shapes)`.
"""
centroid(shape::Union{Circular, Tubular}) = (shape.at.x, shape.at.y)

function centroid(sector::SectorShaped)
    if !(iszero(sector.apex) && iszero(nominal(sector.fillet)))
        return centroid(Contour(sector))
    end
    d = 4sin(sector.span / 2) * (sector.ro^3 - sector.ri^3) /
        (3sector.span * (sector.ro^2 - sector.ri^2))
    return sector.at((d, zero(d)))
end

function centroid(shape::PerforatedShape{T}) where {T}
    x₀, y₀ = centroid(shape.outer)
    x, y = zero(T), zero(T)
    for hole in shape.holes
        x, y = (x, y) .- (area(hole)::T) .* ((centroid(hole)::Tuple{T, T}) .- (x₀, y₀))
    end
    return (x₀, y₀) .+ (x, y) ./ area(shape)
end

function centroid(shapes::AbstractVector{<:AbstractShape})
    x₀, y₀ = centroid(first(shapes))
    total = sum(area, shapes)
    x = x₀ + sum(shape -> area(shape) * (first(centroid(shape)) - x₀), shapes) / total
    y = y₀ + sum(shape -> area(shape) * (last(centroid(shape)) - y₀), shapes) / total
    return (x, y)
end

"""
    support(shape)

Return the radius of the smallest circle about the origin that contains `shape` \\[m\\],
the distance of its farthest point from the origin. For a circle or an annulus, it is

```math
S = \\sqrt{x_c^2 + y_c^2} + r_o,
```

where ``(x_c, y_c)`` is the center of `shape` and ``r_o`` its outer radius \\[m\\]. The
support of a [`PerforatedShape`](@ref) is that of its outer cross-section. Of a polygon,
it is the distance of the farthest vertex. The support of a rectangle, a sector, an
ellipse or an arc polygon is that of its contour.

`support(shape, φ)` returns the support function ``\\max(x\\cos φ+y\\sin φ)`` \\[m\\]
of `shape` in the direction `φ` \\[rad\\]: the support of its contour in that direction. For
a `PerforatedShape`, it is that of its outer cross-section, and for a layer that of its
parallel boundary.

Holes do not change the support, so for an annulus or a sector it is the support of the
convex hull.
"""
support(circle::Circular) = distance(circle.at) + circle.r
support(annulus::Tubular) = distance(annulus.at) + annulus.ro
support(shape::AbstractShape) = support(Contour(shape))
support(shape::PerforatedShape) = support(shape.outer)

"""
    distance(shape)

Return the radius of the largest circle about the origin that does not overlap `shape`
\\[m\\]. For a circle or an annulus, it is

```math
\\max(0, d - r_o, r_i - d),
```

where ``d`` is the distance from the origin to the center of `shape`, and ``r_i`` and
``r_o`` are its inner and outer radii. The inner radius of a circle is zero.

For any other shape, it is the distance of its contour. When the origin lies in a hole of a
perforated shape, the distance is that of the nearest point of the hole.
"""
distance(circle::Circular) = max(zero(circle.r), distance(circle.at) - circle.r)

function distance(shape::Tubular)
    offset = distance(shape.at)
    return max(zero(offset), offset - shape.ro, shape.ri - offset)
end

distance(shape::AbstractShape) = distance(Contour(shape))

"""
    boundary(shape)

Return the outline of `shape`. A circle, rectangle, sector, ellipse, polygon and arc polygon
are their own outlines. The outline of an annulus is the circle of its outer radius. The
outline of a [`PerforatedShape`](@ref) is the outline of its outer cross-section. The next
part is resolved against the outline, and the outline is removed from the fill of a group or
an enclosure.
"""
function boundary end

boundary(circle::Circular) = circle
boundary(annulus::Tubular) = Circular(annulus.ro, annulus.at)
boundary(sector::SectorShaped) = sector
boundary(shape::PerforatedShape) = boundary(shape.outer)

"""
    r_in(shape)

Return the inner radius of a circular shape \\[m\\]: zero for a circle.
"""
function r_in end

r_in(circle::Circular) = zero(circle.r)
r_in(annulus::Tubular) = annulus.ri
r_in(sector::SectorShaped) = sector.ri

"""
    r_ex(shape)

Return the outer radius of a circular shape \\[m\\].
"""
function r_ex end

r_ex(circle::Circular) = circle.r
r_ex(annulus::Tubular) = annulus.ro
r_ex(sector::SectorShaped) = sector.ro

# An annulus whose radii tie has no width, and neither has an offset of no thickness, each
# decided on `nominal` within `tolerance`. They are empty. Any other primitive has a width.
function Base.isempty(annulus::Tubular)
    return nominal(annulus.ro) - nominal(annulus.ri) <= tolerance(annulus.ro)
end
Base.isempty(offset::Offset) = nominal(offset.t) <= tolerance(offset.t)
Base.isempty(::AbstractPrimitive) = false

# The first part of a cable keeps its declared cross-section.
resolve(::EmptyBoundary, primitive::AbstractPrimitive) = primitive

# An offset around a circle or an annulus is an annulus: its outer radius is the parallel's.
function resolve(inner::Union{Circular, Tubular}, offset::Offset)
    arc = first(parallel(Contour(boundary(inner)), offset.t).outer)::Arc
    return Tubular(r_ex(inner), arc.r, inner.at)
end

# A declared annulus keeps its radii and takes the placement of the part inside it.
function resolve(inner::Union{Circular, Tubular}, annulus::Tubular)
    return Tubular(validate(annulus, inner).ri, annulus.ro, inner.at)
end

# Each method composes `at` with the placement of the part that it places.
resolve(at::Placement, circle::Circular) = Circular(circle.r, at * circle.at)
function resolve(at::Placement, annulus::Tubular)
    return Tubular(annulus.ri, annulus.ro, at * annulus.at)
end
function resolve(at::Placement, sector::SectorShaped)
    return SectorShaped(
        sector.ri, sector.ro, sector.span, sector.apex, sector.fillet, at * sector.at)
end
function resolve(at::Placement, shape::PerforatedShape)
    outer = resolve(at, shape.outer)
    return PerforatedShape(outer,
        AbstractShape{eltype(outer)}[resolve(at, hole) for hole in shape.holes])
end

Base.map(f, circle::Circular) = Circular(f(circle.r), map(f, circle.at))
function Base.map(f, annulus::Tubular)
    return Tubular(f(annulus.ri), f(annulus.ro), map(f, annulus.at))
end
function Base.map(f, rectangle::Rectangular)
    w, h = f(rectangle.w), f(rectangle.h)
    at = map(f, rectangle.at)
    T = promote_type(Float64, typeof(w), typeof(h), eltype(at))
    return Rectangular{T}(convert(T, w), convert(T, h), convert(Placement{T}, at))
end
Base.map(f, offset::Offset) = Offset(f(offset.t))

# The line of an offset in the printed tree of a part.
printnode(io::IO, offset::Offset) = print(io, "Offset(", offset.t, ")")
function Base.map(f, sector::SectorShaped)
    return SectorShaped(f(sector.ri), f(sector.ro), f(sector.span), f(sector.apex),
        f(sector.fillet), map(f, sector.at))
end
# A perforated cross-section or a polygon equals another when their fields are equal, and
# equal ones have one hash.
function Base.:(==)(a::PerforatedShape, b::PerforatedShape)
    a.outer == b.outer && a.holes == b.holes
end
function Base.hash(shape::PerforatedShape, h::UInt)
    return hash(shape.holes, hash(shape.outer, hash(:PerforatedShape, h)))
end
Base.:(==)(a::Polygonal, b::Polygonal) = a.vertices == b.vertices && a.at == b.at
function Base.hash(polygon::Polygonal, h::UInt)
    return hash(polygon.at, hash(polygon.vertices, hash(:Polygonal, h)))
end

function Base.map(f::F, shape::PerforatedShape) where {F}
    outer = map(f, shape.outer)
    return PerforatedShape(outer,
        AbstractShape{eltype(outer)}[map(f, hole) for hole in shape.holes])
end

centroid(rectangle::Rectangular) = (rectangle.at.x, rectangle.at.y)
boundary(rectangle::Rectangular) = rectangle

support(shape::AbstractShape, φ::Real) = support(Contour(shape), φ)
support(shape::PerforatedShape, φ::Real) = support(shape.outer, φ)

"""
    perimeter(shape)

Return the length of every outer and hole curve of `shape` \\[m\\]:

``P_\\mathrm{circle}=2πr``, ``P_\\mathrm{annulus}=2π(r_i+r_o)`` and
``P_\\mathrm{rectangle}=2(w+h)``, where the radii, width and height are in \\[m\\].
For a sector, an arc polygon and a [`PerforatedShape`](@ref), it is the sum of the lengths
of the curves of the contour.
An ellipse has ``P=4aE(1-b²/a²)``, with ``E`` the complete elliptic integral of the
second kind.

The formula also holds for ``b>a``. The perimeter of a polygon is the sum of the lengths
of its edges. The perimeter of a layer is the sum of the perimeters of its parallel boundary
and its hole.
"""
perimeter(circle::Circular{T}) where {T} = 2T(π) * circle.r
perimeter(annulus::Tubular{T}) where {T} = 2T(π) * (annulus.ri + annulus.ro)
perimeter(rectangle::Rectangular) = 2 * (rectangle.w + rectangle.h)
perimeter(sector::SectorShaped) = perimeter(Contour(sector))
perimeter(shape::PerforatedShape) = perimeter(Contour(shape))

"""
$(TYPEDSIGNATURES)

Return the rectangle placed by `at`, its placement
``\\mathrm{at}\\,\\mathrm{at}_\\mathrm{rectangle}``, in the type that its numbers promote
to with `Float64`. Dimensions and translations are in \\[m\\], rotations in \\[rad\\].
"""
function resolve(at::Placement, rectangle::Rectangular)
    placed = at * rectangle.at
    T = promote_type(Float64, eltype(rectangle), eltype(placed))
    return Rectangular{T}(convert(T, rectangle.w), convert(T, rectangle.h),
        convert(Placement{T}, placed))
end

area(ellipse::Elliptic) = π * ellipse.a * ellipse.b
function area(polygon::Polygonal)
    vertices = polygon.vertices
    return sum(vertices[i][1] * vertices[mod1(i + 1, length(vertices))][2] -
               vertices[i][2] * vertices[mod1(i + 1, length(vertices))][1]
    for i in eachindex(vertices)) / 2
end
centroid(ellipse::Elliptic) = (ellipse.at.x, ellipse.at.y)
function centroid(polygon::Polygonal{T}) where {T}
    x, y = zero(T), zero(T)
    vertices = polygon.vertices
    for i in eachindex(vertices)
        P, Q = vertices[i], vertices[mod1(i + 1, length(vertices))]
        cross = P[1] * Q[2] - P[2] * Q[1]
        x += (P[1] + Q[1]) * cross
        y += (P[2] + Q[2]) * cross
    end
    return polygon.at((x, y) ./ (6area(polygon)))
end
function support(polygon::Polygonal)
    return maximum(hypot(polygon.at(vertex)...) for vertex in polygon.vertices)
end
perimeter(ellipse::Elliptic) = 4ellipse.a * ellipe(1 - ellipse.b^2 / ellipse.a^2)
function perimeter(polygon::Polygonal)
    return sum(hypot((polygon.vertices[mod1(i + 1, length(polygon.vertices))] .-
                      polygon.vertices[i])...) for i in eachindex(polygon.vertices))
end
boundary(ellipse::Elliptic) = ellipse
boundary(polygon::Polygonal) = polygon

"""
$(TYPEDSIGNATURES)

Place the ellipse by ``at_{new}=at\\,at_{ellipse}``. Its semi-axes \\[m\\] are unchanged.
"""
function resolve(at::Placement, ellipse::Elliptic)
    placed = at * ellipse.at
    T = promote_type(Float64, eltype(ellipse), eltype(placed))
    return Elliptic{T}(convert(T, ellipse.a), convert(T, ellipse.b), convert(Placement{T}, placed))
end

"""
$(TYPEDSIGNATURES)

Place the polygon by ``at_{new}=at\\,at_{polygon}``. Its local vertices \\[m\\] are
unchanged.
"""
function resolve(at::Placement, polygon::Polygonal)
    placed = at * polygon.at
    T = promote_type(eltype(placed), eltype(polygon))
    return Polygonal{T}(Tuple{T, T}[convert.(T, vertex) for vertex in polygon.vertices],
        convert(Placement{T}, placed))
end

"""
$(TYPEDSIGNATURES)

Map the semi-axes \\[m\\] and placement of `ellipse` by ``x\\mapsto f(x)``.
"""
function Base.map(f, ellipse::Elliptic)
    return Elliptic(f(ellipse.a), f(ellipse.b), map(f, ellipse.at))
end

"""
$(TYPEDSIGNATURES)

Map the local vertex coordinates \\[m\\] and placement of `polygon` by ``x\\mapsto f(x)``.
"""
function Base.map(f, polygon::Polygonal)
    return Polygonal([map(f, vertex) for vertex in polygon.vertices], map(f, polygon.at))
end

"""
$(TYPEDSIGNATURES)

Resolve a distance ``t`` \\[m\\] outward over the outer boundary of `shape`.
Return the layer of thickness `t`, ``PerforatedShape(parallel,[boundary(shape)])``.
The outer outline of the layer is the parallel of the contour of `boundary(shape)`, which
is its `boundary`. Its one hole is `boundary(shape)`, whatever the holes of `shape`.

# Errors

Throws `DomainError`, as `parallel(contour, d)` does, where the outward parallel of the
contour self-intersects.
"""
function resolve(shape::AbstractShape, offset::Offset)
    T = promote_type(eltype(shape), typeof(offset.t))
    return PerforatedShape(
        ArcPolygon{T}(parallel(Contour(boundary(shape)), offset.t).outer),
        AbstractShape{eltype(shape)}[boundary(shape)])
end
