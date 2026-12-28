"""
$(TYPEDEF)

Represent a straight curve between two points in the cross-section plane.

$(TYPEDFIELDS)
"""
struct Segment{T <: Real}
    "Coordinates at `t = 0` in \\[m\\]."
    p::Complex{T}
    "Coordinates at `t = 1` in \\[m\\]."
    q::Complex{T}
    function Segment{T}(p, q) where {T <: Real}
        return new{T}(p, q)
    end
end

"""
$(TYPEDSIGNATURES)

Construct a segment from the points `p` and `q` \\[m\\], in the type that their
coordinates promote to with `Float64`.

# Errors

- Throws `DomainError` when a coordinate is not finite or the points coincide.
"""
function Segment(p::Number, q::Number)
    T = promote_type(Float64, real(typeof(p)), real(typeof(q)))
    segment = Segment{T}(convert(Complex{T}, p), convert(Complex{T}, q))
    all(isfinite, (segment.p, segment.q)) || throw(DomainError(
        (segment.p, segment.q), "Segment coordinates must be finite"))
    segment.p != segment.q || throw(DomainError(
        (segment.p, segment.q), "Segment endpoints must differ"))
    return segment
end

"""
$(TYPEDEF)

Represent a circular curve from the x-axis of its placement over a signed angular span.
A positive span runs counterclockwise and a negative span clockwise.

$(TYPEDFIELDS)
"""
struct Arc{T <: Real}
    "Center \\[m\\] and initial direction \\[rad\\]."
    at::Placement{T}
    "Radius \\[m\\]."
    r::T
    "Signed angular span \\[rad\\]."
    span::T
    function Arc{T}(at, r, span) where {T <: Real}
        return new{T}(at, r, span)
    end
end

"""
$(TYPEDSIGNATURES)

Construct an arc at `at` with radius `r` \\[m\\] and signed angular `span` \\[rad\\].
The translation of the placement is in \\[m\\] and its rotation in \\[rad\\].
The arguments promote with `Float64`.

# Errors

- Throws `DomainError` when `r` is not positive and finite, or when `span` is not finite
  or does not satisfy ``0 < |\\mathrm{span}| \\leq 2\\pi``.
"""
function Arc(at::Placement, r::Real, span::Real)
    T = promote_type(Float64, eltype(at), typeof(r), typeof(span))
    arc = Arc{T}(convert(Placement{T}, at), convert(T, r), convert(T, span))
    isfinite(arc.r) && arc.r > zero(arc.r) ||
        throw(DomainError(arc.r, "Arc.r must be positive and finite"))
    isfinite(arc.span) && zero(arc.span) < abs(arc.span) <= 2T(π) ||
        throw(DomainError(arc.span, "Arc.span must be finite with 0 < |span| ≤ 2π"))
    return arc
end

"""
$(TYPEDEF)

Represent a placed elliptic curve with parametric angle ``θ=φ0+s\\,span``.
A positive span runs counterclockwise. The curve is displaced outward by its normal offset.

$(TYPEDFIELDS)
"""
struct EllipticArc{T <: Real}
    "Center \\[m\\] and direction of semi-axis `a` \\[rad\\]."
    at::Placement{T}
    "Semi-axis along the local x-axis \\[m\\]."
    a::T
    "Semi-axis along the local y-axis \\[m\\]."
    b::T
    "Parametric angle at the start \\[rad\\]."
    φ0::T
    "Signed parametric span \\[rad\\]."
    span::T
    "Distance along the outward normal \\[m\\], zero for an ellipse's own contour."
    offset::T
    @doc """
    $(TYPEDSIGNATURES)

    Construct an elliptic arc with no check. Its semi-axes and normal `offset` are in
    \\[m\\], and its parametric angles are in \\[rad\\]. It is used for an arc that the
    package derives from a checked one, such as a placed arc.
    """
    function EllipticArc{T}(
            at::Placement{T}, a::T, b::T, φ0::T, span::T, offset::T) where {T <: Real}
        return new{T}(at, a, b, φ0, span, offset)
    end
end

"""
$(TYPEDSIGNATURES)

Construct an elliptic arc from its placement, semi-axes \\[m\\], initial parametric
angle and signed span \\[rad\\], and normal `offset` \\[m\\] (zero by default),
promoted with `Float64`.

# Errors

- Throws `DomainError` when a semi-axis is not positive and finite, the initial angle is not
  finite, or the span does not satisfy ``0<|span|≤2π`` \\[rad\\].
- Throws `DomainError` when the normal offset is not finite or not above ``-ρ_{min}``
  \\[m\\]. The radius ``ρ_{min}`` is the least of
  ``ρ(θ)=(a^2\\sin^2θ+b^2\\cos^2θ)^{3/2}/(ab)`` over the range of the arc.
"""
function EllipticArc(
        at::Placement, a::Real, b::Real, φ0::Real, span::Real, offset::Real = 0)
    T = promote_type(
        Float64, eltype(at), typeof(a), typeof(b), typeof(φ0), typeof(span), typeof(offset))
    arc = EllipticArc{T}(convert(Placement{T}, at), convert(T, a), convert(T, b),
        convert(T, φ0), convert(T, span), convert(T, offset))
    isfinite(nominal(arc.a)) && nominal(arc.a) > 0 ||
        throw(DomainError(arc.a, "EllipticArc.a must be positive and finite"))
    isfinite(nominal(arc.b)) && nominal(arc.b) > 0 ||
        throw(DomainError(arc.b, "EllipticArc.b must be positive and finite"))
    isfinite(nominal(arc.φ0)) ||
        throw(DomainError(arc.φ0, "EllipticArc.φ0 must be finite"))
    isfinite(nominal(arc.span)) && 0 < abs(nominal(arc.span)) <= 2π ||
        throw(DomainError(arc.span, "EllipticArc.span must be finite with 0 < |span| ≤ 2π"))
    isfinite(nominal(arc.offset)) &&
    nominal(nominal(arc.span) > 0 ? dimension(arc) : dimension(reverse(arc))) > 0 ||
        throw(DomainError(arc.offset,
            "EllipticArc.offset must be finite and above minus its smallest radius of curvature"))
    return arc
end

"""
$(TYPEDSIGNATURES)

Return ``at((a\\cos θ,b\\sin θ)+d(b\\cos θ,a\\sin θ)/ρ)`` \\[m\\], with ``θ=φ0+s\\,span`` \\[rad\\]
for ``s∈[0,1]`` \\[dimensionless\\], ``ρ=hypot(b cos θ,a sin θ)`` \\[m\\]
and ``d=offset`` \\[m\\].
"""
function (arc::EllipticArc)(s::Real)
    sine, cosine = sincos(arc.φ0 + s * arc.span)
    n = complex(arc.b * cosine, arc.a * sine)
    return arc.at(complex(arc.a * cosine, arc.b * sine) + arc.offset * n / abs(n))
end

"""
$(TYPEDSIGNATURES)

Return the fraction of a revolution \\[dimensionless\\] by which the normal of the straight
curve `segment` turns, which is zero.
"""
turn(segment::Segment{T}) where {T} = zero(T)

"""
$(TYPEDSIGNATURES)

Return the fraction of a revolution \\[dimensionless\\] by which the normal of the circular
curve `arc` turns, `abs(span) / (2π)` of its signed span \\[rad\\].
"""
turn(arc::Arc{T}) where {T} = abs(arc.span) / 2T(π)

"""
$(TYPEDSIGNATURES)

Return the fraction of a revolution \\[dimensionless\\] by which the normal of the elliptic
curve `arc` turns, ``|α(θ₂)-α(θ₁)|/(2π)`` between its parametric ends ``θ₁,θ₂`` \\[rad\\], with
``α(θ)=θ+\\operatorname{atan}\\bigl((a-b)\\sin θ\\cos θ,b\\cos^2θ+a\\sin^2θ\\bigr)`` the angle of
the normal from the first axis of the ellipse, for the semi-axes ``a,b`` \\[m\\].
"""
function turn(arc::EllipticArc{T}) where {T}
    return abs(normal(arc, arc.φ0 + arc.span) - normal(arc, arc.φ0)) / 2T(π)
end

"""
$(TYPEDSIGNATURES)

Return the angle ``α`` \\[rad\\] of the normal of the ellipse of `arc` at its parametric angle
`θ` \\[rad\\], from the first axis of the ellipse:

```math
α(θ)=θ+\\operatorname{atan}\\bigl((a-b)\\sin θ\\cos θ,b\\cos^2θ+a\\sin^2θ\\bigr),
```

with the semi-axes ``a,b`` \\[m\\]. A normal offset leaves it.
"""
function normal(arc::EllipticArc, θ::Real)
    sine, cosine = sincos(θ)
    return θ + atan((arc.a - arc.b) * sine * cosine, arc.b * cosine^2 + arc.a * sine^2)
end

"""
$(TYPEDSIGNATURES)

Return the parallel of `curve` at outward distance `d` in \\[m\\].

``p_d=p+d n``, with ``n`` the unit normal on the right of the segment.
"""
function parallel(curve::Segment, d::Real)
    n = -im * sign(curve.q - curve.p)
    return Segment{promote_type(eltype(curve), typeof(d))}(curve.p + d * n, curve.q + d * n)
end

"""
$(TYPEDSIGNATURES)

Return the parallel of `curve` at outward distance `d` in \\[m\\].

``r_d=r+sign(span)d``.
"""
function parallel(curve::Arc, d::Real)
    return Arc{promote_type(eltype(curve), typeof(d))}(
        curve.at, curve.r +
                  sign(curve.span) * d, curve.span)
end

"""
$(TYPEDSIGNATURES)

Return the parallel of `curve` at outward distance `d` in \\[m\\].

``offset_d=offset+sign(span)d``.
"""
function parallel(curve::EllipticArc, d::Real)
    return EllipticArc(curve.at, curve.a, curve.b, curve.φ0, curve.span,
        curve.offset + sign(curve.span) * d)
end

"""
$(TYPEDSIGNATURES)

Return the parameter of `curve` at the angle `θ` \\[rad\\] of its parametrization. It is the
angle from the curve's start in the sense of its span, reduced modulo ``2π`` and divided by
``|span|``. An arc's angle is its direction about its center, ``at.φ + t\\,span``. An
elliptic arc's is its parametric angle in the frame of its ellipse, ``φ_0 + t\\,span``. The
parameter lies in ``[0, 1]`` on the curve and above 1 off it.

The number of turns removed by the reduction is computed from the `nominal` angle. At the
start of the curve the parameter so has the derivative of the angle.
"""
function parameter(curve::Arc, θ::Real)
    x = sign(curve.span) * (θ - curve.at.φ)
    return (mod(nominal(x), 2oftype(nominal(x), π)) + (x - nominal(x))) / abs(curve.span)
end

function parameter(curve::EllipticArc, θ::Real)
    x = sign(curve.span) * (θ - curve.φ0)
    return (mod(nominal(x), 2oftype(nominal(x), π)) + (x - nominal(x))) / abs(curve.span)
end

"""
$(TYPEDSIGNATURES)

Place the endpoints of `curve` \\[m\\] by `at`, whose translation is in \\[m\\]
and rotation in \\[rad\\].
"""
function resolve(at::Placement, curve::Segment)
    return Segment{promote_type(eltype(at), eltype(curve))}(at(curve.p), at(curve.q))
end

"""
$(TYPEDSIGNATURES)

Place the center and initial direction of `curve` by `at`. Coordinates and radius
are in \\[m\\], and angles in \\[rad\\].
"""
function resolve(at::Placement, curve::Arc)
    return Arc{promote_type(eltype(at), eltype(curve))}(at * curve.at, curve.r, curve.span)
end

"""
$(TYPEDSIGNATURES)

Place the center and axes of `curve` by `at`. Coordinates, semi-axes and normal
offset are in \\[m\\], and angles in \\[rad\\].
"""
function resolve(at::Placement, curve::EllipticArc)
    placed = at * curve.at
    T = promote_type(eltype(placed), typeof(curve.a))
    return EllipticArc{T}(convert(Placement{T}, placed), convert(T, curve.a),
        convert(T, curve.b), convert(T, curve.φ0), convert(T, curve.span),
        convert(T, curve.offset))
end

"""
$(TYPEDSIGNATURES)

Return `curve` traversed in the opposite direction. Coordinates and lengths are in \\[m\\],
and angles are in \\[rad\\].
"""
function Base.reverse(curve::Segment)
    return Segment{eltype(curve)}(curve.q, curve.p)
end

"""
$(TYPEDSIGNATURES)

Return `curve` traversed in the opposite direction. Coordinates and lengths are in \\[m\\],
and angles are in \\[rad\\].
"""
function Base.reverse(curve::Arc)
    T = eltype(curve)
    return Arc{T}(Placement{T}(curve.at.x, curve.at.y, curve.at.φ + curve.span), curve.r, -curve.span)
end

"""
$(TYPEDSIGNATURES)

Return `curve` traversed in the opposite direction. Coordinates and lengths are in \\[m\\],
and angles are in \\[rad\\].
"""
function Base.reverse(curve::EllipticArc)
    return EllipticArc(
        curve.at, curve.a, curve.b, curve.φ0 + curve.span, -curve.span, curve.offset)
end

"""
$(TYPEDSIGNATURES)

Return the parameters `(near, far)` of the points of `curve` nearest to and farthest from
the point `m` \\[m\\], its ends included. A segment's nearest point is the foot of `m`,
clamped to the segment. An arc's lie in the directions from its center toward `m` and away
from it, each clamped to the span, or at an end. About its center, every point of an arc
lies at its radius, and both are its start.

The points of an elliptic arc lie where its distance from `m` is stationary. In the
ellipse's frame, with ``(x, y)`` the center less `m`, the condition
``(b^2-a^2)\\sin θ\\cos θ-a x\\sin θ+b y\\cos θ=0`` holds there. Its roots are bracketed
between the quadrant ends and the angles of ``\\tan^3 θ=-b y/(a x)``. Each bracket is
bisected, and the roots in the arc are compared with its ends. With a regular normal offset,
the stationary parameters are the same.
"""
function apsides(curve::Segment{T}, m::Complex) where {T}
    t = clamp(foot(curve, m), zero(T), one(T))
    return (near = t, far = argmax(t -> nominal(abs(curve(t) - m)), (zero(T), one(T))))
end

function apsides(curve::Arc{T}, m::Complex) where {T}
    z = curve.at(0) - m
    iszero(nominal(z)) && return (near = zero(real(z)), far = zero(real(z)))
    toward = clamp(foot(curve, m), zero(T), one(T))
    away = clamp(parameter(curve, angle(z)), zero(T), one(T))
    return (near = argmin(t -> nominal(abs(curve(t) - m)), (zero(T), one(T), toward)),
        far = argmax(t -> nominal(abs(curve(t) - m)), (zero(T), one(T), away)))
end

"""
$(TYPEDSIGNATURES)

Return the largest projection of `curve` on the direction `φ` \\[rad\\], in \\[m\\]: its
support function ``\\max(x\\cos φ+y\\sin φ)``. Its ends are candidates, and of equal
projections the earliest is taken. A segment's lies at an end. An arc's lies in the direction
`φ` from its center, clamped to the span. An elliptic arc's lies at the parametric angle
``θ=\\operatorname{atan}(b\\sin ψ,a\\cos ψ)``, with ``ψ=φ-at.φ``, where its outward normal
points along `φ`, clamped to the span. With a regular normal offset, it is the same point.
"""
function support(curve::Segment, φ::Real)
    # Each projection is real(conj(cis(φ)) * z), not real(cis(-φ) * z): Base's sine of the
    # irrational π is exactly 0, and the negation would first round π to a Float64.
    u = conj(cis(φ))
    return argmax(nominal, (real(u * curve.p), real(u * curve.q)))
end

function support(curve::Arc{T}, φ::Real) where {T}
    toward = clamp(parameter(curve, φ), zero(T), one(T))
    u = conj(cis(φ))
    return argmax(nominal, map(t -> real(u * curve(t)), (zero(T), one(T), toward)))
end

function support(curve::EllipticArc{T}, φ::Real) where {T}
    ψ = φ - curve.at.φ
    toward = clamp(parameter(curve, atan(curve.b * sin(ψ), curve.a * cos(ψ))), zero(T), one(T))
    u = conj(cis(φ))
    return argmax(nominal, map(t -> real(u * curve(t)), (zero(T), one(T), toward)))
end

"""
A curve of a contour is a [`Segment`](@ref), an [`Arc`](@ref) or an [`EllipticArc`](@ref) in the floating type `T`.
"""
const Curve{T} = Union{Segment{T}, Arc{T}, EllipticArc{T}}
const Round{T} = Union{Arc{T}, EllipticArc{T}}

Base.eltype(::Curve{T}) where {T} = T

"""
$(TYPEDEF)

Represent the closed paths that bound a region of the plane. The region lies on the left of
every curve: its outer path runs counterclockwise and the path of each hole clockwise.

$(TYPEDFIELDS)
"""
struct Contour{T <: Real}
    "Closed paths of curves, the outer path first, with coordinates in \\[m\\] and angles in \\[rad\\]."
    paths::Vector{Vector{Curve{T}}}
    @doc """
    $(TYPEDSIGNATURES)

    Construct a contour from its `paths`, whose coordinates are in \\[m\\] and angles in
    \\[rad\\]. Each path is nonempty and closed: the ends of consecutive curves meet within
    the [`tolerance`](@ref) of the largest absolute coordinate at the path's ends. A contour
    of no path bounds no region.

    `Contour{T}(paths)` does not check the paths. It is used for paths closed by their
    builder, such as the four arcs of a circle.

    # Errors

    - Throws `DomainError` if a path is empty or its ends do not meet.
    """
    function Contour(paths::Vector{Vector{Curve{T}}}) where {T <: Real}
        return validate(new{T}(paths))
    end
    # Paths that their builder closes take no check of their ends.
    function Contour{T}(paths::Vector{Vector{Curve{T}}}) where {T <: Real}
        return new{T}(paths)
    end
end

function validate(contour::Contour{T}) where {T}
    for path in contour.paths
        isempty(path) && throw(DomainError(path, "Contour paths must be nonempty"))
        largest = zero(T)
        for curve in path, t in (0, 1), coordinate in reim(curve(t))
            largest = max(largest, abs(coordinate))
        end
        for k in eachindex(path)
            endpoint = path[k](1)
            nextpoint = path[mod1(k + 1, length(path))](0)
            all(abs.(reim(endpoint - nextpoint)) .<= tolerance(largest)) ||
                throw(DomainError(path, "Contour path must be closed at curve $k"))
        end
    end
    return contour
end

Base.eltype(::Contour{T}) where {T} = T

"""
$(TYPEDSIGNATURES)

Place `contour` by `at`, each curve of each of its paths in order:
``P\\mapsto\\mathrm{at}(P)`` for segment ends and ``c\\mapsto\\mathrm{at}\\,c`` for arc
placements. Coordinates are in \\[m\\] and rotations in \\[rad\\]. The normal offset \\[m\\]
of each elliptic arc is unchanged.
"""
function resolve(at::Placement, contour::Contour{T}) where {T}
    S = promote_type(eltype(at), T)
    return Contour(Vector{Curve{S}}[Curve{S}[resolve(at, curve) for curve in path]
                                    for path in contour.paths])
end

"""
    istangent(a, b)

Return whether `a` and `b` are tangent: they meet at a point where their tangents agree.
Consecutive curves are tangent at their junction when the direction of `a` at its end agrees
with that of `b` at its start. Their sine is within the tolerance at one, and their cosine
is positive. The method for a cross-section and a circle is defined in the data model. They
are tangent when the outline of the cross-section touches the circle.
"""
function istangent end

function istangent(a::Curve, b::Curve)
    cosine, sine = nominal.(reim(conj(direction(a, 1)) * direction(b, 0)))
    return cosine > 0 && abs(sine) <= tolerance(one(sine))
end

# An angular range common to two curves exists for two arcs of one kind alone.
"""
$(TYPEDSIGNATURES)

Return the winding of `curve` about the point `m` \\[m\\]: the signed fraction of a
revolution that the direction from `m` to the curve sweeps along it. For a segment, that is
the angle between its two ends as seen from `m`.

An arc or an elliptic arc sweeps the angle of its chord. When `m` lies in the bulge between
the curve and its chord, it sweeps one revolution more, in the sense of its span. There `m`
lies strictly on the inner side of the tangents at both ends and at the point of the curve
nearest it. It also lies on the side of the chord where the curve lies, unless the curve
makes a full turn. There the angle of the chord is opposite in sense to the span.

On the chord that angle is half a revolution in either sense, and the winding is the same
from both sides. The points of the curve itself count as outside.

For a closed path, return the sum of the `winding` of its curves about `m`, rounded to an
integer: the number of turns the path makes about `m`.
"""
function winding(curve::Segment{T}, m::Complex) where {T}
    return angle(conj(curve.p - m) * (curve.q - m)) / 2T(π)
end

function winding(curve::Round{T}, m::Complex) where {T}
    σ = sign(curve.span)
    # The tuple has one type of element. With `(0, 1, near)` each call allocates 176 bytes.
    inside = all((zero(T), one(T), apsides(curve, m).near)) do t
        σ * nominal(imag(conj(direction(curve, t)) * (m - curve(t)))) > 0
    end
    α = angle(conj(curve(0) - m) * (curve(1) - m))
    if abs(nominal(curve.span)) < 2π
        inside &= nominal(σ * α) < 0
    end
    return (α + 2T(π) * σ * inside) / 2T(π)
end

function winding(path::AbstractVector{<:Curve}, m)
    return round(Int, nominal(sum(curve -> winding(curve, m), path)))
end

"""
$(TYPEDSIGNATURES)

Return `true` when the point `m` \\[m\\] lies in the region that `contour` bounds, on the
left of its curves. The `winding` of its paths about `m` then adds up to one in the region
within a first path that runs counterclockwise, and to zero in the region outside a first
path that runs clockwise. The points of its curves count as outside.
"""
function Base.in(m::Number, contour::Contour)
    turns = 0
    for path in contour.paths
        turns += winding(path, m)
    end
    return turns == (nominal(area(first(contour.paths))) > 0)
end

"""
$(TYPEDSIGNATURES)

Return the parameters at which `curve` meets a curve of `C`, in order, with its ends 0 and
1: those of their `stationary` pairs at no distance within `tol` \\[m\\].
"""
function meets(curve::Curve{S}, C::Contour{T}, tol::Real) where {S, T}
    R = promote_type(S, T)
    cuts = [zero(R), one(R)]
    for edge in Iterators.flatten(C.paths), (s, _, d) in stationary(curve, edge)

        nominal(d) <= tol && push!(cuts, s)
    end
    return sort!(cuts; by = nominal, alg = InsertionSort)
end

"""
$(TYPEDSIGNATURES)

Return the pieces of `curve` between the points where it meets a curve of `C`, each as
`(s, t, place)`: its parameters and the place of its middle, `:inside` the region,
`:outside` it, or on a curve of `C` and along it, the same way (`:along`) or the other
(`:against`). The curves meet at their `stationary` pairs at no distance within `tol`
\\[m\\]. A middle is on a curve within `tol` and along it within `√eps` of the sine.
"""
function clip(curve::Curve{S}, C::Contour{T}, tol::Real) where {S, T}
    edges = Iterators.flatten(C.paths)
    cuts = unique!(nominal, meets(curve, C, tol))
    return map(1:(length(cuts) - 1)) do k
        s, t = cuts[k], cuts[k + 1]
        m = curve((s + t) / 2)
        edge = argmin(e -> nominal(distance(e, m)), edges)
        τ = apsides(edge, m).near
        u = conj(direction(edge, τ)) * direction(curve, (s + t) / 2)
        on = nominal(abs(edge(τ) - m)) <= tol && abs(nominal(imag(u))) <= tolerance(1.0)
        (s, t,
            on ? (nominal(real(u)) > 0 ? :along : :against) : m in C ? :inside : :outside)
    end
end

"""
$(TYPEDSIGNATURES)

Return `true` when `curve` lies within the region that `contour` bounds, its curves
included. `curve` is cut where it meets a curve of `contour`, at the parameters of their
`stationary` pairs at no distance within the tolerance below, and at its point nearest each
of their ends. Between two crossings a piece of `curve` lies wholly inside the region or
wholly outside it. The test evaluates each cut and the middle of each piece between two
cuts. Such a point passes when it lies in the
region, by `in`, or on a curve of `contour` within the tolerance ``√eps(x)\\max(1,x)`` of
the `far` distance ``x`` of `contour` \\[m\\]. Decisions are made on `nominal` values.

# Errors

- Throws `DomainError` for an elliptic arc beside an elliptic arc of another ellipse.
"""
function Base.issubset(curve::Curve{S}, contour::Contour{T}) where {S, T}
    edges = reduce(vcat, contour.paths)
    reach = far(contour)
    cuts = meets(curve, contour, tolerance(reach))
    for edge in edges
        push!(cuts, apsides(curve, edge(0)).near)
    end
    sort!(cuts; by = nominal, alg = InsertionSort)
    return all(eachindex(cuts)) do k
        all((cuts[k], (cuts[k] + cuts[min(k + 1, end)]) / 2)) do s
            m = curve(s)
            m in contour ||
                any(
                    edge -> nominal(distance(edge, m)) <= tolerance(reach),
                    edges)
        end
    end
end

"""
$(TYPEDSIGNATURES)

Return the contour of the region common to the regions that `A` and `B` bound, each inside
its first path. Each curve of one path is cut where it meets a curve of the other: at the
parameters of their `stationary` pairs at no distance, within the tolerance below.

Whether a piece belongs to the result is tested at its middle. A piece on a curve of the
other path belongs to the result when both run the same way there. It lies on that curve
within the tolerance ``√eps(x)\\max(1,x)`` of the larger `far` distance ``x`` of the two
contours \\[m\\]. It also lies along that curve: the sine of the angle between the two is
within ``√eps``. Any other piece belongs to the result when its middle lies in the other
region, by `in`. A short piece that crosses the other path is such a piece.

The result is one path of these pieces, each joined to the piece that starts at its end.
A stretch common to both paths appears in it once.

For regions with no common point, the result is the contour of no path.
Decisions are made on `nominal` values.

# Errors

- Throws `DomainError` when the common part is several regions.
- Throws `DomainError` for an elliptic arc beside an elliptic arc of another ellipse.
"""
function Base.intersect(A::Contour{T}, B::Contour{T}) where {T}
    tol = tolerance(max(far(A), far(B)))
    kept = Curve{T}[]
    for (own, other, takes) in ((A, B, true), (B, A, false))
        foreach(Iterators.flatten(own.paths)) do curve
            # A run of consecutive pieces of the result.
            a, b = zero(T), zero(T)
            inside = false
            for (s, t, place) in [clip(curve, other, tol); (one(T), one(T), :outside)]
                within = place === :inside || takes && place === :along
                if within == inside && nominal(b) == nominal(s)
                    b = t
                else
                    if inside &&
                       max(nominal(abs(curve(b) - curve(a))),
                        nominal(abs(curve((a + b) / 2) - curve(a)))) > tol
                        push!(kept, curve(a, b))
                    end
                    a, b, inside = s, t, within
                end
            end
        end
    end
    paths = Vector{Curve{T}}[]
    while !isempty(kept)
        path = Curve{T}[popfirst!(kept)]
        while !isempty(kept) && nominal(abs(first(path)(0) - last(path)(1))) > tol
            e = last(path)(1)
            push!(path, popat!(kept, argmin(k -> nominal(abs(kept[k](0) - e)), eachindex(kept))))
        end
        push!(paths, path)
    end
    count(path -> nominal(area(path)) > 0, paths) > 1 && throw(DomainError(length(paths),
        "the regions of two contours must have one region in common, and they have several"))
    return Contour(sort!(paths; by = path -> nominal(area(path)) < 0))
end

"""
$(TYPEDSIGNATURES)

Return `true` when the regions that `A` and `B` bound have no region in common: no curve of
one path runs in the other region, or along a curve of the other path in the same sense. Each
curve is cut and placed by `clip`, within the tolerance of `intersect`. Regions that touch
along a curve run against each other there, and lie apart.

# Errors

- Throws `DomainError` for an elliptic arc beside an elliptic arc of another ellipse.
"""
function Base.isdisjoint(A::Contour, B::Contour)
    tol = tolerance(max(far(A), far(B)))
    return all(((A, B), (B, A))) do (own, other)
        all(Iterators.flatten(own.paths)) do curve
            all(clip(curve, other, tol)) do (s, t, place)
                place in (:outside, :against) ||
                    max(nominal(abs(curve(t) - curve(s))),
                        nominal(abs(curve((s + t) / 2) - curve(s)))) <= tol
            end
        end
    end
end

"""
    power_diagram(outline, y, w)

Return the cells of the power diagram of the sites `y` with the weights `w` in the region
that `outline` bounds, one contour for each site. Cell ``i`` contains the points of the
region ``Ω`` where the power ``|x-y_i|^2-w_i`` of site ``i`` is the least:

```math
C_i = \\{x ∈ Ω : |x-y_i|^2-w_i ≤ |x-y_j|^2-w_j \\text{ for all } j\\}.
```

The face of the cells ``i`` and ``j`` lies on the line
``2x·(y_j-y_i)=|y_j|^2-|y_i|^2-w_j+w_i``. The half-planes of site ``i`` are cut from a disc
that contains the region, by `intersect`, the nearest site first, and what is left is convex
after every cut. A line that does not cross it, by its `support`, is skipped. Cell ``i`` is
the region cut by what is left, once. The cells of equal weights are those of the Voronoi
diagram. A cell with no point is the contour of no path.

# Arguments

- `outline`: contour of one closed path that bounds the region \\[m\\].
- `y`: sites, each a coordinate pair \\[m\\].
- `w`: weight of each site \\[m²\\].
"""
function power_diagram(outline::Contour{T}, y::Vector{Complex{T}},
        w::Vector{T}) where {T}
    # The disc and the half-planes reach past the region. Those lengths are no quantity of
    # the sites, and the distance of a face through the origin has no derivative.
    ρ = 2 * nominal(far(outline))
    return map(eachindex(y)) do i
        cell = Contour([Curve{T}[Arc(Placement(zero(T), zero(T), φ), ρ, π) for φ in (0, π)]])
        for j in sortperm([nominal(abs(site - y[i])) for site in y])
            (j == i || isempty(cell.paths)) && continue
            n = y[j] - y[i]
            d = abs(n)
            c = (abs2(y[j]) - abs2(y[i]) - w[j] + w[i]) / 2
            nominal(support(cell, angle(n))) <= nominal(c / d) && continue
            o = c / d^2 * n
            u = im * n / d
            reach = 2 * (abs(nominal(o)) + ρ)
            cell = cell ∩ Contour([
                Curve{T}[Segment(o - reach * u, o + reach * u),
                Arc(Placement(o, angle(u)), reach, π)]])
        end
        isempty(cell.paths) ? cell : outline ∩ cell
    end
end

"""
    area(contour)
    area(path)
    area(curve, o)

Return the signed area of the region that `contour` bounds \\[m²\\], positive
counterclockwise: the sum of the areas of its paths, where that of a hole is negative. The
area of a closed `path` is Green's integral about its first point ``\\mathbf o``,
``A = \\frac12 \\oint (\\mathbf x-\\mathbf o)\\times d\\mathbf x``, the sum of
`area(curve, o)` over its curves.

`area(curve, o)` is the signed area that the segments from the point `o` \\[m\\] to `curve`
sweep. In the formulas below, every point and center is measured from ``\\mathbf o``. A
segment from ``P`` to ``Q`` sweeps ``(P \\times Q)/2``. An arc of radius ``ρ`` about ``c``
from ``θ_1`` to ``θ_2`` sweeps ``ρ^2(θ_2-θ_1)/2 + c\\times(Q-P)/2``.

An elliptic arc sweeps ``ab\\,span/2+c\\times(Q-P)/2``.
With a normal offset ``d``, the term ``dL-d[p⋅τ̂]/2+d²Δα/2`` is added, where
``L=∫ρ\\,dθ``, ``ρ=hypot(b cos θ,a sin θ)``, and
``Δα=span+[atan((a-b)sin θ cos θ,b cos²θ+a sin²θ)]``.
Here ``p`` is the base point and ``τ̂`` its unit tangent.
"""
function area end

function area(curve::Segment, o)
    return imag(conj(curve.p - o) * (curve.q - o)) / 2
end

function area(curve::Arc, o)
    return (curve.r^2 * curve.span + imag(conj(curve.at(0) - o) * (curve(1) - curve(0)))) /
           2
end

function area(curve::EllipticArc{T}, o) where {T}
    θ₁, θ₂ = curve.φ0, curve.φ0 + curve.span
    P = reim(curve.at(complex(curve.a * cos(θ₁), curve.b * sin(θ₁))) - o)
    Q = reim(curve.at(complex(curve.a * cos(θ₂), curve.b * sin(θ₂))) - o)
    X, Y = reim(curve.at(0) - o)
    a, b, d = curve.a, curve.b, curve.offset
    Δα = sign(curve.span) * 2T(π) * turn(curve)
    c, s = cos(curve.at.φ), sin(curve.at.φ)
    τ₁ = ((-a * sin(θ₁) * c - b * cos(θ₁) * s),
        (-a * sin(θ₁) * s + b * cos(θ₁) * c)) ./ hypot(b * cos(θ₁), a * sin(θ₁))
    τ₂ = ((-a * sin(θ₂) * c - b * cos(θ₂) * s),
        (-a * sin(θ₂) * s + b * cos(θ₂) * c)) ./ hypot(b * cos(θ₂), a * sin(θ₂))
    return (curve.a * curve.b * curve.span +
            X * (Q[2] - P[2]) - Y * (Q[1] - P[1])) / 2 +
           (d * sign(curve.span) * perimeter(curve) -
            d / 2 *
            (Q[1] * τ₂[1] + Q[2] * τ₂[2] -
             P[1] * τ₁[1] - P[2] * τ₁[2]) - d^2 / 2 * Δα)
end

function area(path::AbstractVector{<:Curve})
    o = first(path)(0)
    return sum(curve -> area(curve, o), path)
end

function area(contour::Contour{T}) where {T}
    A = zero(T)
    for path in contour.paths
        A += area(path)
    end
    return A
end

"""
    moment(path)
    moment(curve, o)

Return the first moment of area \\[m³\\] of the region that the closed `path` bounds, about
the origin, as the complex number ``M_x+\\mathrm{i}M_y``:
``\\mathbf M = \\mathbf M_o + A\\,\\mathbf o``. Here ``\\mathbf M_o`` is the sum of
`moment(curve, o)` over the curves of `path` about its first point ``\\mathbf o``, and ``A``
is the area of `path`.

`moment(curve, o)` is the first moment about the point `o` \\[m\\] of the region that the
segments from `o` to `curve` sweep. In the formulas below, every point and center is
measured from ``\\mathbf o``. A segment from ``P`` to ``Q`` contributes
``(P+Q)(P\\times Q)/6``. The moment of an arc of radius ``ρ`` about the center ``c`` is that
chord moment plus the moment of the circular segment,

```math
\\frac{cρ^2(Δ-\\sin Δ)}{2}
+ \\frac{ρ^3}{3}\\,(\\sin θ_2-\\sin θ_1,\\; \\cos θ_1-\\cos θ_2)
- \\frac{ρ^2\\sin Δ}{6}\\,(P+Q-2c), \\qquad Δ=θ_2-θ_1.
```

An elliptic arc has the semi-axes ``a`` and ``b`` and the rotation ``φ``. With
``L=R(φ)\\,\\mathrm{diag}(a,b)``, ``u_i=(\\cos θ_i,\\sin θ_i)`` and
``B=ab(Δ-\\sin Δ)/2``, its moment is the chord moment plus

```math
cB + ab\\,L\\left(\\frac{(\\sin θ_2-\\sin θ_1,\\; \\cos θ_1-\\cos θ_2)}{3}
- \\frac{\\sin Δ\\,(u_1+u_2)}{6}\\right).
```

An offset ``d`` along the normal ``n=(\\cos α,\\sin α)`` adds the moment of the band,

```math
d\\int p\\,\\mathrm ds + \\frac{d^2}{2}\\int p\\,\\mathrm dα
+ \\frac{d^2}{2}\\,\\bigl[(p_y,-p_x)\\bigr] + \\frac{d^3}{3}\\,\\bigl[(\\sin α,-\\cos α)\\bigr],
```

and the moments of the segments from ``p_2`` to ``p_2+dn_2`` and from ``p_1+dn_1`` to
``p_1``. Square brackets denote the difference between the ends of the arc. The integrals are

```math
\\begin{aligned}
\\int p\\,\\mathrm ds &= cL_s + R(φ)\\bigl(a[G(\\sin θ)],\\; -b[H(\\cos θ)]\\bigr), \\\\
\\int p\\,\\mathrm dα &= c\\,Δα + R(φ)\\bigl(a^2b[J(\\sin θ)],\\; -ab^2[K(\\cos θ)]\\bigr),
\\end{aligned}
```

where ``L_s`` is the length of the arc of the ellipse, without its offset, and

```math
\\begin{aligned}
G'(u) &= \\sqrt{b^2+(a^2-b^2)u^2}, & H'(v) &= \\sqrt{a^2+(b^2-a^2)v^2}, \\\\
J'(u) &= \\frac{1}{b^2+(a^2-b^2)u^2}, & K'(v) &= \\frac{1}{a^2+(b^2-a^2)v^2}.
\\end{aligned}
```

These primitives are inverse hyperbolic and trigonometric functions that depend on the order
of the semi-axes, and polynomials for equal axes.
"""
function moment end

function moment(curve::Segment, o)
    P, Q = curve.p - o, curve.q - o
    return (P + Q) * imag(conj(P) * Q) / 6
end

function moment(curve::Arc, o)
    P, Q = reim(curve(0) - o), reim(curve(1) - o)
    X, Y = reim(curve.at(0) - o)
    cross = P[1] * Q[2] - P[2] * Q[1]
    θ₁, θ₂ = curve.at.φ, curve.at.φ + curve.span
    ρ = curve.r
    A = ρ^2 * (curve.span - sin(curve.span)) / 2
    x = ((P[1] + Q[1]) * cross / 6 + X * A +
         ρ^3 * (sin(θ₂) - sin(θ₁)) / 3 -
         ρ^2 * sin(curve.span) * (P[1] + Q[1] - 2X) / 6)
    y = ((P[2] + Q[2]) * cross / 6 + Y * A +
         ρ^3 * (cos(θ₁) - cos(θ₂)) / 3 -
         ρ^2 * sin(curve.span) * (P[2] + Q[2] - 2Y) / 6)
    return complex(x, y)
end

function moment(curve::EllipticArc{T}, o) where {T}
    θ₁, θ₂ = curve.φ0, curve.φ0 + curve.span
    P = reim(curve.at(complex(curve.a * cos(θ₁), curve.b * sin(θ₁))) - o)
    Q = reim(curve.at(complex(curve.a * cos(θ₂), curve.b * sin(θ₂))) - o)
    X, Y = reim(curve.at(0) - o)
    cross = P[1] * Q[2] - P[2] * Q[1]
    A = curve.a * curve.b * (curve.span - sin(curve.span)) / 2
    u = (sin(θ₂) - sin(θ₁)) / 3 -
        sin(curve.span) * (cos(θ₁) + cos(θ₂)) / 6
    v = (cos(θ₁) - cos(θ₂)) / 3 -
        sin(curve.span) * (sin(θ₁) + sin(θ₂)) / 6
    c, s = cos(curve.at.φ), sin(curve.at.φ)
    x = ((P[1] + Q[1]) * cross / 6 + X * A +
         curve.a * curve.b * (curve.a * c * u - curve.b * s * v))
    y = ((P[2] + Q[2]) * cross / 6 + Y * A +
         curve.a * curve.b * (curve.a * s * u + curve.b * c * v))
    a, b, d = curve.a, curve.b, curve.offset
    Δα = sign(curve.span) * 2T(π) * turn(curve)
    integrals = map((θ₁, θ₂)) do θ
        ξ, η = sin(θ), cos(θ)
        if nominal(a) > nominal(b)
            e = sqrt(a^2 - b^2)
            G = (ξ * hypot(b, e * ξ) + b^2 / e * asinh(e * ξ / b)) / 2
            H = (η * sqrt(a^2 - e^2 * η^2) + a^2 / e * asin(e * η / a)) / 2
            J = atan(e * ξ / b) / (b * e)
            K = atanh(e * η / a) / (a * e)
        elseif nominal(a) < nominal(b)
            e = sqrt(b^2 - a^2)
            G = (ξ * sqrt(b^2 - e^2 * ξ^2) + b^2 / e * asin(e * ξ / b)) / 2
            H = (η * hypot(a, e * η) + a^2 / e * asinh(e * η / a)) / 2
            J = atanh(e * ξ / b) / (b * e)
            K = atan(e * η / a) / (a * e)
        else
            G, H, J, K = b * ξ, a * η, ξ / b^2, η / a^2
        end
        (a * G, -b * H, a^2 * b * J, -a * b^2 * K)
    end
    I = last(integrals) .- first(integrals)
    x += (d * (X * sign(curve.span) * perimeter(curve) + c * I[1] -
               s * I[2]) +
          d^2 / 2 * (-X * Δα + c * I[3] - s * I[4]) +
          d^2 / 2 * (Q[2] - P[2]))
    y += (d * (Y * sign(curve.span) * perimeter(curve) + s * I[1] +
               c * I[2]) +
          d^2 / 2 * (-Y * Δα + s * I[3] + c * I[4]) -
          d^2 / 2 * (Q[1] - P[1]))
    n₁ = ((b * cos(θ₁) * c - a * sin(θ₁) * s),
        (b * cos(θ₁) * s + a * sin(θ₁) * c)) ./
         hypot(b * cos(θ₁), a * sin(θ₁))
    n₂ = ((b * cos(θ₂) * c - a * sin(θ₂) * s),
        (b * cos(θ₂) * s + a * sin(θ₂) * c)) ./
         hypot(b * cos(θ₂), a * sin(θ₂))
    x += d^3 / 3 * (n₂[2] - n₁[2])
    y -= d^3 / 3 * (n₂[1] - n₁[1])
    for (U, V) in ((Q, Q .+ d .* n₂), (P .+ d .* n₁, P))
        cross = U[1] * V[2] - U[2] * V[1]
        x += (U[1] + V[1]) * cross / 6
        y += (U[2] + V[2]) * cross / 6
    end
    return complex(x, y)
end

function moment(path::AbstractVector{<:Curve})
    o = first(path)(0)
    return sum(curve -> moment(curve, o), path) + o * area(path)
end

"""
    centroid(contour)

Return the centroid `(x, y)` of the region that `contour` bounds \\[m\\],
``\\mathbf c = \\mathbf M/A``. The first moment of area ``\\mathbf M`` is the sum of those of
its paths, by `moment`, and ``A`` is its area.
"""
function centroid end

function centroid(contour::Contour{T}) where {T}
    M = zero(Complex{T})
    for path in contour.paths
        M += moment(path)
    end
    return M / area(contour)
end

"""
    perimeter(contour)

Return the length of every curve of `contour` \\[m\\], the sum of ``|Q-P|``
over its segments and of ``ρ|θ_2-θ_1|`` over its arcs. For an elliptic arc, QuadGK
integrates ``√(a²sin²θ+b²cos²θ)`` over its parametric interval, the incomplete elliptic
integral of the second kind. With a normal offset ``d``, the signed length ``L`` becomes
``L+dΔα``, where ``Δα`` \\[rad\\] is the angle by which its normal turns, ``2π`` times its
[`turn`](@ref).

    perimeter(curve)

Return the length of `curve` \\[m\\].
"""
function perimeter end

function perimeter(contour::Contour{T}) where {T}
    result = zero(T)
    for path in contour.paths, curve in path

        result += perimeter(curve)
    end
    return result
end

perimeter(segment::Segment) = abs(segment.q - segment.p)
perimeter(arc::Arc) = abs(arc.span) * arc.r
# The length on the parameter u ∈ (0, 1): the limits are numbers, and the variations of the
# arc ride in the integrand. QuadGK computes its nodes in the type of the limits. The order is
# the default of QuadGK, 7, in Float64 and grows with the precision. At 256 bits, order 7 takes
# 400 times as many points as order 34.
function perimeter(arc::EllipticArc{T}) where {T}
    a, b, θ, Δ = arc.a, arc.b, arc.φ0, arc.span
    R = typeof(nominal(one(T)))
    L = Δ *
        first(quadgk(u -> hypot(a * sin(θ + Δ * u), b * cos(θ + Δ * u)), zero(R), one(R);
        rtol = eps(R)^(3 / 4), order = cld(7precision(R), precision(Float64)),
        norm = x -> abs(nominal(x))))
    return abs(L + arc.offset * (normal(arc, θ + Δ) - normal(arc, θ)))
end

"""
    support(contour, φ)

Return the support function ``\\max(x\\cos φ+y\\sin φ)`` \\[m\\] of the region that
`contour` bounds, in the direction `φ` \\[rad\\]: the largest `support` of the curves of its
first path along `φ`. Holes do not change it. With a normal offset ``d``, the elliptic arc's
interior directional maximum is increased by ``d``. At its ends, the points are ``p+dn``.
"""
function support end

function support(contour::Contour, φ::Real)
    return maximum(curve -> support(curve, φ), first(contour.paths))
end

"""
    distance(curve, m)
    distance(contour, m)

Return the distance \\[m\\] of the point `m` from the nearest point of `curve`, the near
point of its `apsides` about `m`. For an arc of center ``c`` and radius ``ρ``, it is
``\\lvert |c-m|-ρ \\rvert`` when the direction from ``c`` toward `m` falls within the arc,
else that of its nearer end. About its center, every point of the arc lies at the radius.
For the region that `contour` bounds, it is the radius of the largest circle about `m` that
does not overlap the region: zero when `m` lies in the region, by `in`, else the least
distance of the curves of its paths. Without `m`, the point is the origin.
"""
function distance end

function distance(curve::Curve, m::Complex = zero(Complex{eltype(curve)}))
    return distance(curve(apsides(curve, m).near) - m)
end

function distance(curve::Arc, m::Complex = zero(Complex{eltype(curve)}))
    t, d = apsides(curve, m).near, distance(curve.at(0) - m)
    # Inside the span, the near point lies on the line from the center toward m.
    (iszero(nominal(d)) || 0 < nominal(t) < 1) && return abs(d - curve.r)
    return distance(curve(t) - m)
end

function distance(contour::Contour{T}, m::Complex = zero(Complex{T})) where {T}
    m ∈ contour && return zero(T)
    d = T(Inf)
    for path in contour.paths, curve in path

        d = min(d, distance(curve, m))
    end
    return d
end

"""
    far(curve, m)
    far(contour, m)

Return the distance \\[m\\] of the point `m` from the farthest point of `curve`, the far
point of its `apsides` about `m`. For an arc of center ``c`` and radius ``ρ``, it is
``|c-m|+ρ`` when the direction from `m` through ``c`` falls within the arc, else that of its
farther end. About its center, every point of the arc lies at the radius. For the region
that `contour` bounds, it is the radius of the smallest circle about `m` that contains the
region: the greatest of the curves of its first path. Holes do not change it. Without `m`,
the point is the origin.
"""
function far end

function far(curve::Curve, m::Complex = zero(Complex{eltype(curve)}))
    return distance(curve(apsides(curve, m).far) - m)
end

function far(curve::Arc, m::Complex = zero(Complex{eltype(curve)}))
    t, d = apsides(curve, m).far, distance(curve.at(0) - m)
    # Inside the span, the far point lies on the line from m through the center.
    (iszero(nominal(d)) || 0 < nominal(t) < 1) && return d + curve.r
    return distance(curve(t) - m)
end

function far(contour::Contour{T}, m::Complex = zero(Complex{T})) where {T}
    # A loop, where `maximum(far, first(contour.paths))` under the `maximum` of a caller
    # over shapes meets Julia's limit on nested calls of one method: `far` is then compiled
    # for an arc of unknown floating type.
    outer = first(contour.paths)
    r = far(first(outer), m)
    for curve in outer
        r = max(r, far(curve, m))
    end
    return r
end

"""
$(TYPEDSIGNATURES)

Evaluate the segment at `t` \\[dimensionless\\] in `[0, 1]`:

```math
\\boldsymbol{p}(t) = \\boldsymbol{a} + t(\\boldsymbol{b} - \\boldsymbol{a}),
```

where ``\\boldsymbol{a}`` and ``\\boldsymbol{b}`` are its endpoint coordinates \\[m\\].
Return coordinates in \\[m\\].
"""
function (segment::Segment)(t::Real)
    return segment.p + t * (segment.q - segment.p)
end

"""
$(TYPEDSIGNATURES)

Evaluate the arc at `t` \\[dimensionless\\] in `[0, 1]`:

```math
\\boldsymbol{p}(t) = \\mathrm{at}\\bigl(r\\cos(t\\,\\mathrm{span}),
    r\\sin(t\\,\\mathrm{span})\\bigr),
```

where ``r`` is its radius \\[m\\], ``\\mathrm{span}`` its signed angular span \\[rad\\], and
``\\mathrm{at}`` is the rotation by the initial direction \\[rad\\] and the translation by
the center coordinates \\[m\\]. Return coordinates in \\[m\\].
"""
function (arc::Arc)(t::Real)
    return complex(arc.at.x, arc.at.y) + arc.r * cis(arc.at.φ + t * arc.span)
end

"""
    curve(s, t)

Return the piece of `curve` from its parameter `s` to its parameter `t`, as a curve of its
own kind: ``\\mathrm{piece}(τ)=\\mathrm{curve}(s+τ(t-s))``. A segment runs from the point at
`s` to the point at `t`. An arc and an elliptic arc start at the angle of `s` and take the
fraction ``t-s`` of the span. A piece past the end of an arc of a full turn has `t` above 1.
"""
function (segment::Segment)(s::Real, t::Real)
    Segment{promote_type(eltype(segment), typeof(s), typeof(t))}(segment(s), segment(t))
end
function (arc::Arc)(s::Real, t::Real)
    T = promote_type(eltype(arc), typeof(s), typeof(t))
    return Arc{T}(Placement{T}(arc.at.x, arc.at.y, arc.at.φ + s * arc.span), arc.r,
        (t - s) * arc.span)
end
function (arc::EllipticArc)(s::Real, t::Real)
    T = promote_type(eltype(arc), typeof(s), typeof(t))
    return EllipticArc{T}(convert(Placement{T}, arc.at), convert(T, arc.a),
        convert(T, arc.b), convert(T, arc.φ0 + s * arc.span), convert(T, (t - s) *
                                                                         arc.span),
        convert(T, arc.offset))
end
