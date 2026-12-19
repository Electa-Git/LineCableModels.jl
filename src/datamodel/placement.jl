"""
$(TYPEDEF)

Supertype of the patterns at whose placements the copies of a [`Repeat`](@ref) lie. A
pattern is resolved against the outline inside its members, and [`placements`](@ref) returns
the placement of each member and the cross-section that the members share. The parameter `T`
is the number type of the pattern. A pattern in another number type than its members also
has a method of `map`, which converts its numbers.
"""
abstract type AbstractLayoutPattern{T <: Real} end

"""
$(TYPEDEF)

Place `n` members evenly on a circle about the center of the enclosing part. The circle has
a declared radius, or it lies at an [`Offset`](@ref) from the outline of the part inside the
members, against which the pattern is resolved with its members. With the offset ``t``, the
radius is

```math
R = S + t + \\delta,
```

where ``S`` is the [`far`](@ref) distance of that outline \\[m\\], and ``\\delta`` is the
radial half extent of a member: the radius of a circle, or half the height of a rectangle
\\[m\\].

$(TYPEDFIELDS)
"""
struct CircularPattern{T <: Real, R <: Union{T, Offset{T}}} <: AbstractLayoutPattern{T}
    "Number of members \\[dimensionless\\]."
    n::Int
    """
    Radius of the circle through the member centers \\[m\\], or the offset of the members from
    the outline of the part inside them.
    """
    r::R
    "Angle of the first member \\[rad\\]."
    start_angle::T
    "Counterclockwise angular span of the members \\[rad\\]."
    span::T
    "Clearance between adjacent members, as a fraction of their width \\[dimensionless\\]."
    gap_frac::T
    function CircularPattern{T}(n::Int, r::R, start_angle::T, span::T,
            gap_frac::T) where {T <: Real, R <: Union{T, Offset{T}}}
        # The full turn of Float64, such as the default, is the full turn of `T`, with the
        # derivatives of `span`.
        if nominal(span) == 2π
            span = 2T(π) + (span - nominal(span))
        end
        return validate(new{T, R}(n, r, start_angle, span, gap_frac))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the circular pattern of `n` members on the circle of radius `r` \\[m\\], or with
the members at the [`Offset`](@ref) `r` from the outline of the part inside them. The
keywords are the fields of [`CircularPattern`](@ref): by default, the first member lies at
angle zero and the members fill the full circle without clearance. A `span` of ``2π`` in
`Float64` is the full turn ``2π`` in the number type of the pattern.

# Errors

- Throws `DomainError` when `n` is not positive, when a radius `r` is negative or not finite,
  when `span` is outside (0, 2π\\], or when `start_angle` or `gap_frac` is not finite or `gap_frac` is
  negative.
"""
function CircularPattern(
        n::Integer; r::Union{Real, Offset}, start_angle::Real = 0, span::Real = 2π,
        gap_frac::Real = 0)
    return CircularPattern(n, r, start_angle, span, gap_frac)
end

# The radius, the angles and the clearance take one type, promoted with Float64.
function CircularPattern(n::Integer, r::Real, start_angle::Real, span::Real, gap_frac::Real)
    values = promote(r, start_angle, span, gap_frac)
    T = promote_type(Float64, eltype(values))
    return CircularPattern{T}(Int(n), convert.(T, values)...)
end

function CircularPattern(n::Integer, r::Offset{S}, start_angle::Real, span::Real,
        gap_frac::Real) where {S <: Real}
    values = promote(start_angle, span, gap_frac)
    T = promote_type(Float64, S, eltype(values))
    return CircularPattern{T}(Int(n), map(x -> convert(T, x), r), convert.(T, values)...)
end

function validate(pattern::CircularPattern{T}) where {T}
    pattern.n > 0 || throw(DomainError(pattern.n, "CircularPattern.n must be positive"))
    validate(pattern.r, pattern)
    isfinite(pattern.start_angle) ||
        throw(DomainError(pattern.start_angle, "CircularPattern.start_angle must be finite"))
    zero(pattern.span) < pattern.span <= 2T(π) ||
        throw(DomainError(pattern.span, "CircularPattern.span must lie in (0, 2π]"))
    isfinite(pattern.gap_frac) && pattern.gap_frac >= zero(pattern.gap_frac) ||
        throw(DomainError(
            pattern.gap_frac, "CircularPattern.gap_frac must be nonnegative and finite"))
    return pattern
end

# A declared radius must be nonnegative and finite, as the constructor of an offset
# requires.
function validate(r::Real, ::CircularPattern)
    isfinite(r) && r >= zero(r) ||
        throw(DomainError(r, "CircularPattern.r must be nonnegative and finite"))
    return r
end

validate(offset::Offset, ::CircularPattern) = offset

# Round wires on a circle keep the requested clearance along the chord between neighbors.
function validate(pattern::CircularPattern{T, T}, circle::Circular) where {T}
    pattern.n == 1 && return pattern
    intervals = abs(nominal(pattern.span) - 2π) <= tolerance(2π) ? pattern.n :
                pattern.n - 1
    chord = 2pattern.r * sin(pattern.span / intervals / 2)
    required = 2circle.r * (1 + pattern.gap_frac)
    chord + tolerance(chord) >= required || throw(DomainError(pattern.n,
        "$(pattern.n) wires of radius $(circle.r) m do not fit on a circle of radius " *
        "$(pattern.r) m with clearance fraction $(pattern.gap_frac)"))
    return pattern
end

# Rectangular strands on a circle fit along its arc, with the requested clearance.
function validate(pattern::CircularPattern{T, T}, rectangle::Rectangular) where {T}
    occupied = pattern.n * rectangle.w * (1 + pattern.gap_frac)
    available = pattern.r * pattern.span
    occupied <= available + tolerance(available) || throw(DomainError(pattern.n,
        "$(pattern.n) strands of width $(rectangle.w) m do not fit along a circle of " *
        "radius $(pattern.r) m and span $(pattern.span) rad"))
    return pattern
end

# A pattern of radius zero turns copies of a sector about their common center, one in each step.
function validate(pattern::CircularPattern{T, T}, sector::SectorShaped) where {T}
    iszero(pattern.r) || throw(DomainError(pattern.r,
        "a sector is laid about the center it is declared about: CircularPattern.r must " *
        "be zero"))
    step = pattern.span / pattern.n
    sector.span <= step + tolerance(step) || throw(DomainError(pattern.n,
        "$(pattern.n) sectors of span $(sector.span) rad do not fit in a span of " *
        "$(pattern.span) rad"))
    return pattern
end

# A circular pattern with a declared radius keeps it in any context.
function resolve(::Union{EmptyBoundary, AbstractShape}, pattern::CircularPattern{T, T},
        ::AbstractShape) where {T}
    return pattern
end

# A course of wires with no part inside it lies about the center of the cable. One wire lies
# on the center, and more wires touch each other at the clearance of the pattern.
function resolve(::EmptyBoundary, pattern::CircularPattern{T, Offset{T}},
        circle::Circular) where {T}
    intervals = abs(nominal(pattern.span) - 2π) <= tolerance(2π) ? pattern.n :
                pattern.n - 1
    r = pattern.n == 1 ? zero(T) :
        circle.r * (1 + pattern.gap_frac) / sin(pattern.span / intervals / 2)
    return CircularPattern(
        pattern.n; r, start_angle = pattern.start_angle, span = pattern.span,
        gap_frac = pattern.gap_frac)
end

# A circular pattern bends a rectangular strand around the part inside it.
function resolve(::EmptyBoundary, pattern::CircularPattern{T, Offset{T}},
        rectangle::Rectangular) where {T}
    throw(DomainError(rectangle.h,
        "a rectangular strand bends around the part inside its course; " *
        "declare that part, such as a central wire, before the rectangular strands"))
end

# The members' centers lie at the far distance of the outline plus the clearance and the
# member's radial half extent. That radius is the far distance of the parallel of the
# outline at that distance.
function resolve(outline::AbstractShape, pattern::CircularPattern{T, Offset{T}},
        circle::Circular) where {T}
    return CircularPattern(
        pattern.n; r = far(outline) + pattern.r.t + circle.r,
        start_angle = pattern.start_angle, span = pattern.span, gap_frac = pattern.gap_frac)
end

function resolve(outline::AbstractShape, pattern::CircularPattern{T, Offset{T}},
        rectangle::Rectangular) where {T}
    return CircularPattern(
        pattern.n; r = far(outline) + pattern.r.t + rectangle.h / 2,
        start_angle = pattern.start_angle, span = pattern.span, gap_frac = pattern.gap_frac)
end

"""
    placements(pattern, member)

Return the course of the copies of `member` in `pattern`, as `(placements, shape)`: the
placement of each member in the frame of the enclosing part, and the cross-section that the
members share. In a circular pattern of radius ``R``, first angle ``\\phi_0`` and span
``\\Delta\\phi``, member ``k = 0, \\ldots, n - 1`` is placed at the angle
``\\phi_k = \\phi_0 + k \\delta``.

A circle is placed unchanged, centered at ``(R \\cos\\phi_k, R \\sin\\phi_k)``, with the
step ``\\delta = \\Delta\\phi / n`` for a full turn, ``\\delta = \\Delta\\phi / (n - 1)`` for a
partial span, and ``\\delta = 0`` for one member. A rectangle of width ``w`` and height ``h``
becomes a [`SectorShaped`](@ref) of the same area about the center of the part, rotated by
``\\phi_k``, with ``\\delta = \\Delta\\phi / n`` and

```math
r_i = \\max\\left(0, R - \\frac{h}{2}\\right), \\qquad r_o = r_i + h, \\qquad
\\Delta\\phi_\\mathrm{sector} = \\frac{2 w h}{r_o^2 - r_i^2}.
```

The pattern of a [`SectorShaped`](@ref) has the radius ``R = 0``. Member ``k`` is the sector
turned by ``\\phi_k`` about the center of the part, with ``\\delta = \\Delta\\phi / n``.

Radii, widths and heights are in \\[m\\], and angles in \\[rad\\].

In a [`LinearPattern`](@ref), a circle is placed unchanged at each of its points.

# Errors

- Throws `DomainError` when the members do not fit on the pattern with its clearance.
- Throws `DomainError` when a pattern of sectors has a radius other than zero.
"""
function placements end

function placements(pattern::CircularPattern{T, T}, circle::Circular) where {T}
    validate(pattern, circle)
    step = pattern.n == 1 ? zero(pattern.span) :
           abs(nominal(pattern.span) - 2π) <= tolerance(2π) ?
           pattern.span / pattern.n :
           pattern.span / (pattern.n - 1)
    members = [Placement(pattern.r * cos(pattern.start_angle + k * step),
                   pattern.r * sin(pattern.start_angle + k * step), pattern.start_angle +
                                                                    k * step)
               for k in 0:(pattern.n - 1)]
    return (placements = members, shape = circle)
end

function placements(pattern::CircularPattern{T, T}, rectangle::Rectangular) where {T}
    validate(pattern, rectangle)
    inner = max(zero(pattern.r), pattern.r - rectangle.h / 2)
    outer = inner + rectangle.h
    span = 2area(rectangle) / (outer^2 - inner^2)
    step = pattern.n == 1 ? zero(pattern.span) : pattern.span / pattern.n
    members = [Placement(zero(span), zero(span), pattern.start_angle + k * step)
               for k in 0:(pattern.n - 1)]
    return (placements = members,
        shape = SectorShaped(
            inner, outer, span, zero(span), zero(span), Placement(zero(span), zero(span))))
end

function placements(pattern::CircularPattern{T, T}, sector::SectorShaped) where {T}
    validate(pattern, sector)
    step = pattern.span / pattern.n
    members = [Placement(zero(step), zero(step), pattern.start_angle + k * step)
               for k in 0:(pattern.n - 1)]
    return (placements = members, shape = sector)
end

"""
$(TYPEDEF)

Place `n` members on a line in the direction `φ`, centered on the center of the part that
contains them. The distance between the centers of neighbors is `pitch`. Member
``k = 0, \\ldots, n - 1`` lies at

```math
\\mathbf p_k = \\left(k - \\frac{n - 1}{2}\\right) p \\, (\\cos\\phi, \\sin\\phi),
```

where ``p`` is the pitch \\[m\\] and ``\\phi`` the direction \\[rad\\]. The members have the
rotation of the part that contains them.

$(TYPEDFIELDS)
"""
struct LinearPattern{T <: Real} <: AbstractLayoutPattern{T}
    "Number of members \\[dimensionless\\]."
    n::Int
    "Distance between the centers of neighbors \\[m\\]."
    pitch::T
    "Direction of the line, from the first member to the last \\[rad\\]."
    φ::T
    function LinearPattern{T}(n::Int, pitch::T, φ::T) where {T <: Real}
        return validate(new{T}(n, pitch, φ))
    end
end

"""
$(TYPEDSIGNATURES)

Construct a linear pattern of `n` members at the distance `pitch` \\[m\\] between the centers
of neighbors, in the direction `φ` \\[rad\\]. Its number type is the promotion of the types of
`pitch`, `φ` and `Float64`.

# Errors

- Throws `DomainError` when `n` is not positive, `pitch` is not positive and finite, or `φ` is
  not finite.
"""
function LinearPattern(n::Integer, pitch::Real, φ::Real = 0)
    values = promote(pitch, φ)
    T = promote_type(Float64, eltype(values))
    return LinearPattern{T}(Int(n), convert.(T, values)...)
end

function validate(pattern::LinearPattern)
    pattern.n > 0 || throw(DomainError(pattern.n, "LinearPattern.n must be positive"))
    isfinite(pattern.pitch) && pattern.pitch > zero(pattern.pitch) || throw(DomainError(
        pattern.pitch, "LinearPattern.pitch must be positive and finite"))
    isfinite(pattern.φ) || throw(DomainError(pattern.φ, "LinearPattern.φ must be finite"))
    return pattern
end

# Round members on a line keep their centers a diameter apart.
function validate(pattern::LinearPattern, circle::Circular)
    pattern.n == 1 && return pattern
    required = 2circle.r
    pattern.pitch + tolerance(required) >= required || throw(DomainError(pattern.pitch,
        "$(pattern.n) members of radius $(circle.r) m do not fit on a line at the pitch " *
        "$(pattern.pitch) m"))
    return pattern
end

# A linear pattern keeps its pitch and direction in any context.
function resolve(::Union{EmptyBoundary, AbstractShape}, pattern::LinearPattern,
        ::AbstractShape)
    return pattern
end

function placements(pattern::LinearPattern, circle::Circular)
    validate(pattern, circle)
    offsets = [(k - (pattern.n - 1) / 2) * pattern.pitch for k in 0:(pattern.n - 1)]
    members = [Placement(offset * cos(pattern.φ), offset * sin(pattern.φ))
               for offset in offsets]
    return (placements = members, shape = circle)
end

function Base.map(f, pattern::LinearPattern)
    return LinearPattern(pattern.n, f(pattern.pitch), f(pattern.φ))
end

"""
$(TYPEDEF)

Store the ratio of the lay length of a helix to the mean diameter of its course.

$(TYPEDFIELDS)
"""
struct LayRatio{T <: Real}
    "Lay length over the mean lay diameter \\[dimensionless\\]."
    q::T
    function LayRatio{T}(q::T) where {T <: Real}
        return validate(new{T}(q))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the lay ratio `q` \\[dimensionless\\].

# Errors

- Throws `DomainError` when `q` is not positive and finite.
"""
function LayRatio(q::Real)
    T = promote_type(Float64, typeof(q))
    return LayRatio{T}(convert(T, q))
end

function validate(lay::LayRatio)
    isfinite(lay.q) && lay.q > zero(lay.q) ||
        throw(DomainError(lay.q, "LayRatio.q must be positive and finite"))
    return lay
end

"""
$(TYPEDEF)

Store the lay length of a helix, which is the same at every radius.

$(TYPEDFIELDS)
"""
struct Pitch{T <: Real}
    "Lay length \\[m\\]."
    p::T
    function Pitch{T}(p::T) where {T <: Real}
        return validate(new{T}(p))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the lay length `p` \\[m\\].

# Errors

- Throws `DomainError` when `p` is not positive and finite.
"""
function Pitch(p::Real)
    T = promote_type(Float64, typeof(p))
    return Pitch{T}(convert(T, p))
end

function validate(lay::Pitch)
    isfinite(lay.p) && lay.p > zero(lay.p) ||
        throw(DomainError(lay.p, "Pitch.p must be positive and finite"))
    return lay
end

"""
$(TYPEDEF)

Store the angle between a helix and the axis of the cable, which is the same at every
radius.

$(TYPEDFIELDS)
"""
struct LayAngle{T <: Real}
    "Angle between the helix and the axis of the cable \\[rad\\]."
    β::T
    function LayAngle{T}(β::T) where {T <: Real}
        return validate(new{T}(β))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the lay angle `β` \\[rad\\].

# Errors

- Throws `DomainError` when `β` is outside (0, π/2).
"""
function LayAngle(β::Real)
    T = promote_type(Float64, typeof(β))
    return LayAngle{T}(convert(T, β))
end

function validate(lay::LayAngle)
    zero(lay.β) < lay.β < π / 2 ||
        throw(DomainError(lay.β, "LayAngle.β must lie in (0, π/2)"))
    return lay
end

"""
$(TYPEDEF)

Represent the helical path of the members of a course along the cable. Its lay is a
[`LayRatio`](@ref), a [`Pitch`](@ref) or a [`LayAngle`](@ref).

$(TYPEDFIELDS)
"""
struct Helix{L <: Union{LayRatio, Pitch, LayAngle}, T <: Real}
    "Lay of the helix."
    lay::L
    "Handedness of the lay, `1` or `-1` \\[dimensionless\\]."
    dir::Int
    "Angle at which the helix starts \\[rad\\]."
    start_angle::T
    function Helix{L, T}(lay::L, dir::Int,
            start_angle::T) where {L <: Union{LayRatio, Pitch, LayAngle}, T <: Real}
        return validate(new{L, T}(lay, dir, start_angle))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the helix of `lay`. The keywords are the fields of [`Helix`](@ref): by default, the
handedness is `1` and the helix starts at angle zero.

# Errors

- Throws `ArgumentError` when `dir` is not `1` or `-1`, and `DomainError` when `start_angle` is not
  finite.
"""
function Helix(lay::Union{LayRatio, Pitch, LayAngle}; dir::Integer = 1, start_angle::Real = 0)
    T = promote_type(Float64, typeof(start_angle))
    return Helix{typeof(lay), T}(lay, Int(dir), convert(T, start_angle))
end

function validate(helix::Helix)
    helix.dir in (-1, 1) || throw(ArgumentError("Helix.dir must be 1 or -1"))
    isfinite(helix.start_angle) ||
        throw(DomainError(helix.start_angle, "Helix.start_angle must be finite"))
    return helix
end

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of `helix` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\sqrt{1 + \\left(\\frac{\\pi}{q}\\right)^2},
```

where ``q`` is the lay ratio. A path at zero radius lies straight along the axis, with ratio 1.
"""
function overlength(helix::Helix{<:LayRatio}, radius::Real)
    factor = sqrt(1 + (π / helix.lay.q)^2)
    return iszero(radius) ? one(factor) : factor
end

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of `helix` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\sqrt{1 + \\left(\\frac{2 \\pi r}{p}\\right)^2},
```

where ``p`` is the lay length \\[m\\] and ``r`` the radius \\[m\\].
"""
overlength(helix::Helix{<:Pitch}, radius::Real) = sqrt(1 + (2radius * π / helix.lay.p)^2)

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of `helix` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\frac{1}{\\cos\\beta},
```

where ``\\beta`` is the lay angle \\[rad\\]. A path at zero radius lies straight along the
axis, with ratio 1.
"""
function overlength(helix::Helix{<:LayAngle}, radius::Real)
    factor = inv(cos(helix.lay.β))
    return iszero(radius) ? one(factor) : factor
end

"""
$(TYPEDSIGNATURES)

Return the lay length of `helix` at the lay radius `radius` \\[m\\]:

```math
p = 2 q r,
```

where ``q`` is the lay ratio \\[dimensionless\\] and ``r`` the radius \\[m\\]. A path at
zero radius lies straight along the axis, with an infinite lay length.
"""
function pitch(helix::Helix{<:LayRatio}, radius::Real)
    p = 2helix.lay.q * radius
    return iszero(radius) ? oftype(p, Inf) : p
end

"""
$(TYPEDSIGNATURES)

Return the lay length of `helix` at the lay radius `radius` \\[m\\], which is its declared
lay length ``p`` \\[m\\]. A path at zero radius lies straight along the axis, with an
infinite lay length.
"""
function pitch(helix::Helix{<:Pitch}, radius::Real)
    p = helix.lay.p
    return iszero(radius) ? oftype(p, Inf) : p
end

"""
$(TYPEDSIGNATURES)

Return the lay length of `helix` at the lay radius `radius` \\[m\\]:

```math
p = \\frac{2 \\pi r}{\\tan\\beta},
```

where ``\\beta`` is the lay angle \\[rad\\] and ``r`` the radius \\[m\\]. A path at zero
radius lies straight along the axis, with an infinite lay length.
"""
function pitch(helix::Helix{<:LayAngle}, radius::Real)
    p = 2radius * π / tan(helix.lay.β)
    return iszero(radius) ? oftype(p, Inf) : p
end

function Base.map(f, pattern::CircularPattern{T, T}) where {T}
    return CircularPattern(
        pattern.n; r = f(pattern.r), start_angle = f(pattern.start_angle),
        span = f(pattern.span), gap_frac = f(pattern.gap_frac))
end
function Base.map(f, pattern::CircularPattern{T, Offset{T}}) where {T}
    return CircularPattern(
        pattern.n; r = map(f, pattern.r), start_angle = f(pattern.start_angle),
        span = f(pattern.span), gap_frac = f(pattern.gap_frac))
end
Base.map(f, lay::LayRatio) = LayRatio(f(lay.q))
Base.map(f, lay::Pitch) = Pitch(f(lay.p))
Base.map(f, lay::LayAngle) = LayAngle(f(lay.β))
function Base.map(f, helix::Helix)
    Helix(map(f, helix.lay); dir = helix.dir, start_angle = f(helix.start_angle))
end

# A lay broadcasts as one value, as a number does.
Base.broadcastable(lay::Union{LayRatio, Pitch, LayAngle}) = Ref(lay)

Base.eltype(::AbstractLayoutPattern{T}) where {T} = T
function Base.eltype(::Helix{
        <:Union{LayRatio{S}, Pitch{S}, LayAngle{S}}, T}) where {
        S <: Real, T <: Real}
    return promote_type(S, T)
end
