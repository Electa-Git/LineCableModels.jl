"""
$(TYPEDEF)

Store the ratio of the lay length of a helix to the mean diameter of its course.

$(TYPEDFIELDS)
"""
struct LayRatio{T <: Real}
    "Lay length over the mean lay diameter \\[dimensionless\\]."
    q::T
    function LayRatio{T}(q::T) where {T <: Real}
        return new{T}(q)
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
    lay = LayRatio{T}(convert(T, q))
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
        return new{T}(p)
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
    lay = Pitch{T}(convert(T, p))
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
        return new{T}(β)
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
    lay = LayAngle{T}(convert(T, β))
    zero(lay.β) < lay.β < π / 2 ||
        throw(DomainError(lay.β, "LayAngle.β must lie in (0, π/2)"))
    return lay
end

"""
$(TYPEDEF)

Supertype of the patterns at whose places `repeat` puts the copies of a shape or of a part.
[`placements`](@ref) returns the placement of each member and the cross-section that the
members share. The parameter `T` is the number type of the pattern. `map` converts the
numbers of any pattern whose type takes `T` as its first parameter.
"""
abstract type AbstractLayoutPattern{T <: Real} end

"""
$(TYPEDEF)

Place `n` members evenly on a circle of radius `r` about the origin of their frame.

$(TYPEDFIELDS)
"""
struct CircularPattern{T <: Real} <: AbstractLayoutPattern{T}
    "Number of members \\[dimensionless\\]."
    n::Int
    "Radius of the circle through the member centers \\[m\\]."
    r::T
    "Angle of the first member \\[rad\\]."
    start_angle::T
    "Counterclockwise angular span of the members \\[rad\\]."
    span::T
    "Clearance between adjacent members, as a fraction of their width \\[dimensionless\\]."
    gap_frac::T
    function CircularPattern{T}(n::Int, r::T, start_angle::T, span::T,
            gap_frac::T) where {T <: Real}
        # The full turn of Float64, such as the default, is the full turn of `T`, with the
        # derivatives of `span`.
        if nominal(span) == 2π
            span = 2T(π) + (span - nominal(span))
        end
        return new{T}(n, r, start_angle, span, gap_frac)
    end
end

"""
$(TYPEDSIGNATURES)

Construct the pattern of `n` members on the circle of radius `r` \\[m\\]. The keywords are
the fields of [`CircularPattern`](@ref): by default, the first member lies at the angle zero,
the members span the full turn and have no clearance.

# Errors

- Throws `DomainError` when `n` is not positive, when `r` is negative or not finite, when
  `start_angle` is not finite, when `span` lies outside ``(0, 2π]``, or when `gap_frac` is
  negative or not finite.
"""
function CircularPattern(
        n::Integer; r::Real, start_angle::Real = 0, span::Real = 2π, gap_frac::Real = 0)
    values = promote(r, start_angle, span, gap_frac)
    T = promote_type(Float64, eltype(values))
    pattern = CircularPattern{T}(Int(n), convert.(T, values)...)
    pattern.n > 0 || throw(DomainError(pattern.n, "CircularPattern.n must be positive"))
    isfinite(pattern.r) && pattern.r >= zero(pattern.r) ||
        throw(DomainError(pattern.r, "CircularPattern.r must be nonnegative and finite"))
    isfinite(pattern.start_angle) ||
        throw(DomainError(pattern.start_angle, "CircularPattern.start_angle must be finite"))
    zero(pattern.span) < pattern.span <= 2T(π) ||
        throw(DomainError(pattern.span, "CircularPattern.span must lie in (0, 2π]"))
    isfinite(pattern.gap_frac) && pattern.gap_frac >= zero(pattern.gap_frac) ||
        throw(DomainError(
            pattern.gap_frac, "CircularPattern.gap_frac must be nonnegative and finite"))
    return pattern
end

"""
$(TYPEDSIGNATURES)

Construct the pattern of `n` round wires `member` about the origin, with no part inside
them. One wire lies on the origin, and more wires touch each other at the clearance
`gap_frac`. The keywords are those of [`CircularPattern`](@ref).
"""
function CircularPattern(n::Integer, member::Circular; start_angle::Real = 0,
        span::Real = 2π, gap_frac::Real = 0)
    intervals = abs(nominal(span) - 2π) <= tolerance(2π) ? n : n - 1
    r = n == 1 ? zero(member.r) : member.r * (1 + gap_frac) / sin(span / intervals / 2)
    return CircularPattern(n; r, start_angle, span, gap_frac)
end

"""
$(TYPEDSIGNATURES)

Construct the pattern of `n` members `member` laid on the outline `inner`, at the clearance
`gap` \\[m\\] from it. The radius of the circle is

```math
R = S + t + \\delta,
```

where ``S`` is the [`far`](@ref) distance of `inner` \\[m\\], ``t`` is `gap`, and ``\\delta``
is the radial half extent of the member: the radius of a circle, or half the height of a
rectangle \\[m\\]. The other keywords are those of [`CircularPattern`](@ref).

# Errors

- Throws `DomainError` when `gap` is negative or not finite.
"""
function CircularPattern(n::Integer, inner::AbstractShape{T}, member::Circular;
        gap::Real = 0, start_angle::Real = 0, span::Real = 2π, gap_frac::Real = 0) where {T}
    isfinite(gap) && gap >= zero(gap) || throw(DomainError(
        gap, "the gap of a pattern from the outline inside it must be nonnegative and finite"))
    return CircularPattern(
        n; r = far(inner)::T + gap + member.r, start_angle, span, gap_frac)
end
function CircularPattern(n::Integer, inner::AbstractShape{T}, member::Rectangular;
        gap::Real = 0, start_angle::Real = 0, span::Real = 2π, gap_frac::Real = 0) where {T}
    isfinite(gap) && gap >= zero(gap) || throw(DomainError(
        gap, "the gap of a pattern from the outline inside it must be nonnegative and finite"))
    return CircularPattern(
        n; r = far(inner)::T + gap + member.h / 2, start_angle, span, gap_frac)
end

"""
$(TYPEDEF)

Error of wires, strands or strips that would overlap on the circle of their
[`CircularPattern`](@ref), such as the wires of an armor on a bedding that is too thin.

$(TYPEDFIELDS)
"""
struct OverlapError <: Exception
    "Number of members, their size and the circle, in words."
    msg::String
end

Base.showerror(io::IO, error::OverlapError) = print(io, "OverlapError: ", error.msg)

# Round wires on a circle keep the requested clearance along the chord between neighbors. The
# check leaves the lay out, because six equal wires around an equal wire overlap as helices.
function validate(pattern::CircularPattern{T}, circle::Circular) where {T}
    pattern.n == 1 && return pattern
    intervals = abs(nominal(pattern.span) - 2π) <= tolerance(2π) ? pattern.n :
                pattern.n - 1
    chord = 2pattern.r * sin(pattern.span / intervals / 2)
    required = 2circle.r * (1 + pattern.gap_frac)
    chord + tolerance(chord) >= required || throw(OverlapError(
        "$(pattern.n) wires of radius $(circle.r) m do not fit on a circle of radius " *
        "$(pattern.r) m with clearance fraction $(pattern.gap_frac)"))
    return pattern
end

# Rectangular strands on a circle fit along its arc, with the requested clearance.
function validate(pattern::CircularPattern{T}, rectangle::Rectangular) where {T}
    occupied = pattern.n * rectangle.w * (1 + pattern.gap_frac)
    available = pattern.r * pattern.span
    occupied <= available + tolerance(available) || throw(OverlapError(
        "$(pattern.n) strands of width $(rectangle.w) m do not fit along a circle of " *
        "radius $(pattern.r) m and span $(pattern.span) rad"))
    return pattern
end

# A pattern of radius zero turns copies of a sector about their common center, one in each step.
function validate(pattern::CircularPattern{T}, sector::SectorShaped) where {T}
    iszero(pattern.r) || throw(DomainError(pattern.r,
        "a sector is laid about the center it is declared about: CircularPattern.r must " *
        "be zero"))
    step = pattern.span / pattern.n
    sector.span <= step + tolerance(step) || throw(DomainError(pattern.n,
        "$(pattern.n) sectors of span $(sector.span) rad do not fit in a span of " *
        "$(pattern.span) rad"))
    return pattern
end

"""
    placements(pattern, member)

Return the placement of each copy of `member` in `pattern`, in the frame of the enclosing
part. In a circular pattern of radius ``R``, first angle ``\\phi_0`` and span
``\\Delta\\phi``, member ``k = 0, \\ldots, n - 1`` is placed at the angle
``\\phi_k = \\phi_0 + k \\delta``.

A circle is centered at ``(R \\cos\\phi_k, R \\sin\\phi_k)``, with the step
``\\delta = \\Delta\\phi / n`` for a full turn, ``\\delta = \\Delta\\phi / (n - 1)`` for a
partial span, and ``\\delta = 0`` for one member. A rectangle lies on the circle as the
sector into which `repeat` bends it, about the center of the part: its copy ``k`` is turned
by ``\\phi_k`` about that center, with ``\\delta = \\Delta\\phi / n``.

The pattern of a [`SectorShaped`](@ref) has the radius ``R = 0``. Member ``k`` is the sector
turned by ``\\phi_k`` about the center of the part, with ``\\delta = \\Delta\\phi / n``.

Radii, widths and heights are in \\[m\\], and angles in \\[rad\\].

In a [`LinearPattern`](@ref), a circle is placed at each of its points.

The placements are computed and not checked: `repeat` checks whether the members fit on the
pattern, by `validate`.
"""
function placements end

function placements(pattern::CircularPattern{T}, circle::Circular) where {T}
    step = pattern.n == 1 ? zero(pattern.span) :
           abs(nominal(pattern.span) - 2π) <= tolerance(2π) ?
           pattern.span / pattern.n :
           pattern.span / (pattern.n - 1)
    members = [Placement{T}(pattern.r * cos(pattern.start_angle + k * step),
                   pattern.r * sin(pattern.start_angle + k * step), pattern.start_angle +
                                                                    k * step)
               for k in 0:(pattern.n - 1)]
    return members
end

function placements(pattern::CircularPattern{T},
        ::Union{Rectangular, SectorShaped}) where {T}
    step = pattern.span / pattern.n
    return [Placement{T}(zero(step), zero(step), pattern.start_angle + k * step)
            for k in 0:(pattern.n - 1)]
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
        return new{T}(n, pitch, φ)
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
    pattern = LinearPattern{T}(Int(n), convert.(T, values)...)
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

function placements(pattern::LinearPattern{T}, circle::Circular) where {T}
    offsets = [(k - (pattern.n - 1) / 2) * pattern.pitch for k in 0:(pattern.n - 1)]
    return [Placement{T}(offset * cos(pattern.φ), offset * sin(pattern.φ), zero(T))
            for offset in offsets]
end

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of a helix of the lay `lay` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\sqrt{1 + \\left(\\frac{\\pi}{q}\\right)^2},
```

where ``q`` is the lay ratio. A path at zero radius lies straight along the axis, with ratio 1.
"""
function overlength(lay::LayRatio, radius::Real)
    factor = sqrt(1 + (π / lay.q)^2)
    return iszero(radius) ? one(factor) : factor
end

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of a helix of the lay `lay` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\sqrt{1 + \\left(\\frac{2 \\pi r}{p}\\right)^2},
```

where ``p`` is the lay length \\[m\\] and ``r`` the radius \\[m\\].
"""
function overlength(lay::Pitch, radius::Real)
    sqrt(1 + (2radius * π / lay.p)^2)
end

"""
$(TYPEDSIGNATURES)

Return the ratio of the length of a helix of the lay `lay` to the length of the cable, at the lay radius
`radius` \\[m\\]:

```math
\\frac{\\ell}{\\ell_0} = \\frac{1}{\\cos\\beta},
```

where ``\\beta`` is the lay angle \\[rad\\]. A path at zero radius lies straight along the
axis, with ratio 1.
"""
function overlength(lay::LayAngle, radius::Real)
    factor = inv(cos(lay.β))
    return iszero(radius) ? one(factor) : factor
end

"""
$(TYPEDSIGNATURES)

Return the lay length of a helix of the lay `lay` at the lay radius `radius` \\[m\\]:

```math
p = 2 q r,
```

where ``q`` is the lay ratio \\[dimensionless\\] and ``r`` the radius \\[m\\]. A path at
zero radius lies straight along the axis, with an infinite lay length.
"""
function pitch(lay::LayRatio, radius::Real)
    p = 2lay.q * radius
    return iszero(radius) ? oftype(p, Inf) : p
end

"""
$(TYPEDSIGNATURES)

Return the lay length of a helix of the lay `lay` at the lay radius `radius` \\[m\\], which is its declared
lay length ``p`` \\[m\\]. A path at zero radius lies straight along the axis, with an
infinite lay length.
"""
function pitch(lay::Pitch, radius::Real)
    p = lay.p
    return iszero(radius) ? oftype(p, Inf) : p
end

"""
$(TYPEDSIGNATURES)

Return the lay length of a helix of the lay `lay` at the lay radius `radius` \\[m\\]:

```math
p = \\frac{2 \\pi r}{\\tan\\beta},
```

where ``\\beta`` is the lay angle \\[rad\\] and ``r`` the radius \\[m\\]. A path at zero
radius lies straight along the axis, with an infinite lay length.
"""
function pitch(lay::LayAngle, radius::Real)
    p = 2radius * π / tan(lay.β)
    return iszero(radius) ? oftype(p, Inf) : p
end

# The lay of the helix of the other hand: its lay length and its angle change sign.
Base.:-(lay::LayRatio{T}) where {T} = LayRatio{T}(-lay.q)
Base.:-(lay::Pitch{T}) where {T} = Pitch{T}(-lay.p)
Base.:-(lay::LayAngle{T}) where {T} = LayAngle{T}(-lay.β)

# A lay broadcasts as one value, as a number does.
Base.broadcastable(lay::Union{LayRatio, Pitch, LayAngle}) = Ref(lay)

Base.eltype(::AbstractLayoutPattern{T}) where {T} = T
Base.eltype(::Union{LayRatio{T}, Pitch{T}, LayAngle{T}}) where {T} = T

"""
$(TYPEDSIGNATURES)

Return the copies of `shape` at the places of `pattern`, in their order, by
[`placements`](@ref).

# Errors

- Throws [`OverlapError`](@ref) when round wires do not fit on the circle of a [`CircularPattern`](@ref).
- Throws `DomainError` when the copies do not fit on another pattern, or when sectors do not fit in
  the span of theirs.
"""
function Base.repeat(shape::AbstractShape, pattern::AbstractLayoutPattern)
    T = promote_type(eltype(shape), eltype(pattern))
    member = map(Base.Fix1(convert, T), shape)
    course = validate(map(Base.Fix1(convert, T), pattern), member)
    return [resolve(at, member) for at in placements(course, member)]
end

"""
$(TYPEDSIGNATURES)

Return the copies of the strip `rectangle` on the circle of `pattern`, in their order. A
strip of width ``w`` and height ``h`` on a circle of radius ``R`` is bent into the
[`SectorShaped`](@ref) of its area about the center of the part, with

```math
r_i = \\max\\left(0, R - \\frac{h}{2}\\right), \\qquad r_o = r_i + h, \\qquad
\\Delta\\phi_\\mathrm{sector} = \\frac{2 w h}{r_o^2 - r_i^2}.
```

Lengths are in \\[m\\] and the span in \\[rad\\].

# Errors

- Throws [`OverlapError`](@ref) when the strips do not fit along the circle.
"""
function Base.repeat(rectangle::Rectangular, pattern::CircularPattern)
    T = promote_type(eltype(rectangle), eltype(pattern))
    strip = map(Base.Fix1(convert, T), rectangle)
    course = validate(map(Base.Fix1(convert, T), pattern), strip)
    inner = max(zero(T), course.r - strip.h / 2)
    outer = inner + strip.h
    sector = SectorShaped{T}(inner, outer, 2area(strip) / (outer^2 - inner^2), zero(T),
        zero(T), Placement{T}(zero(T), zero(T), zero(T)))
    return [resolve(at, sector) for at in placements(course, strip)]
end
