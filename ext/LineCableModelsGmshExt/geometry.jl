"""
$(TYPEDEF)

Store the shared points, curves, loops, and surfaces of a cable cross-section in the
caller's Gmsh session.

$(TYPEDFIELDS)
"""
struct Geometry{M <: FieldModel}
    "Model that supplies the regions, materials, placements, and point scale."
    model::M
    "Drawn points \\[m\\] and their Gmsh point tags."
    points::Dict{ComplexF64, Int}
    "Gmsh point tags and their registered coordinates \\[m\\]."
    positions::Dict{Int, ComplexF64}
    "Registered points \\[m\\], drawn or cut, in cells of side `model.scale` \\[m\\]."
    buckets::Dict{NTuple{2, Int}, Vector{ComplexF64}}
    "Sorted endpoint tags and their Gmsh line tags."
    lines::Dict{NTuple{2, Int}, Int}
    "Circle centers and radii \\[m\\], sorted endpoint tags, and Gmsh arc tags."
    arcs::Dict{Tuple{NTuple{3, Float64}, NTuple{2, Int}}, Int}
    "Ellipse centers and rotations \\[m, rad\\], semi-axes and normal offsets \\[m\\], sorted endpoint tags, and Gmsh tags of elliptic arcs and their offset splines."
    elliptic_arcs::Dict{Tuple{NTuple{6, Float64}, NTuple{2, Int}}, Int}
    "First and last point tags of each stored curve."
    ends::Dict{Int, NTuple{2, Int}}
    "CAD curve of each Gmsh curve: coordinates and radii \\[m\\], angles \\[rad\\]."
    curves::Dict{Int, Curve{Float64}}
    "Angles in \\[rad\\] for cuts on each circle, keyed by center and radius in \\[m\\]."
    breaks::Dict{NTuple{3, Float64}, Vector{Float64}}
    "Start angles and signed spans \\[rad\\] of the arcs cut on each circle, each with the size of its region \\[m\\], keyed by center and radius in \\[m\\]."
    spans::Dict{NTuple{3, Float64}, Vector{NTuple{3, Float64}}}
    "Points of contact \\[m\\], keyed by circle and angle \\[rad\\]."
    contacts::Dict{Tuple{NTuple{3, Float64}, Float64}, ComplexF64}
    "Length \\[m\\] of the chords at each contact with a cusp, keyed by its point \\[m\\]."
    cusps::Dict{ComplexF64, Float64}
    "Length \\[m\\] of each chord in which an arc ends, keyed by its Gmsh curve tag."
    chords::Dict{Int, Float64}
    "Counterclockwise and clockwise loop tags and oriented curves, keyed by unsigned tags."
    loops::Dict{Vector{Int}, @NamedTuple{loop::Int, curves::Vector{Int}}}
    "Plane surface tags of each region in system order."
    surfaces::Vector{Vector{Int}}
    "Four-sided patches of the boundary layers of the conductors, each with its outer and inner `curves`."
    patches::Vector{@NamedTuple{region::Int, surface::Int, curves::NTuple{2, Vector{Int}},
        spokes::NTuple{2, Int}, corners::NTuple{4, Int}}}
    "Outline loop and oriented curves of each cable, counterclockwise."
    outlines::Vector{@NamedTuple{loop::Int, curves::Vector{Int}}}
    "Clockwise curve lists of the holes in each medium's main face."
    holes::@NamedTuple{air::Vector{Vector{Int}}, earth::Vector{Vector{Int}}}
    """
    The measurement line of each terminal: its `vertices` after its start at infinite depth
    \\[m\\], in pairs, the point of the CAD at each, 0 where there is none, and its curves
    inside the cables, `along` it from their first point to their last and `against` it. A
    pair starts where the line enters a cable and ends where it leaves it, and the last pair
    ends on the metal of the terminal. Outside the cables the line is the vertical through
    the middle of the outline of the cable of the terminal. Inside them
    it is the shortest chain of curves of the CAD from the first point of each pair to the
    second, or to the metal of the terminal for the last. The field E + grad(p) has no
    tangential component on the outline of a terminal, where v and p have one coefficient
    each: the chain crosses a metal from any point of its outline to any other at no length.

    The vertical is cut where it meets the outlines of the cables, at their `stationary`
    pairs. Cuts nearer than the `tolerance` of the `far` distance of that outline are one
    cut, and a stretch between two cuts lies in a cable when its middle does. Inside its own
    cable the line ends at the point of the metal of the terminal nearest to where it
    enters, or there when that point is on the metal.
    """
    targets::Vector{@NamedTuple{vertices::Vector{ComplexF64}, points::Vector{Int},
        along::Vector{Int}, against::Vector{Int}}}
    "Segments per turn of the circle rule, for curves drawn through points \\[dimensionless\\]."
    segments::Int
end

"""
$(TYPEDSIGNATURES)

Construct empty geometric registries for `model`. Allocate an empty vector of plane surfaces
for each region. Set ``segments=segments(options.overrides.ConductorGeometryTolerance)``
for curves drawn through points.
"""
function Geometry(model::FieldModel, options::ComputationOptions{GmshBackend})
    return Geometry(model,
        Dict{ComplexF64, Int}(),
        Dict{Int, ComplexF64}(),
        Dict{NTuple{2, Int}, Vector{ComplexF64}}(),
        Dict{NTuple{2, Int}, Int}(),
        Dict{Tuple{NTuple{3, Float64}, NTuple{2, Int}}, Int}(),
        Dict{Tuple{NTuple{6, Float64}, NTuple{2, Int}}, Int}(),
        Dict{Int, NTuple{2, Int}}(),
        Dict{Int, Curve{Float64}}(),
        Dict{NTuple{3, Float64}, Vector{Float64}}(),
        Dict{NTuple{3, Float64}, Vector{NTuple{3, Float64}}}(),
        Dict{Tuple{NTuple{3, Float64}, Float64}, ComplexF64}(),
        Dict{ComplexF64, Float64}(),
        Dict{Int, Float64}(),
        Dict{Vector{Int}, @NamedTuple{loop::Int, curves::Vector{Int}}}(),
        [Int[] for _ in model.regions],
        @NamedTuple{region::Int, surface::Int, curves::NTuple{2, Vector{Int}},
            spokes::NTuple{2, Int}, corners::NTuple{4, Int}}[],
        @NamedTuple{loop::Int, curves::Vector{Int}}[],
        (air = Vector{Int}[], earth = Vector{Int}[]),
        @NamedTuple{vertices::Vector{ComplexF64}, points::Vector{Int},
            along::Vector{Int}, against::Vector{Int}}[],
        segments(options.overrides.ConductorGeometryTolerance))
end

"""
$(TYPEDSIGNATURES)

Return the defining `numbers`, converted to `Float64` and rounded to 15 significant digits.
Coordinates and radii are in \\[m\\].
"""
function key(numbers::Real...)
    return map(number -> round(Float64(number); sigdigits = 15), numbers)
end

"""
$(TYPEDSIGNATURES)

Return the drawn point within 64 machine spacings of `z` \\[m\\], or its
rounded coordinates. The spacing uses the largest absolute coordinate, with a minimum scale of 1 m.
"""
function key(geometry::Geometry, z::Complex)
    pair = complex(key(reim(z)...)...)
    haskey(geometry.points, pair) && return pair
    tolerance = 64eps(max(abs(Float64(real(z))), abs(Float64(imag(z))), 1.0))
    scale = geometry.model.scale
    for x in
        floor(Int, (real(pair) - tolerance) / scale):floor(Int, (real(pair) + tolerance) / scale),
        y in
        floor(Int, (imag(pair) - tolerance) / scale):floor(Int, (imag(pair) + tolerance) / scale)

        for stored in get(geometry.buckets, (x, y), ())
            haskey(geometry.points, stored) || continue
            abs(real(stored - pair)) <= tolerance &&
                abs(imag(stored - pair)) <= tolerance && return stored
        end
    end
    return pair
end

"""
$(TYPEDSIGNATURES)

Return `a` \\[rad\\] reduced to `[0, 2π)`, or the break of `circle` whose point is the same
point: within 64 machine spacings along the circle. The spacing uses the largest absolute
coordinate of the circle, with a minimum scale of 1 m. The circle's center and radius are in
\\[m\\].
"""
function key(geometry::Geometry, circle::Circular, a::Real)
    normalized = mod(Float64(a), 2π)
    isapprox(normalized, 2π; rtol = 0, atol = 128eps(Float64)) && (normalized = 0.0)
    (; x, y) = circle.at
    tolerance = 64eps(max(abs(Float64(x)), abs(Float64(y)), 1.0) + circle.r) / circle.r
    for stored in get(geometry.breaks, key(x, y, circle.r), Float64[])
        abs(rem2pi(stored - normalized, RoundNearest)) <= tolerance && return stored
    end
    return normalized
end

"""
$(TYPEDSIGNATURES)

Return the Gmsh point tag at `z` \\[m\\]. Reuse a drawn coordinate pair when it
matches. New points use `geometry.model.scale` \\[m\\] as their provisional mesh size.
"""
function point!(geometry::Geometry, z::Complex)
    pair = key(geometry, z)
    return get!(geometry.points, pair) do
        scale = geometry.model.scale
        cell = floor.(Int, reim(pair) ./ scale)
        stored = get!(Vector{ComplexF64}, geometry.buckets, cell)
        pair in stored || push!(stored, pair)
        tag = gmsh.model.geo.addPoint(reim(pair)..., 0.0, Float64(scale))
        geometry.positions[tag] = pair
        return tag
    end
end

"""
$(TYPEDSIGNATURES)

Draw `segment`, whose endpoints are in \\[m\\]. Split it at the registered coordinate pairs
on it: the points drawn before it, the ends of the segments cut before it and, in `build`,
the points of every circle. A cut end has the tag of the drawn point that it matches. Return
oriented line tags. Reuse each sorted endpoint pair.
"""
function draw(geometry::Geometry, segment::Segment)
    a, b = segment(0), segment(1)
    p, q = point!(geometry, a), point!(geometry, b)
    chord = b - a
    distance = abs(chord)
    tolerance = 64eps(max(abs.(reim(a))..., abs.(reim(b))..., 1.0))
    ordered = Tuple{Float64, Int}[(0.0, p), (1.0, q)]
    scale = geometry.model.scale
    x_bins = range(floor(Int, (min(real(a), real(b)) - tolerance) / scale),
        floor(Int, (max(real(a), real(b)) + tolerance) / scale))
    y_bins = range(floor(Int, (min(imag(a), imag(b)) - tolerance) / scale),
        floor(Int, (max(imag(a), imag(b)) + tolerance) / scale))
    bins = length(x_bins) <= length(geometry.buckets) ÷ length(y_bins) ?
           Iterators.product(x_bins, y_bins) : keys(geometry.buckets)
    for (x, y) in bins
        x in x_bins && y in y_bins || continue
        for z in get(geometry.buckets, (x, y), ())
            along, across = reim(conj(chord) * (z - a))
            t = along / distance^2
            tolerance / distance < t < 1 - tolerance / distance || continue
            abs(across) <= tolerance * distance || continue
            tag = point!(geometry, z)
            tag in (p, q) && continue
            any(entry -> last(entry) == tag, ordered) && continue
            push!(ordered, (t, tag))
        end
    end
    sort!(ordered)
    tags = Int[]
    for i in 1:(length(ordered) - 1)
        start_tag, stop_tag = ordered[i][2], ordered[i + 1][2]
        pair = minmax(start_tag, stop_tag)
        tag = get!(geometry.lines, pair) do
            native = gmsh.model.geo.addLine(pair...)
            geometry.ends[native] = pair
            geometry.curves[native] = Segment(geometry.positions[pair[1]],
                geometry.positions[pair[2]])
            return native
        end
        push!(tags, start_tag == geometry.ends[tag][1] ? tag : -tag)
    end
    return tags
end

"""
$(TYPEDSIGNATURES)

Draw `arc`, whose center and radius are in \\[m\\] and signed span in \\[rad\\], split at
its circle's breaks. Register its two ends, then draw. Create the center before the points
along the arc in its sense. Return oriented arc tags. The ends of an arc are the exact
registered contacts when present.

Two arcs that leave a tangent contact on the same side enclose a cusp, and an element has its
corner there between an edge on each arc. Edges that follow the arcs leave the contact along
their common tangent, and the corner has no opening. To open it, each arc ends at the contact in
a chord of the length `geometry.cusps` of the contact, at most an equal part of the piece
between two breaks. `geometry.chords` records its length and `geometry.curves` its arc.
"""
function draw(geometry::Geometry, arc::Arc)
    c, radius = ComplexF64(arc.at(0)), Float64(arc.r)
    circle = Circular(radius, Placement(c))
    first_break = cut!(geometry, circle, arc.at.φ)
    last_break = cut!(geometry, circle, arc.at.φ + arc.span)
    circle_key = key(reim(c)..., radius)
    sense = sign(Float64(arc.span))
    # Between equal breaks an arc has its whole span.
    distance = first_break == last_break ? abs(Float64(arc.span)) :
               mod(sense * (last_break - first_break), 2π)
    distances = [mod(sense * (a - first_break), 2π) for a in geometry.breaks[circle_key]]
    distances = push!(sort!(filter!(<(distance), distances)), distance)
    # Each piece between two breaks is a chord, an arc and a chord. A chord of the length 0
    # has equal ends and is not drawn.
    marks, lengths = Float64[0.0], Float64[]
    for (from, to) in zip(distances, Iterators.drop(distances, 1))
        cusps = map((from, to)) do d
            a = key(geometry, circle, first_break + sense * d)
            z = get(geometry.contacts, (circle_key, a), nothing)
            return get(geometry.cusps, z, 0.0)
        end
        part = radius * (to - from) / (count(>(0), cusps) + 1)
        start, stop = min.(cusps, part)
        append!(marks, (from + start / radius, to - stop / radius, to))
        append!(lengths, (start, 0.0, stop))
    end
    angles = first_break .+ sense .* marks
    center_tag = point!(geometry, c)
    point_tags = Int[]
    for a in angles
        cosine, sine = cos(a), sin(a)
        isapprox(cosine, 0; rtol = 0, atol = 128eps(Float64)) && (cosine = 0.0)
        isapprox(sine, 0; rtol = 0, atol = 128eps(Float64)) && (sine = 0.0)
        contact = get(geometry.contacts, (circle_key, key(geometry, circle, a)), nothing)
        z = isnothing(contact) ? c + radius * complex(cosine, sine) : contact
        push!(point_tags, point!(geometry, z))
    end
    tags = Int[]
    for i in 1:(length(point_tags) - 1)
        p, q = point_tags[i], point_tags[i + 1]
        p == q && continue
        tag = get!(geometry.arcs, (circle_key, minmax(p, q))) do
            chord = lengths[i] > 0
            native = chord ? gmsh.model.geo.addLine(p, q) :
                     gmsh.model.geo.addCircleArc(p, center_tag, q)
            chord && (geometry.chords[native] = lengths[i])
            geometry.ends[native] = (p, q)
            geometry.curves[native] = Arc(Placement(c, angles[i]), radius, angles[i + 1] -
                                                                           angles[i])
            return native
        end
        push!(tags, (p, q) == geometry.ends[tag] ? tag : -tag)
    end
    return tags
end

"""
$(TYPEDSIGNATURES)

Register the corners of `path` in path order, draw its curves, and return its Gmsh loop
and oriented curves. Coordinates are in \\[m\\] and angles in \\[rad\\]. Reuse the
loop with the same oriented curve tags.
"""
function draw(geometry::Geometry, path::AbstractVector{<:Curve})
    corners = [curve(0)
               for (previous, curve) in zip(circshift(path, 1), path)
               if previous isa Segment || curve isa Segment]
    for z in corners
        point!(geometry, z)
    end
    tags = reduce(vcat, [draw(geometry, curve) for curve in path]; init = Int[])
    return get!(geometry.loops, sort(tags)) do
        return (loop = gmsh.model.geo.addCurveLoop(tags), curves = tags)
    end
end

"""
$(TYPEDSIGNATURES)

Register the break `a` \\[rad\\] on `circle`, whose center and radius are in \\[m\\].
Return its angle \\[rad\\], or that of the break at the same point.
"""
function cut!(geometry::Geometry, circle::Circular, a::Real)
    circle_key = key(circle.at.x, circle.at.y, circle.r)
    angles = get!(Vector{Float64}, geometry.breaks, circle_key)
    stored = key(geometry, circle, a)
    stored in angles || push!(angles, stored)
    return stored
end

"""
$(TYPEDSIGNATURES)

Register `a` \\[rad\\] on `circle` as the contact `z` \\[m\\]. Return the point of the contact,
which is that of the first one recorded at the matched break.
"""
function cut!(geometry::Geometry, circle::Circular, a::Real, z::Complex)
    contact = (key(circle.at.x, circle.at.y, circle.r), cut!(geometry, circle, a))
    return get!(geometry.contacts, contact, ComplexF64(z))
end

"""
$(TYPEDSIGNATURES)

Cut the circle of `arc` at its ends and at equal parts between them of at most a quarter
turn, and record its span on that circle with the size `h` of its region. The count allows
1e-12 rad for the rounding of the span. The center, the radius and the size are in \\[m\\],
and the start angle and span are in \\[rad\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, arc::Arc, h::Real)
    circle = Circular(arc.r, arc.at)
    push!(get!(Vector{NTuple{3, Float64}}, geometry.spans, key(arc.at.x, arc.at.y, arc.r)),
        (Float64(arc.at.φ), Float64(arc.span), Float64(h)))
    n = max(1, ceil(Int, (abs(Float64(arc.span)) - 1e-12) / (π / 2)))
    for k in 0:n
        cut!(geometry, circle, arc.at.φ + k * arc.span / n)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circle of the parallel `arc` at the junction angles of the oriented outline
pieces `outer`. Read each angle from its recorded arc, in \\[rad\\]. The parallel's
center and radius are in \\[m\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, arc::Arc, outer::AbstractVector{<:Integer})
    circle = Circular(arc.r, arc.at)
    for l in 1:(length(outer) - 1)
        curve = geometry.curves[abs(outer[l])]::Arc
        cut!(geometry, circle, curve.at.φ + (outer[l] > 0 ? curve.span : 0))
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Return `geometry` unchanged: a parallel of another curve has no circle to cut at the
outline pieces `outer`.
"""
function cut!(geometry::Geometry, ::Curve, outer::AbstractVector{<:Integer})
    return geometry
end

"""
$(TYPEDSIGNATURES)

Register the two ends of `segment`, whose coordinates are in \\[m\\], and draw no point.
`draw` splits a later segment through one of them there, whichever of the two regions that
share the face comes first. Return `geometry`.
"""
function cut!(geometry::Geometry, segment::Segment, ::Real)
    scale = geometry.model.scale
    for z in (segment(0), segment(1))
        pair = complex(key(reim(z)...)...)
        cell = floor.(Int, reim(pair) ./ scale)
        stored = get!(Vector{ComplexF64}, geometry.buckets, cell)
        pair in stored || push!(stored, pair)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circle of `arc` at the angle of the point `z` \\[m\\] about its center. Where a
break lies within `ε` \\[m\\] of that angle along the circle, leave the circle as it is.
Return `geometry`.
"""
function cut!(geometry::Geometry, arc::Arc, z::Complex, ε::Real)
    a = angle(z - arc.at(0))
    breaks = get(geometry.breaks, key(arc.at.x, arc.at.y, arc.r), Float64[])
    any(b -> abs(rem2pi(b - a, RoundNearest)) * arc.r <= ε, breaks) ||
        cut!(geometry, Circular(arc.r, arc.at), a)
    return geometry
end

"""
$(TYPEDSIGNATURES)

Register the point of `segment` nearest to `z` \\[m\\], unless it lies within `ε`
\\[m\\] of an end. `draw` splits the segment there. Return `geometry`.
"""
function cut!(geometry::Geometry, segment::Segment, z::Complex, ε::Real)
    p = segment(apsides(segment, z).near)
    min(abs(p - segment(0)), abs(p - segment(1))) > ε &&
        cut!(geometry, Segment(p, segment(1)), Inf)
    return geometry
end

"""
$(TYPEDSIGNATURES)

Return `geometry` unchanged: an elliptic arc has no circle to cut at the point `z`.
"""
function cut!(geometry::Geometry, ::EllipticArc, z::Complex, ε::Real)
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circles of every curve in `contour` and register the ends of its segments. The
region that the contour bounds has elements of the size `h`. Coordinates, radii and the size
are in \\[m\\] and angles in \\[rad\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, contour::Contour, h::Real)
    for path in contour.paths, curve in path

        cut!(geometry, curve, h)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the registered circles at the contacts of each pair. Return `geometry`.
"""
function cut!(geometry::Geometry)
    circles = [Circular(r, Placement(complex(x, y))) for (x, y, r) in keys(geometry.breaks)]
    for (i, p) in enumerate(circles), q in @view circles[(i + 1):end]

        cut!(geometry, p, q)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circles `p` and `q` at their contacts, where they are tangent or cross. They are
tangent when one of them is tangent to the other by `istangent`. A circle is cut at a contact
that lies on an arc cut on the other circle, within `tolerance` along it. Centers, radii, and
contact coordinates are in \\[m\\]. Return `geometry`.

Two arcs that leave a tangent contact on the same side enclose a cusp, and every arc then ends
at the contact in a chord. The chords of a contact have one length, so that those of circles
one inside the other do not cross. It is the part ``1/n_c`` of a turn of the smallest circle,
where ``n_c`` is `geometry.segments`, and at most the smallest size of the regions with an arc
at the cusp.

Circles that cross at a shallow angle give their contact along them far less closely than
across them. Where an outline has a corner at such a contact, a break of one of the circles
lies beside the computed contact. It is another point, within `tolerance` along the circle.
That corner is the contact, the first circle's where both have one.
"""
function cut!(geometry::Geometry, p::Circular, q::Circular)
    c, o, r, s = p.at(0), q.at(0), p.r, q.r
    distance = abs(o - c)
    distance <= 1e-12 * max(r, s, distance, 1.0) && return geometry
    tangent = istangent(p, q) || istangent(q, p)
    tangent || abs(r - s) < distance < r + s || return geometry
    along = (r^2 - s^2 + distance^2) / (2distance)
    height = tangent ? 0.0 : sqrt(r^2 - along^2)
    u = (o - c) / distance
    foot = c + along * u
    arcs = map((p, q)) do circle
        return geometry.spans[key(circle.at.x, circle.at.y, circle.r)]
    end
    for z in (tangent ? (foot,) : (foot + height * im * u, foot - height * im * u))
        for circle in (p, q)
            a = angle(z - circle.at(0))
            same = key(geometry, circle, a)
            breaks = geometry.breaks[key(circle.at.x, circle.at.y, circle.r)]
            corner = findfirst(breaks) do stored
                return stored != same &&
                       abs(rem2pi(stored - a, RoundNearest)) <=
                       tolerance(circle.r) / circle.r
            end
            corner === nothing && continue
            z = circle.at(0) + circle.r * cis(breaks[corner])
            break
        end
        # The arcs of two circles leave the contact on one side in the same sense of the angle
        # where one circle lies inside the other, and in opposite senses elsewhere.
        senses = distance < max(r, s) ? ((-1, -1), (1, 1)) : ((-1, 1), (1, -1))
        cusps = map(senses) do sides
            sizes = map((p, q), arcs, sides) do circle, spans, sense
                a = angle(z - circle.at(0)) + 2sense * tolerance(circle.r) / circle.r
                beside = [h
                          for (φ, span, h) in spans
                          if mod(sign(span) * (a - φ), 2π) <= abs(span)]
                return minimum(beside; init = Inf)
            end
            return any(isinf, sizes) ? Inf : minimum(sizes)
        end
        h = tangent ? minimum(cusps) : Inf
        for (circle, other, spans) in ((p, q, arcs[2]), (q, p, arcs[1]))
            a = angle(z - other.at(0))
            slack = tolerance(other.r) / other.r
            any(spans) do (φ, span)
                return mod(sign(span) * (a - φ) + slack, 2π) <= abs(span) + 2slack
            end || continue
            z = cut!(geometry, circle, angle(z - circle.at(0)), z)
        end
        isinf(h) || (geometry.cusps[z] = min(get(geometry.cusps, z, Inf), h,
            2π * min(r, s) / geometry.segments))
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Build the plane surfaces of `contour`, whose coordinates and radii are in \\[m\\]
and angles in \\[rad\\]. If loops share a point, walk their material boundaries.
Otherwise add the plane surface of its loops. Return their tags.
"""
function faces!(geometry::Geometry, contour::Contour)
    drawn = [draw(geometry, path) for path in contour.paths]
    length(drawn) == 1 && return Int[gmsh.model.geo.addPlaneSurface([only(drawn).loop])]
    seen = Set{Int}()
    touching = false
    for loop in drawn
        points = Set(p for edge in loop.curves for p in geometry.ends[abs(edge)])
        touching |= any(p -> p in seen, points)
        union!(seen, points)
    end
    if !touching
        return Int[gmsh.model.geo.addPlaneSurface([loop.loop for loop in drawn])]
    end
    surfaces, outside = walk!(geometry, [loop.curves for loop in drawn])
    isempty(surfaces) && throw(ArgumentError("FEM material has no positive-area face"))
    isempty(outside) || throw(ArgumentError("uncontained FEM material hole"))
    return surfaces
end

"""
$(TYPEDSIGNATURES)

Build the plane surfaces of `shape` through its contour. Dimensions and coordinates are
in \\[m\\] and angles in \\[rad\\]. Return tags of plane surfaces.
"""
function faces!(geometry::Geometry, shape::AbstractShape)
    return faces!(geometry, Contour(shape))
end

"""
$(TYPEDSIGNATURES)

Return the direction \\[rad\\] of oriented `edge` at distance `ds` \\[m\\] from
its first point. Read the stored CAD curve.
"""
function direction(geometry::Geometry, edge::Int, ds::Real)
    return direction(geometry, geometry.curves[abs(edge)], edge, ds)
end

"""
$(TYPEDSIGNATURES)

Return the direction \\[rad\\] of the stored `segment` along oriented `edge`.
The probe distance `ds` is in \\[m\\].
"""
function direction(::Geometry, segment::Segment, edge::Int, ds::Real)
    return angle(sign(edge) * (segment(1) - segment(0)))
end

"""
$(TYPEDSIGNATURES)

Return the direction \\[rad\\] of the chord from the first point of oriented `edge`
to distance `ds` \\[m\\] along its stored `arc`. With sense ``s`` and radius ``r``
\\[m\\], the chord direction is the tangent direction plus ``s\\,ds/(2r)``.
"""
function direction(geometry::Geometry, arc::Arc, edge::Int, ds::Real)
    c = arc.at(0)
    p, q = geometry.ends[abs(edge)]
    a, b = geometry.positions[p], geometry.positions[q]
    orientation = sign(imag(conj(a - c) * (b - c)))
    z = edge > 0 ? a : b
    sense = sign(edge) * orientation
    return angle(sense * im * (z - c)) + sense * ds / (2arc.r)
end

"""
$(TYPEDSIGNATURES)

Return the direction \\[rad\\] of the chord from the first point of oriented `edge` to
distance `ds` \\[m\\] along its stored elliptic `arc`. With sense ``s`` and curvature ``κ``
\\[1/m\\], the chord direction is the tangent direction, in ``[-π, π]``, plus ``s\\,ds\\,κ/2``.
The curvature is that of the offset arc at the first point,

```math
κ = \\frac{κ_0}{1 + o κ_0}, \\qquad κ_0 = \\frac{ab}{(a^2 \\sin^2 θ + b^2 \\cos^2 θ)^{3/2}},
```

where ``a`` and ``b`` \\[m\\] are the semi-axes, ``o`` \\[m\\] the offset and ``θ`` \\[rad\\]
the parametric angle of the point.
"""
function direction(geometry::Geometry, arc::EllipticArc, edge::Int, ds::Real)
    p, q = geometry.ends[abs(edge)]
    z = geometry.positions[edge > 0 ? p : q]
    forward = abs(z - arc(0)) <= abs(z - arc(1))
    t = forward ? 0 : 1
    θ = arc.φ0 + t * arc.span
    κ₀ = arc.a * arc.b / (arc.a^2 * sin(θ)^2 + arc.b^2 * cos(θ)^2)^(3 / 2)
    κ = κ₀ / (1 + arc.offset * κ₀)
    sense = forward ? sign(arc.span) : -sign(arc.span)
    return angle(forward ? direction(arc, t) : -direction(arc, t)) + sense * ds * κ / 2
end

"""
$(TYPEDSIGNATURES)

Walk oriented `boundaries`, with material on the left, into cycles. Return the tag of
the Gmsh plane surface of each positive cycle with its contained holes, and the curve
lists of uncontained negative cycles. Stored coordinates are in \\[m\\]. Compare incident
directions at a common distance from each contact.

A cycle's path takes the stored curve of each edge, reversed where the edge is negative.
The sign of the path's `area` is the cycle's orientation. A negative cycle lies in the
smallest positive cycle whose region contains the middle of its first curve.
"""
function walk!(geometry::Geometry, boundaries)
    multiplicities = Dict{Int, Int}()
    for tags in boundaries, edge in tags

        multiplicities[abs(edge)] = get(multiplicities, abs(edge), 0) + sign(edge)
    end
    all(n -> abs(n) <= 1, values(multiplicities)) ||
        throw(ArgumentError("overlapping boundaries in a FEM material face"))
    edges = sort!([tag * n for (tag, n) in multiplicities if !iszero(n)]; by = abs)
    outgoing = Dict{Int, Vector{Int}}()
    endpoints = Dict{Int, NTuple{2, Int}}()
    for edge in edges
        p, q = geometry.ends[abs(edge)]
        if edge < 0
            p, q = q, p
        end
        endpoints[edge] = (p, q)
        push!(get!(Vector{Int}, outgoing, p), edge)
    end
    distances = Dict{Int, Float64}()
    for (p, q) in values(endpoints)
        a, b = geometry.positions[p], geometry.positions[q]
        ds = abs(b - a) / 64
        for tag in (p, q)
            distances[tag] = min(get(distances, tag, Inf), ds)
        end
    end
    successors = Dict{Int, Int}()
    for edge in edges
        ds = distances[endpoints[edge][2]]
        backwards = direction(geometry, -edge, ds)
        candidates = get(outgoing, endpoints[edge][2], Int[])
        isempty(candidates) && throw(ArgumentError("open FEM material boundary"))
        successors[edge] = candidates[argmin(map(candidates) do candidate
            return mod(backwards - direction(geometry, candidate, ds), 2π)
        end)]
    end
    length(unique(values(successors))) == length(edges) ||
        throw(ArgumentError("ambiguous FEM material boundary at a contact"))
    cycles = Vector{Int}[]
    paths = Vector{Curve{Float64}}[]
    remaining = Set(edges)
    for initial in edges
        initial in remaining || continue
        cycle = Int[]
        path = Curve{Float64}[]
        edge = initial
        while edge in remaining
            delete!(remaining, edge)
            push!(cycle, edge)
            push!(path, edge > 0 ? geometry.curves[edge] : reverse(geometry.curves[-edge]))
            edge = successors[edge]
        end
        edge == initial || throw(ArgumentError("nonclosing FEM material face"))
        push!(cycles, cycle)
        push!(paths, path)
    end
    areas = area.(paths)
    outers = findall(>(0), areas)
    contours = Dict(i => Contour([paths[i]]) for i in outers)
    interiors = Dict(i => Int[] for i in outers)
    outside = Int[]
    for i in findall(<(0), areas)
        probe = first(paths[i])(1 / 2)
        parents = filter(owner -> probe ∈ contours[owner], outers)
        if isempty(parents)
            push!(outside, i)
            continue
        end
        owner = parents[argmin(areas[parents])]
        push!(interiors[owner], i)
    end
    loops = [i in outside ? 0 : gmsh.model.geo.addCurveLoop(cycle)
             for (i, cycle) in enumerate(cycles)]
    surfaces = [gmsh.model.geo.addPlaneSurface([loops[i]; loops[interiors[i]]])
                for i in outers]
    return surfaces, cycles[outside]
end

"""
$(TYPEDSIGNATURES)

Partition the conducting region `i` of `shape` into the four-sided patches of its boundary
layer and a core. The layer lies between the contour and its `parallel` at the depth ``e``
\\[m\\] inside the metal, the depth of its region's [`section`](@ref). Each curve of each
path of the contour bounds one patch. Its outer side is the curve's drawn pieces, and its
inner side the drawn pieces of its parallel. Cut each arc parallel at its outline's junction
angles, then draw it. A spoke joins each junction of the contour to the junction of the
parallels.

Each patch's loop runs counterclockwise. The parallels bound the core. Record each patch's
region, surface, side curves, spokes and corners. Return the tags of the patches and of the
core.

# Errors

- Throws `DomainError` at a corner whose interior angle exceeds π, where a path of the
  parallel gains a curve.
"""
function patches!(geometry::Geometry, shape::AbstractShape, i::Int, depth::Real)
    contour = Contour(shape)
    inner = parallel(contour, -depth)
    for (path, innerpath) in zip(contour.paths, inner.paths)
        length(innerpath) > length(path) &&
            throw(DomainError(shape,
                "region $i has a reflex corner: the inward parallel of its outline " *
                "gains a curve there, so the outline has no boundary layer"))
    end
    surfaces = Int[]
    loops = Int[]
    for (path, innerpath) in zip(contour.paths, inner.paths)
        tags = Int[]
        for j in eachindex(path)
            outer = draw(geometry, path[j])
            cut!(geometry, innerpath[j], outer)
            pieces = draw(geometry, innerpath[j])
            ends = geometry.ends[abs(first(outer))]
            p = first(outer) > 0 ? ends[1] : ends[2]
            ends = geometry.ends[abs(last(outer))]
            q = last(outer) > 0 ? ends[2] : ends[1]
            ends = geometry.ends[abs(first(pieces))]
            p′ = first(pieces) > 0 ? ends[1] : ends[2]
            ends = geometry.ends[abs(last(pieces))]
            q′ = last(pieces) > 0 ? ends[2] : ends[1]
            s = only(draw(geometry, Segment(geometry.positions[p], geometry.positions[p′])))
            t = only(draw(geometry, Segment(geometry.positions[q], geometry.positions[q′])))
            loop = [outer; t; -reverse(pieces); -s]
            corners = (p, q, q′, p′)
            surface = gmsh.model.geo.addPlaneSurface([gmsh.model.geo.addCurveLoop(loop)])
            push!(geometry.patches,
                (region = i, surface = surface, curves = (abs.(outer), abs.(pieces)),
                    spokes = (s, t), corners = corners))
            push!(surfaces, surface)
            append!(tags, pieces)
        end
        push!(loops, gmsh.model.geo.addCurveLoop(tags))
    end
    push!(surfaces, gmsh.model.geo.addPlaneSurface(loops))
    return surfaces
end

"""
$(TYPEDSIGNATURES)

Build the geometry of `model` in an initialized Gmsh session under `options`. Add the model
named by the system's `id` and leave it in the session for the caller to remove. Cut the
curves where the measurement lines and their bridges meet them, then draw the faces and walk
the curves of each line. Coordinates and radii are in \\[m\\] and angles in \\[rad\\].
Pass ``segments=segments(τ)`` from the options to the drawing. Return the completed geometry.
"""
function build(::Type{Geometry}, model::FieldModel{T},
        options::ComputationOptions{GmshBackend}) where {T}
    system = model.problem.system
    gmsh.model.add(system.id)
    geometry = Geometry(model, options)
    for region in model.regions
        (; h) = section(region.shape, region.shape, options.overrides)
        cut!(geometry, Contour(region.shape), options.mesh_size_factor * h)
    end
    contours = Contour{T}[Contour(resolve(at, boundary(design)))
                          for (at, design) in zip(system.placements, system.designs)]
    cut!(geometry)
    conductor = [model.materials[g].class === :conductor for g in model.material]
    bridges = cut!(geometry, system.terminals, contours)
    # The points of the circles are registered before a segment is drawn. A segment on which one
    # of them lies is then split there in both regions that share it.
    for ((x, y, r), angles) in geometry.breaks, a in angles

        z = get(geometry.contacts, ((x, y, r), a), complex(x, y) + r * cis(a))
        cut!(geometry, Segment(complex(x, y), z), Inf)
    end
    for (i, region) in enumerate(model.regions)
        (; depth) = section(region.shape, region.shape, options.overrides)
        geometry.surfaces[i] = conductor[i] && depth > 0 ?
                               patches!(geometry, region.shape, i, depth) :
                               faces!(geometry, region.shape)
    end
    for contour in contours
        push!(geometry.outlines, draw(geometry, first(contour.paths)))
    end
    for (outline, air) in zip(geometry.outlines, model.air)
        push!(air ? geometry.holes.air : geometry.holes.earth, -reverse(outline.curves))
    end
    # Each bridge joins the points of the CAD at its ends, in the face of its region that
    # contains its middle.
    drawn = map(bridges) do (i, from, to)
        a,
        b = (argmin(q -> abs(q - z), values(geometry.positions))
        for z in (from, to))
        return (i, draw(geometry, Segment(a, b)), (from + to) / 2)
    end
    gmsh.model.geo.synchronize()
    for (i, tags, middle) in drawn
        face = only(filter(s -> gmsh.model.isInside(2, s, [reim(middle)..., 0.0]) == 1,
            geometry.surfaces[i]))
        gmsh.model.mesh.embed(1, abs.(tags), 2, face)
    end
    return walk!(geometry, geometry.targets)
end

"""
$(TYPEDSIGNATURES)

Cut the curves of the cables where the measurement lines of `terminals` meet the outlines
`contours` of the cables, and where the bridges of the lines end. Push the vertices of each
line to `geometry.targets`, as the docstring of that field states. Return the bridges: the
region, the start and the end \\[m\\] of each. Coordinates and radii are in \\[m\\].

A hole of a passive region floats in its face when no chain of holes in
contact joins it to the outer path, and then no curve of the CAD leads to it. The metals
whose outlines start in a hole or on it give the terminals that it encloses. A floating hole
gets a bridge when it encloses a terminal absent from the joined holes. The bridge lies on the
ray from the centroid of the outer path through the centroid of the hole, or straight down
when the two coincide. It starts where the ray leaves the hole and ends on the next curve of
the region. A break of a circle within the `tolerance` of a point along it is that point.
"""
function cut!(geometry::Geometry{<:FieldModel{T}}, terminals::AbstractVector{<:NamedTuple},
        contours::AbstractVector{<:Contour}) where {T}
    model = geometry.model
    shapes = Contour{T}[Contour(region.shape) for region in model.regions]
    conductor = [model.materials[g].class === :conductor for g in model.material]
    low::T = minimum(contour -> -support(contour, 3π / 2), contours) - model.scale
    for (t, terminal) in enumerate(terminals)
        own = contours[terminal.cable]
        x::T = (support(own, 0) - support(own, π)) / 2
        top::T = support(own, π / 2)
        line = Segment(complex(x, low), complex(x, top))
        ε = tolerance(far(own))
        crossings = sort!([imag(line(1));
                           [imag(line(s)) for outline in contours
                            for curve in first(outline.paths)
                            for (s, _, d) in stationary(line, curve) if d <= ε]])
        heights = NTuple{2, Float64}[]
        for y in crossings
            if !isempty(heights) && y - first(last(heights)) <= ε
                heights[end] = (first(last(heights)), y)
            else
                push!(heights, (y, y))
            end
        end
        middles = [(lo + hi) / 2 for (lo, hi) in heights]
        vertices = ComplexF64[]
        inside = false
        for i in 1:(length(middles) - 1)
            m = complex(x, (middles[i] + middles[i + 1]) / 2)
            if m in own
                inside || push!(vertices, complex(x, middles[i]))
                break
            end
            within = any(outline -> m in outline, contours)
            within == inside && continue
            push!(vertices, complex(x, middles[i]))
            inside = within
        end
        entry = last(vertices)
        near = argmin(point -> abs(point - entry),
            [curve(apsides(curve, entry).near)
             for i in eachindex(shapes) if model.terminal[i] == t
             for path in shapes[i].paths
             for curve in path])::ComplexF64
        push!(vertices, abs(near - entry) > ε ? near : entry)
        push!(geometry.targets, (;
            vertices, points = Int[], along = Int[], against = Int[]))
    end
    metals = [(model.terminal[r], first(first(shapes[r].paths))(0))
              for r in eachindex(shapes) if conductor[r]]
    bridges = Tuple{Int, ComplexF64, ComplexF64}[]
    for i in eachindex(shapes)
        conductor[i] && continue
        contour = shapes[i]
        paths = contour.paths
        length(paths) == 1 && continue
        ε = tolerance(far(contour))
        joined = [1]
        for j in joined, k in eachindex(paths)

            k in joined && continue
            gaps = (d for a in paths[k], b in paths[j] for (_, _, d) in stationary(a, b))
            any(<=(ε), gaps) && push!(joined, k)
        end
        holds = map(paths) do path
            return Set(t
            for (t, z) in metals
            if winding(path, z) != 0 ||
               any(curve -> distance(curve, z) <= ε, path))
        end
        reached = reduce(union, holds[joined[2:end]]; init = Set{Int}())
        o = centroid(Contour([first(paths)]))
        reach = 4far(contour)
        for k in 2:length(paths)
            (k in joined || issubset(holds[k], reached)) && continue
            c = centroid(Contour([paths[k]]))
            u = abs(c - o) > ε ? sign(c - o) : complex(0.0, -1.0)
            ray = Segment(c, c + reach * u)
            crossings = [(s, j) for (j, path) in enumerate(paths) for curve in path
                         for (s, _, d) in stationary(ray, curve) if d <= ε]
            leave = maximum(s for (s, j) in crossings if j == k)
            meet = minimum(s for (s, j) in crossings if s > leave + ε / reach)
            push!(bridges, (i, ray(leave), ray(meet)))
        end
    end
    ends = [z for target in geometry.targets for z in target.vertices[1:(end - 1)]]
    for (_, from, to) in bridges
        push!(ends, from, to)
    end
    for z in ends,
        contour in [contours; shapes],
        path in contour.paths, curve in path
        ε = tolerance(far(contour))
        distance(curve, z) <= ε &&
            cut!(geometry, curve, z, ε)
    end
    return bridges
end

"""
$(TYPEDSIGNATURES)

Walk the curves of the CAD along each measurement line of `targets`, as the docstring of
`Geometry.targets` states. Record the point of the CAD at each vertex, and the curves along
the line and against it. A metal is one node of the walk, at no length from each point of its
outline. Lengths are in \\[m\\]. Return `geometry`.
"""
function walk!(
        geometry::Geometry, targets::AbstractVector{<:NamedTuple{
            (:vertices, :points, :along, :against)}})
    adjacent = Dict{Int, Vector{Tuple{Int, Int, Float64}}}()
    for (edge, (p, q)) in geometry.ends
        ds = perimeter(geometry.curves[edge])
        push!(get!(adjacent, p, Tuple{Int, Int, Float64}[]), (edge, q, ds))
        push!(get!(adjacent, q, Tuple{Int, Int, Float64}[]), (-edge, p, ds))
    end
    model = geometry.model
    for s in eachindex(model.problem.system.terminals)
        outline = curves(reduce(
            vcat, geometry.surfaces[findall(==(s), model.terminal)]; init = Int[]))
        for p in Set(p for edge in outline for p in geometry.ends[edge])
            push!(get!(adjacent, p, Tuple{Int, Int, Float64}[]), (0, -s, 0.0))
            push!(get!(adjacent, -s, Tuple{Int, Int, Float64}[]), (0, p, 0.0))
        end
    end
    for (t, target) in enumerate(targets)
        append!(target.points,
            map(target.vertices) do z
                tag = argmin(p -> abs(geometry.positions[p] - z),
                    collect(keys(geometry.positions)))
                return abs(geometry.positions[tag] - z) <=
                       tolerance(geometry.model.scale) ? tag : 0
            end)
        sense = Dict{Int, Int}()
        for k in 1:2:(length(target.vertices) - 1)
            from = target.points[k]
            to = k + 1 == length(target.vertices) ? -t : target.points[k + 1]
            (from == 0 || to == 0) && throw(ArgumentError(
                "the measurement line of terminal $t meets an outline at no point of the CAD"))
            distance = Dict(from => 0.0)
            via = Dict{Int, NTuple{2, Int}}()
            done = Set{Int}()
            p = from
            while p != to
                push!(done, p)
                for (edge, q, ds) in get(adjacent, p, ())
                    if distance[p] + ds < get(distance, q, Inf)
                        distance[q] = distance[p] + ds
                        via[q] = (p, edge)
                    end
                end
                open = [(d, q) for (q, d) in distance if !(q in done)]
                isempty(open) && throw(ArgumentError(
                    "no chain of curves joins the measurement line of terminal $t to its metal"))
                p = last(minimum(open))
            end
            while p != from
                p, edge = via[p]
                edge == 0 || (sense[abs(edge)] = get(sense, abs(edge), 0) + sign(edge))
            end
        end
        append!(target.along, sort!([edge for (edge, n) in sense if n == 1]))
        append!(target.against, sort!([edge for (edge, n) in sense if n == -1]))
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Return the sorted unique boundary curve tags of the plane `surfaces`. Gmsh removes curves
shared by two surfaces.
"""
function curves(surfaces::AbstractVector{<:Integer})
    isempty(surfaces) && return Int[]
    boundaries = gmsh.model.getBoundary([(2, surface) for surface in surfaces],
        true, false, false)
    tags = [Int(tag) for (dim, tag) in boundaries if dim == 1]
    return sort!(unique(tags))
end

"""
    section(x::AbstractShape, shape::AbstractShape, controls::NamedTuple)

Return the mesh parameters of a region of cross-section `shape`, by its outline `x`, under
the native `controls`. The parameters are a named tuple of five numbers:

- `h`, the element size in the region \\[m\\], before `MeshSizeFactor`.
- `width`, the width that determines the sizes in its conductor \\[m\\].
- `divisions`, the number of parts of that width in the bulk cap.
- `fraction`, the part of that width that the boundary layer can take.
- `depth`, the depth of the patches of its boundary layer \\[m\\], zero without patches.

The type of `x` selects them. `ConductorThicknessElements` gives the divisions of an annular
region.
"""
function section end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the region `x` with parts inside it. A region between two
outlines, such as a layer, has the thickness ``w = 2A/P`` \\[m\\], with its area ``A`` and the
length ``P`` of its two outlines together. The size is ``h = w/2``, with the width ``w``,
`ConductorThicknessElements` divisions, the fraction ``0.45`` and no patches. A region around
several parts, such as the fill of a stranded part, has the parameters of its container, the
outer of `x`.
"""
function section(x::PerforatedShape{T}, shape::AbstractShape,
        controls::NamedTuple) where {T <: Real}
    length(Contour(x).paths) == 2 || return section(x.outer, shape, controls)
    w = 2area(x)::T / perimeter(x)::T
    return (h = w / 2, width = w,
        divisions = controls.ConductorThicknessElements, fraction = 0.45, depth = zero(w))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the circle or ellipse `x`, of radius ``r`` \\[m\\]. The size
is ``h = r``, with the width ``r``, five divisions, the fraction ``0.5`` and no patches. The
radius is half the `dimension` of `x`: the depth at which its inward parallel first
degenerates.
"""
function section(x::Union{Circular, Elliptic}, ::AbstractShape, ::NamedTuple)
    r = dimension(x) / 2
    return (h = r, width = r, divisions = 5, fraction = 0.5, depth = zero(r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the pressed wire `x`: those of the wire before it was pressed,
with the fraction zero and no patches. The outline has corners and shares faces with the
wires beside it, and Gmsh extrudes no layer from it.
"""
function section(x::PackedShape{T}, ::AbstractShape, controls::NamedTuple) where {T <: Real}
    return merge(section(x.primary, x.primary, controls),
        (fraction = zero(T), depth = zero(T)))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of a region in the annulus `x`, which is the annulus itself or a
fill with parts inside it. The thickness of the annulus is ``w = dimension(x)`` \\[m\\]. The
size is ``h = w/2``, with the width ``w``, `ConductorThicknessElements` divisions, the
fraction ``0.45`` and no patches.
"""
function section(x::Tubular, ::AbstractShape, controls::NamedTuple)
    w = dimension(x)
    return (h = w / 2, width = w,
        divisions = controls.ConductorThicknessElements, fraction = 0.45, depth = zero(w))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the sector `x`, with the sides ``a`` and ``b`` \\[m\\] of the
rectangle that it bends. The size is ``h = \\min(a, b)/2``. The region `shape` gives the
width ``d = dimension(shape)`` \\[m\\], with five divisions, the fraction ``0.45`` and
patches of the depth ``0.45 d``. The sides are

```math
a = r_o - r_i, \\qquad b = \\varphi (r_o + r_i) / 2,
```

where ``r_o`` and ``r_i`` are the outer and inner radii \\[m\\] and ``\\varphi`` is the
angular span \\[rad\\].
"""
function section(x::SectorShaped, shape::AbstractShape, ::NamedTuple)
    a, b = x.ro - x.ri, x.span * (x.ro + x.ri) / 2
    width = dimension(shape)
    fraction = 0.45
    return (h = min(a, b) / 2, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the rectangle, polygon or arc polygon `x`, of `dimension`
``d_x`` \\[m\\]. A rectangle's `dimension` is its smaller side. The size is ``h = d_x/2``.
The region `shape` gives the width ``d = dimension(shape)`` \\[m\\], with five divisions,
the fraction ``0.45`` and patches of the depth ``0.45 d``.
"""
function section(x::Union{Rectangular, Polygonal, ArcPolygon}, shape::AbstractShape,
        ::NamedTuple)
    d = dimension(x)
    width = dimension(shape)
    fraction = 0.45
    return (h = d / 2, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Build the geometry of the cross-section of `model` in the caller's Gmsh session, with
[`build`](@ref). Write it to `input/physical.geo` of the run directory at `path`, as the
frequency-independent physical CAD read by the native sources. Write Gmsh's unrolled
geometry beside it, write each point by its coordinates alone, append the native lists with
`define`, and remove the unrolled file. Return the native lists. The native sources define
the physical groups from them.

The geometry does not depend on the frequency, and the same file is read for every sample of
a run.
Coordinates, radii, thicknesses and arc lengths are in \\[m\\].
Fractions of a turn are dimensionless.
Each patch lists its region, its surface, its outer and inner curves with the lengths of the
inner ones, its spokes and its corners. Each medium lists the curves of each hole of its main
face, clockwise.

Each material lists its surfaces and its class. Each cable lists its outline and the
identifier of its design.

Each terminal lists its surfaces, the curves around them and its label. It lists its skin:
the curves around its metal, without those around a void. A
void is a part of a passive region that the metal of the terminal encloses alone. It
encloses no current, and no skin forms on its outline. Each conducting region states its
terminal and which of its curves are of the skin of that terminal.

Each terminal lists the points of its measurement line in \\[m\\] and the point of the CAD at
each of them. It lists the curves of its line inside the cables, those that the line runs
along from their first point and those that it runs the other way.
"""
function make_geometry(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    geometry = build(Geometry, model, options)
    gmsh.model.geo.synchronize()
    system = model.problem.system
    material_surfaces = [Int[] for _ in model.materials]
    for (i, g) in enumerate(model.material)
        append!(material_surfaces[g], geometry.surfaces[i])
    end
    terminal_surfaces = [reduce(
                             vcat, geometry.surfaces[findall(==(t), model.terminal)];
                             init = Int[])
                         for t in eachindex(system.terminals)]
    cable_curves = [abs.(outline.curves) for outline in geometry.outlines]
    lengths = sort!(unique(values(geometry.chords)))
    passive_boundaries = [curves([surface])
                          for (i, g) in enumerate(model.material)
                          if model.materials[g].class !== :conductor
                          for surface in geometry.surfaces[i]]
    contours = curves.(terminal_surfaces)
    skins = map(contours) do contour
        skin = Set(contour)
        voids = reduce(
            vcat, filter(boundary -> issubset(boundary, skin), passive_boundaries);
            init = Int[])
        return setdiff!(skin, voids)
    end
    regions = map(enumerate(geometry.surfaces)) do (i, surfaces)
        edges = curves(surfaces)
        g = model.material[i]
        conductor = model.materials[g].class === :conductor
        region = (RegionSurfaces = surfaces, RegionCurves = edges,
            RegionPoints = unique(p for edge in edges for p in geometry.ends[edge]),
            Conductor = conductor)
        conductor || return region
        owned = [patch.surface for patch in geometry.patches if patch.region == i]
        arcs = [geometry.curves[abs(edge)] for edge in edges]
        return (; region..., ConductorMaterial = g, ConductorPatches = length(owned),
            ConductorTerminal = model.terminal[i] - 1,
            ConductorArcLengths = [perimeter(arc) for arc in arcs],
            ConductorArcFractions = [turn(arc) for arc in arcs],
            ConductorSkin = [edge in skins[model.terminal[i]] for edge in edges],
            ConductorBulkSurfaces = setdiff(surfaces, owned))
    end
    data = (;
        FEMMaterial = [(Surfaces = surfaces, Class = String(material.class))
                       for (surfaces, material) in zip(material_surfaces, model.materials)],
        FEMCableCurves = unique(reduce(vcat, cable_curves; init = Int[])),
        FEMConductorPatch = [(Region = patch.region - 1, Surface = patch.surface,
                                 OuterCurves = patch.curves[1], InnerCurves = patch.curves[2],
                                 InnerLengths = [perimeter(geometry.curves[c])
                                                 for c in patch.curves[2]],
                                 Spokes = patch.spokes, Corners = patch.corners)
                             for patch in geometry.patches],
        NumConductorPatches = length(geometry.patches),
        FEMChord = [(Length = s,
                        Curves = sort!([c for (c, l) in geometry.chords if l == s]))
                    for s in lengths],
        NumChords = length(lengths),
        FEMAirHole = [(Curves = tags,) for tags in geometry.holes.air],
        NumAirHoles = length(geometry.holes.air),
        FEMEarthHole = [(Curves = tags,) for tags in geometry.holes.earth],
        NumEarthHoles = length(geometry.holes.earth),
        FEMCable = [(Curves = tags, Label = design.id)
                    for (tags, design) in zip(cable_curves, system.designs)],
        FEMTarget = [(X = real.(target.vertices), Y = imag.(target.vertices),
                         Points = target.points, Along = target.along,
                         Against = target.against) for target in geometry.targets],
        FEM = regions,
        FEMTerminal = [(Surfaces = surfaces, Contour = contour, Label = terminal.label,
                           Skin = sort!(collect(skin)),
                           SkinLength = maximum(e -> perimeter(geometry.curves[e]), skin))
                       for (terminal, surfaces, contour, skin) in
                           zip(system.terminals, terminal_surfaces, contours, skins)])
    file = joinpath(path, "input", "physical.geo")
    raw = file * "_unrolled"
    gmsh.write(raw)
    open(file, "w") do io
        println(io, "// Frequency-independent physical CAD; numerical sizing is native.")
        for line in eachline(raw)
            startswith(line, "Transfinite") && continue
            startswith(line, "Recombine") && continue
            occursin(r"^cl__\d+ =", line) && continue
            matched = match(r"^Point\((\d+)\)", line)
            if matched !== nothing
                tag = parse(Int, matched[1])
                xyz = gmsh.model.getValue(0, tag, Float64[])
                numbers = [@sprintf("%.17g", Float64(number)) for number in xyz]
                println(io, "Point(", tag, ") = {", join(numbers, ", "), "};")
            else
                println(io, line)
            end
        end
        define(io, "", data)
    end
    rm(raw)
    return data
end

"""
$(TYPEDSIGNATURES)

Draw the elliptic curve ``at(a cos θ,b sin θ)`` in \\[m\\] with Gmsh ellipse arcs.
Split its parametric span \\[rad\\] into intervals at most ``π/2``. Reuse the elliptic
arc of the same ellipse and endpoints from `elliptic_arcs`. Return its stored tag with
the requested orientation.

For a nonzero normal offset ``d``, draw a spline through ``p(θ)+dn(θ)``.
Use ``m=max(2,⌈segments⋅|Δα|/(2π)⌉)`` intervals at equal normal angles
``α_j=α_1+jΔα/m`` from the normal ``α_1`` at the piece's start, each the point of greatest
projection on ``α_j``, by [`apsides`](@ref). Angles are in \\[rad\\] and the offset in
\\[m\\].
"""
function draw(geometry::Geometry, arc::EllipticArc)
    tags = Int[]
    n = ceil(Int, abs(arc.span) / (π / 2))
    center = point!(geometry, arc.at(0))
    major = point!(geometry, arc.at(arc.a >= arc.b ? arc.a : arc.b * im))
    for k in 0:(n - 1)
        curve = EllipticArc(
            arc.at, arc.a, arc.b, arc.φ0 + k * arc.span / n, arc.span / n, arc.offset)
        p, q = point!(geometry, curve(0)), point!(geometry, curve(1))
        tag = get!(geometry.elliptic_arcs,
            (key(curve.at.x, curve.at.y, curve.at.φ, curve.a, curve.b, curve.offset),
                minmax(p, q))) do
            start_tag, stop_tag = curve.span > 0 ? (p, q) : (q, p)
            if iszero(curve.offset)
                native = gmsh.model.geo.addEllipseArc(start_tag, center, major, stop_tag)
            else
                # The tangent turns with the normal: the points where it has turned by j Δα / m.
                u = direction(curve, 0)
                Δα = sign(curve.span) * 2π * turn(curve)
                m = max(2, ceil(Int, geometry.segments * turn(curve)))
                points = [p]
                for j in 1:(m - 1)
                    push!(points, point!(geometry, curve(parameter(curve, u *
                                                                          cis(j * Δα /
                                                                              m)))))
                end
                push!(points, q)
                native = gmsh.model.geo.addSpline(curve.span > 0 ? points : reverse(points))
            end
            geometry.ends[native] = (start_tag, stop_tag)
            geometry.curves[native] = EllipticArc(curve.at, curve.a, curve.b,
                curve.span > 0 ? curve.φ0 : curve.φ0 + curve.span, abs(curve.span), curve.offset)
            return native
        end
        push!(tags, geometry.ends[tag] == (p, q) ? tag : -tag)
    end
    return tags
end

"""
$(TYPEDSIGNATURES)

Return `geometry` unchanged for an elliptic arc.
"""
function cut!(geometry::Geometry, ::EllipticArc, ::Real)
    return geometry
end
