"""
$(TYPEDEF)

Store the shared points, curves, loops, and surfaces of a cable cross-section in the
caller's Gmsh session.

$(TYPEDFIELDS)
"""
struct Geometry{M <: FieldModel}
    "Model that supplies the regions, materials, placements, and point scale."
    model::M
    "Drawn coordinate pairs \\[m\\] and their Gmsh point tags."
    points::Dict{NTuple{2, Float64}, Int}
    "Gmsh point tags and their registered coordinates \\[m\\]."
    positions::Dict{Int, NTuple{2, Float64}}
    "Registered coordinate pairs \\[m\\], drawn or cut, in cells of side `model.scale` \\[m\\]."
    buckets::Dict{NTuple{2, Int}, Vector{NTuple{2, Float64}}}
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
    "Start angles and signed spans \\[rad\\] of the arcs cut on each circle, keyed by center and radius in \\[m\\]."
    spans::Dict{NTuple{3, Float64}, Vector{NTuple{2, Float64}}}
    "Coordinates in \\[m\\] of contacts, keyed by circle and angle in \\[rad\\]."
    contacts::Dict{Tuple{NTuple{3, Float64}, Float64}, NTuple{2, Float64}}
    "Counterclockwise and clockwise loop tags and oriented curves, keyed by unsigned tags."
    loops::Dict{Vector{Int}, @NamedTuple{ccw::Int, cw::Int, curves::Vector{Int}}}
    "Plane surface tags of each region in system order."
    surfaces::Vector{Vector{Int}}
    "Annular patch tags, region indices, and angular fractions \\[dimensionless\\]."
    patches::Vector{@NamedTuple{region::Int, surface::Int, arcs::NTuple{2, Int},
        spokes::NTuple{2, Int}, corners::NTuple{4, Int}, fraction::Float64}}
    "The strips of the conductors and the depth of each \\[m\\]."
    strips::Vector{@NamedTuple{region::Int, surface::Int, curves::NTuple{2, Vector{Int}},
        spokes::NTuple{2, Int}, corners::NTuple{4, Int}, depth::Float64}}
    "Counterclockwise and clockwise outline loops and oriented curves of each cable."
    outlines::Vector{@NamedTuple{ccw::Int, cw::Int, curves::Vector{Int}}}
    "Clockwise curve lists of the holes in each medium's main face."
    holes::@NamedTuple{air::Vector{Vector{Int}}, earth::Vector{Vector{Int}}}
    "Plane surface tags of the enclosed pockets of each medium."
    pockets::@NamedTuple{air::Vector{Int}, earth::Vector{Int}}
    """
    The points of the measurement line of each terminal after its start at infinite depth
    \\[m\\], in pairs. A pair starts where the line enters a cable and ends where it leaves
    it, and the last pair ends on the metal of the terminal. Outside the cables the line is
    the vertical through the middle of the outline of the first cable that has metal of the
    terminal. Inside them it is a chain of curves of the cables, from the first point of each
    pair to the second, or to the metal of the terminal for the last.

    The vertical is cut where it meets the outlines of the cables, at their `stationary`
    pairs. Cuts nearer than the `tolerance` of the `support` of that outline are one cut, and
    a stretch between two cuts lies in a cable when its middle does. Cables touch where the
    distance of their centers exceeds the sum of their `support` radii by at most the
    `tolerance` of that sum, and touching cables form groups. A stretch between the outlines
    of two cables of one group lies in the cables. Inside its own cable the line ends at the
    point of the metal of the terminal nearest to where it enters, or there when that point
    is on the metal.
    """
    targets::Vector{Vector{NTuple{2, Float64}}}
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
        Dict{NTuple{2, Float64}, Int}(),
        Dict{Int, NTuple{2, Float64}}(),
        Dict{NTuple{2, Int}, Vector{NTuple{2, Float64}}}(),
        Dict{NTuple{2, Int}, Int}(),
        Dict{Tuple{NTuple{3, Float64}, NTuple{2, Int}}, Int}(),
        Dict{Tuple{NTuple{6, Float64}, NTuple{2, Int}}, Int}(),
        Dict{Int, NTuple{2, Int}}(),
        Dict{Int, Curve{Float64}}(),
        Dict{NTuple{3, Float64}, Vector{Float64}}(),
        Dict{NTuple{3, Float64}, Vector{NTuple{2, Float64}}}(),
        Dict{Tuple{NTuple{3, Float64}, Float64}, NTuple{2, Float64}}(),
        Dict{Vector{Int}, @NamedTuple{ccw::Int, cw::Int, curves::Vector{Int}}}(),
        [Int[] for _ in model.problem.system.regions],
        @NamedTuple{region::Int, surface::Int, arcs::NTuple{2, Int},
            spokes::NTuple{2, Int}, corners::NTuple{4, Int}, fraction::Float64}[],
        @NamedTuple{region::Int, surface::Int, curves::NTuple{2, Vector{Int}},
            spokes::NTuple{2, Int}, corners::NTuple{4, Int}, depth::Float64}[],
        @NamedTuple{ccw::Int, cw::Int, curves::Vector{Int}}[],
        (air = Vector{Int}[], earth = Vector{Int}[]),
        (air = Int[], earth = Int[]),
        Vector{NTuple{2, Float64}}[],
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

Return the drawn coordinate pair within 64 machine spacings of `xy` \\[m\\], or its
rounded key. The spacing uses the largest absolute coordinate, with a minimum scale of 1 m.
"""
function key(geometry::Geometry, xy::Tuple{Real, Real})
    pair = key(xy...)
    haskey(geometry.points, pair) && return pair
    tolerance = 64eps(max(abs(Float64(xy[1])), abs(Float64(xy[2])), 1.0))
    scale = geometry.model.scale
    for x in
        floor(Int, (pair[1] - tolerance) / scale):floor(Int, (pair[1] + tolerance) / scale),
        y in
        floor(Int, (pair[2] - tolerance) / scale):floor(Int, (pair[2] + tolerance) / scale)

        for stored in get(geometry.buckets, (x, y), ())
            haskey(geometry.points, stored) || continue
            abs(stored[1] - pair[1]) <= tolerance &&
                abs(stored[2] - pair[2]) <= tolerance && return stored
        end
    end
    return pair
end

"""
$(TYPEDSIGNATURES)

Return `a` \\[rad\\] reduced to `[0, 2π)`, matched to a break of `circle` within
1e-12 rad. The circle's center and radius are in \\[m\\].
"""
function key(geometry::Geometry, circle::Circular, a::Real)
    normalized = mod(Float64(a), 2π)
    isapprox(normalized, 2π; rtol = 0, atol = 128eps(Float64)) && (normalized = 0.0)
    for stored in get(geometry.breaks, key(circle.at.x, circle.at.y, circle.r), Float64[])
        separation = abs(stored - normalized)
        min(separation, 2π - separation) <= 1e-12 && return stored
    end
    return normalized
end

"""
$(TYPEDSIGNATURES)

Return the Gmsh point tag at `xy` \\[m\\]. Reuse a drawn coordinate pair when it
matches. New points use `geometry.model.scale` \\[m\\] as their provisional mesh size.
"""
function point!(geometry::Geometry, xy::Tuple{Real, Real})
    pair = key(geometry, xy)
    return get!(geometry.points, pair) do
        scale = geometry.model.scale
        cell = (floor(Int, pair[1] / scale), floor(Int, pair[2] / scale))
        stored = get!(Vector{NTuple{2, Float64}}, geometry.buckets, cell)
        pair in stored || push!(stored, pair)
        tag = gmsh.model.geo.addPoint(pair[1], pair[2], 0.0, Float64(scale))
        geometry.positions[tag] = pair
        return tag
    end
end

"""
$(TYPEDSIGNATURES)

Draw `segment`, whose endpoints are in \\[m\\]. Split it at the registered coordinate pairs
on it: the points drawn before it and the ends of the segments cut before it. A cut end has
the tag of the drawn point that it matches. Return oriented line tags. Reuse each
sorted endpoint pair.
"""
function draw(geometry::Geometry, segment::Segment)
    a, b = segment(0), segment(1)
    p, q = point!(geometry, a), point!(geometry, b)
    dx, dy = b[1] - a[1], b[2] - a[2]
    distance = hypot(dx, dy)
    tolerance = 64eps(max(abs(a[1]), abs(a[2]), abs(b[1]), abs(b[2]), 1.0))
    ordered = Tuple{Float64, Int}[(0.0, p), (1.0, q)]
    scale = geometry.model.scale
    x_bins = range(floor(Int, (min(a[1], b[1]) - tolerance) / scale),
        floor(Int, (max(a[1], b[1]) + tolerance) / scale))
    y_bins = range(floor(Int, (min(a[2], b[2]) - tolerance) / scale),
        floor(Int, (max(a[2], b[2]) + tolerance) / scale))
    bins = length(x_bins) <= length(geometry.buckets) ÷ length(y_bins) ?
           Iterators.product(x_bins, y_bins) : keys(geometry.buckets)
    for (x, y) in bins
        x in x_bins && y in y_bins || continue
        for xy in get(geometry.buckets, (x, y), ())
            px, py = xy[1] - a[1], xy[2] - a[2]
            t = (px * dx + py * dy) / distance^2
            tolerance / distance < t < 1 - tolerance / distance || continue
            abs(px * dy - py * dx) <= tolerance * distance || continue
            tag = point!(geometry, xy)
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

Two arcs that leave a tangent contact on the same side enclose a cusp. An edge of the second
order of span ``θ`` \\[rad\\] on one of them leaves the common tangent by ``θ^3/32``
toward its center, and its chord by ``θ/2``. Gmsh sets the mid node of the edge where the
two halves have equal lengths. It measures a length from differences of the curve over
``10^{-8}`` of its parameter, so on a piece of length ``rθ`` whose coordinates have the
spacing ``ε`` the mid node lies within ``ε/(2\\cdot 10^{-8}\\,rθ)`` of the span from the
middle, and the edge turns by up to twice that part of ``θ``. A piece with
``rθ^3 ≤ 3.2\\cdot 10^{9}\\,ε`` is drawn as its chord when it encloses a cusp at one of
its ends. At each of its ends that another cut circle touches, none of those circles lies
inside this one, and one of them has an arc beside the piece. The piece stays that arc in
`curves`.
"""
function draw(geometry::Geometry, arc::Arc)
    cx, cy, radius = Float64(arc.at.x), Float64(arc.at.y), Float64(arc.r)
    circle = Circular(radius, Placement(cx, cy))
    cut!(geometry, circle, arc.at.φ)
    cut!(geometry, circle, arc.at.φ + arc.span)
    circle_key = key(cx, cy, radius)
    sense = sign(Float64(arc.span))
    distance = abs(Float64(arc.span))
    distances = Float64[0.0, distance]
    for a in geometry.breaks[circle_key]
        offset = mod(sense * (a - Float64(arc.at.φ)), 2π)
        if 1e-12 < offset < distance - 1e-12 &&
           all(existing -> abs(existing - offset) > 1e-12, distances)
            push!(distances, offset)
        end
    end
    sort!(distances)
    angles = Float64(arc.at.φ) .+ sense .* distances
    center_tag = point!(geometry, (cx, cy))
    point_tags = Int[]
    for a in angles
        cosine, sine = cos(a), sin(a)
        isapprox(cosine, 0; rtol = 0, atol = 128eps(Float64)) && (cosine = 0.0)
        isapprox(sine, 0; rtol = 0, atol = 128eps(Float64)) && (sine = 0.0)
        xy = get(geometry.contacts, (circle_key, key(geometry, circle, a)),
            (cx + radius * cosine, cy + radius * sine))
        push!(point_tags, point!(geometry, xy))
    end
    tags = Int[]
    for i in 1:(length(point_tags) - 1)
        p, q = point_tags[i], point_tags[i + 1]
        p == q && continue
        tag = get!(geometry.arcs, (circle_key, minmax(p, q))) do
            θ = angles[i + 1] - angles[i]
            chord = radius * abs(θ)^3 <= 3.2e9 * eps(max(abs(cx), abs(cy)) + radius)
            cusps = 0
            for (a, corner, into) in ((angles[i], p, sense), (angles[i + 1], q, -sense))
                chord || break
                haskey(geometry.contacts, (circle_key, key(geometry, circle, a))) ||
                    continue
                x, y = geometry.positions[corner]
                touching, beside = 0, false
                for ((qx, qy, s), spans) in geometry.spans
                    (qx, qy, s) == circle_key && continue
                    abs(hypot(x - qx, y - qy) - s) <= tolerance(s) || continue
                    other = Circular(s, Placement(qx, qy))
                    istangent(circle, other) || istangent(other, circle) || continue
                    touching += 1
                    chord &= s > radius || hypot(qx - cx, qy - cy) > radius
                    b = atan(y - qy, x - qx)
                    probe = b + sign(into * cos(a - b)) * abs(θ) * radius / 2s
                    beside |= any(spans) do (φ, span)
                        return mod(sign(span) * (probe - φ), 2π) <= abs(span)
                    end
                end
                touching == 0 && continue
                chord &= beside
                cusps += 1
            end
            native = chord && cusps > 0 ? gmsh.model.geo.addLine(p, q) :
                     gmsh.model.geo.addCircleArc(p, center_tag, q)
            geometry.ends[native] = (p, q)
            geometry.curves[native] = Arc(Placement(cx, cy, angles[i]), radius, θ)
            return native
        end
        push!(tags, (p, q) == geometry.ends[tag] ? tag : -tag)
    end
    return tags
end

"""
$(TYPEDSIGNATURES)

Register the corners of `path` in path order, draw its curves, and return its
counterclockwise and clockwise Gmsh loops and oriented curves. Coordinates are in
\\[m\\] and angles in \\[rad\\]. Reuse the loop with the same unsigned curve tags.
"""
function draw(geometry::Geometry, path::AbstractVector{<:Curve})
    corners = [curve(0)
               for (previous, curve) in zip(circshift(path, 1), path)
               if previous isa Segment || curve isa Segment]
    for xy in corners
        point!(geometry, xy)
    end
    tags = reduce(vcat, [draw(geometry, curve) for curve in path]; init = Int[])
    return get!(geometry.loops, sort(abs.(tags))) do
        ccw = gmsh.model.geo.addCurveLoop(tags)
        cw = gmsh.model.geo.addCurveLoop(-reverse(tags))
        return (ccw = ccw, cw = cw, curves = tags)
    end
end

"""
$(TYPEDSIGNATURES)

Register the break `a` \\[rad\\] on `circle`, whose center and radius are in \\[m\\].
Match a break within 1e-12 rad and return its angle \\[rad\\].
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

Register `a` \\[rad\\] on `circle`. Keep `xy` in \\[m\\] as the exact contact.
Keep the first contact recorded at the matched break. Return its angle \\[rad\\].
"""
function cut!(geometry::Geometry, circle::Circular, a::Real, xy::Tuple{Real, Real})
    stored = cut!(geometry, circle, a)
    get!(geometry.contacts, (key(circle.at.x, circle.at.y, circle.r), stored),
        (Float64(xy[1]), Float64(xy[2])))
    return stored
end

"""
$(TYPEDSIGNATURES)

Cut `circle`, whose center and radius are in \\[m\\], at the four quarter turns from
its placement's rotation \\[rad\\].
Return `geometry`.
"""
function cut!(geometry::Geometry, circle::Circular)
    for k in 0:3
        cut!(geometry, circle, Float64(circle.at.φ + k * π / 2))
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circle of `arc` at its ends and at equal parts between them of at most a quarter
turn, and record its span on that circle. The count allows the 1e-12 rad used to match a
break. The center and radius are in \\[m\\], and the start angle and span are in
\\[rad\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, arc::Arc)
    circle = Circular(arc.r, arc.at)
    push!(get!(Vector{NTuple{2, Float64}}, geometry.spans, key(arc.at.x, arc.at.y, arc.r)),
        (Float64(arc.at.φ), Float64(arc.span)))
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
function cut!(geometry::Geometry, segment::Segment)
    scale = geometry.model.scale
    for xy in (segment(0), segment(1))
        pair = key(xy...)
        cell = (floor(Int, pair[1] / scale), floor(Int, pair[2] / scale))
        stored = get!(Vector{NTuple{2, Float64}}, geometry.buckets, cell)
        pair in stored || push!(stored, pair)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circle of `arc` at the angle of the point `xy` \\[m\\] about its center. Where a
break lies within `ε` \\[m\\] of that angle along the circle, leave the circle as it is.
Return `geometry`.
"""
function cut!(geometry::Geometry, arc::Arc, xy::Tuple{Real, Real}, ε::Real)
    a = atan(xy[2] - arc.at.y, xy[1] - arc.at.x)
    breaks = get(geometry.breaks, key(arc.at.x, arc.at.y, arc.r), Float64[])
    any(b -> abs(rem2pi(b - a, RoundNearest)) * arc.r <= ε, breaks) ||
        cut!(geometry, Circular(arc.r, arc.at), a)
    return geometry
end

"""
$(TYPEDSIGNATURES)

Register the point of `segment` nearest to `xy` \\[m\\], unless it lies within `ε`
\\[m\\] of an end. `draw` splits the segment there. Return `geometry`.
"""
function cut!(geometry::Geometry, segment::Segment, xy::Tuple{Real, Real}, ε::Real)
    p = segment(apsides(segment, xy).near)
    min(hypot((p .- segment(0))...), hypot((p .- segment(1))...)) > ε &&
        cut!(geometry, Segment(p, segment(1)))
    return geometry
end

"""
$(TYPEDSIGNATURES)

Return `geometry` unchanged: an elliptic arc has no circle to cut at the point `xy`.
"""
function cut!(geometry::Geometry, ::EllipticArc, xy::Tuple{Real, Real}, ε::Real)
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circles of every curve in `contour` and register the ends of its segments.
Coordinates and radii are in \\[m\\] and angles in \\[rad\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, contour::Contour)
    for path in (contour.outer, contour.holes...), curve in path

        cut!(geometry, curve)
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut the circles of `shape` through its contour. Dimensions and coordinates are in
\\[m\\] and angles in \\[rad\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, shape::AbstractShape)
    return cut!(geometry, Contour(shape))
end

"""
$(TYPEDSIGNATURES)

Cut the contour of `shape` and the contacts of its course of wires.
Cut the contact circle along each free span of its shell before any call to `draw`.
Dimensions and coordinates are in \\[m\\] and angles in \\[rad\\]. Contact points use the
plan's radial placements exactly. Return `geometry`.
"""
function cut!(geometry::Geometry, shape::PerforatedShape)
    cut!(geometry, Contour(shape))
    plan = compartments(shape)
    plan === nothing && return geometry
    cx, cy = plan.center
    inner = Circular(plan.inner_radius, Placement(cx, cy))
    outer = Circular(plan.outer_radius, Placement(cx, cy))
    for (a, wire) in zip(plan.angles, plan.holes)
        outer_xy = Placement(cx, cy, a)((plan.outer_radius, 0.0))
        inner_xy = Placement(cx, cy, a)((plan.inner_radius, 0.0))
        cut!(geometry, outer, a, outer_xy)
        cut!(geometry, inner, a, inner_xy)
        cut!(geometry, wire, a, outer_xy)
        cut!(geometry, wire, a + π, inner_xy)
        cut!(geometry, wire, a + π / 2)
        cut!(geometry, wire, a - π / 2)
    end
    for (start, span) in plan.outer_spans
        cut!(geometry, Arc(Placement(cx, cy, start), plan.outer_radius, span))
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Cut each pair of tangent or intersecting registered circles at their shared contacts.
A pair is tangent when one of its circles is tangent to the other by `istangent`. A circle
is cut at a contact that lies on an arc cut on the other circle, within `tolerance` along
it. A circle with breaks and no arc counts as a full turn. Centers, radii, and contact
coordinates are in \\[m\\]. Return `geometry`.

Circles that cross at a shallow angle give their contact along them far less closely than
across them. Where an outline has a corner at such a contact, a break of one of the circles
lies beside the computed contact. It lies farther than the 1e-12 rad that match a break,
and within `tolerance` along the circle. That corner is the contact, the first circle's
where both have one.
"""
function cut!(geometry::Geometry)
    circles = collect(keys(geometry.breaks))
    for i in eachindex(circles)
        cx, cy, r = circles[i]
        for j in (i + 1):length(circles)
            qx, qy, s = circles[j]
            dx, dy = qx - cx, qy - cy
            distance = hypot(dx, dy)
            distance <= 1e-12 * max(r, s, distance, 1.0) && continue
            p = Circular(r, Placement(cx, cy))
            q = Circular(s, Placement(qx, qy))
            tangent = istangent(p, q) || istangent(q, p)
            tangent || abs(r - s) < distance < r + s || continue
            along = (r^2 - s^2 + distance^2) / (2distance)
            height = tangent ? 0.0 : sqrt(r^2 - along^2)
            ux, uy = dx / distance, dy / distance
            bx, by = cx + along * ux, cy + along * uy
            contacts = tangent ? ((bx, by),) :
                       ((bx - height * uy, by + height * ux),
                (bx + height * uy, by - height * ux))
            for xy in contacts
                for circle in (p, q)
                    a = atan(xy[2] - circle.at.y, xy[1] - circle.at.x)
                    breaks = geometry.breaks[key(circle.at.x, circle.at.y, circle.r)]
                    corner = findfirst(breaks) do stored
                        return 1e-12 < abs(rem2pi(stored - a, RoundNearest)) <=
                               tolerance(circle.r) / circle.r
                    end
                    corner === nothing && continue
                    xy = (circle.at.x + circle.r * cos(breaks[corner]),
                        circle.at.y + circle.r * sin(breaks[corner]))
                    break
                end
                for (circle, other) in ((p, q), (q, p))
                    a = atan(xy[2] - other.at.y, xy[1] - other.at.x)
                    slack = tolerance(other.r) / other.r
                    full = ((0.0, 2π),)
                    spans = get(geometry.spans, key(other.at.x, other.at.y, other.r), full)
                    any(spans) do (φ, span)
                        return mod(sign(span) * (a - φ) + slack, 2π) <=
                               abs(span) + 2slack
                    end || continue
                    cut!(geometry, circle,
                        atan(xy[2] - circle.at.y, xy[1] - circle.at.x), xy)
                end
            end
        end
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Align the breaks of concentric `annuli`. Share their angles in \\[rad\\].
Centers and radii are in \\[m\\]. Return `geometry`.
"""
function cut!(geometry::Geometry, annuli::AbstractVector{<:Tubular})
    groups = Dict{NTuple{2, Float64}, Set{Float64}}()
    for annulus in annuli
        center = key(annulus.at.x, annulus.at.y)
        radii = get!(Set{Float64}, groups, center)
        union!(radii, key(annulus.ri, annulus.ro))
    end
    for (center, radii) in groups
        angles = sort!(unique(reduce(vcat,
            [geometry.breaks[(center..., r)] for r in radii]; init = Float64[])))
        for r in radii, a in angles

            cut!(geometry, Circular(r, Placement(center...)), a)
        end
    end
    return geometry
end

"""
$(TYPEDSIGNATURES)

Return the course plan of `shape`, whose dimensions and coordinates are in \\[m\\]
and angles in \\[rad\\], or `nothing` for a fill without a tangent course.
"""
function compartments(shape::PerforatedShape)::Union{Nothing, NamedTuple}
    return compartments(shape, shape.outer)
end

# A fill whose container is not an annulus has no tangent course.
compartments(::PerforatedShape, ::AbstractShape) = nothing

"""
$(TYPEDSIGNATURES)

Return the course of circular wires tangent to the inner circle of `outer`, or `nothing`
where it has none. Each wire touches the inner circle and the contact circle, and each
cutout touches the contact circle and the outer circle, by `istangent`. The contact circle
is the inner circle of the cutouts. Without cutouts, it is the outer circle when every wire
touches it, else the circle through the outer point of the first wire. Record the center
and inner, contact, and shell radii \\[m\\], the wires and their angles \\[rad\\], and the
shell's free angular spans \\[rad\\].

Order the wires by their angle from the rotation of the outer annulus's placement.
Convert the cutouts of `shape` to `Float64` and calculate their free spans in that frame.
Record the free spans' start angles in the page's frame.
"""
function compartments(shape::PerforatedShape, outer::Tubular)
    isempty(shape.holes) && return nothing
    iszero(outer.ri) && return nothing
    center = (Float64(outer.at.x), Float64(outer.at.y))
    wires = [hole for hole in shape.holes if hole isa Circular]
    cutouts = [hole
               for hole in shape.holes
               if hole isa SectorShaped && iszero(hole.apex) &&
                  iszero(nominal(hole.fillet))]
    length(wires) + length(cutouts) == length(shape.holes) || return nothing
    isempty(wires) && return nothing
    all(wire -> istangent(wire, Circular(outer.ri, outer.at)), wires) || return nothing
    rim = Circular(outer.ro, outer.at)
    contact_radius = if !isempty(cutouts)
        Float64(first(cutouts).ri)
    elseif all(wire -> istangent(wire, rim), wires)
        Float64(outer.ro)
    else
        hypot(Float64(first(wires).at.x) - center[1],
            Float64(first(wires).at.y) - center[2]) + Float64(first(wires).r)
    end
    contact = Circular(contact_radius, outer.at)
    all(wire -> istangent(wire, contact), wires) || return nothing
    all(sector -> istangent(sector, contact) && istangent(sector, rim), cutouts) ||
        return nothing
    φ = Float64(outer.at.φ)
    entries = Tuple{Float64, Circular{Float64}}[]
    for wire in wires
        dx, dy = Float64(wire.at.x) - center[1], Float64(wire.at.y) - center[2]
        start = mod(atan(dy, dx) - φ, 2π)
        isapprox(start, 2π; rtol = 0, atol = 128eps(Float64)) && (start = 0.0)
        push!(entries, (
            start, Circular(Float64(wire.r), convert(Placement{Float64}, wire.at))))
    end
    sectors = [SectorShaped(
                   Float64(sector.ri), Float64(sector.ro), Float64(sector.span), 0.0, 0.0,
                   convert(Placement{Float64}, sector.at)) for sector in cutouts]
    tolerance = 1e-12 * max(Float64(outer.ro), contact_radius, 1.0)
    for sector in sectors
        isapprox(sector.at.x, center[1]; rtol = 0, atol = tolerance) || return nothing
        isapprox(sector.at.y, center[2]; rtol = 0, atol = tolerance) || return nothing
        1e-12 < sector.span < 2π - 1e-12 || return nothing
    end
    shell = contact_radius != Float64(outer.ro)
    spans = NTuple{2, Float64}[]
    if shell
        if isempty(sectors)
            push!(spans, (φ, 2π))
        else
            occupied = NTuple{2, Float64}[]
            for sector in sectors
                a = mod(sector.at.φ - sector.span / 2 - φ, 2π)
                isapprox(a, 2π; rtol = 0, atol = 128eps(Float64)) && (a = 0.0)
                b = a + sector.span
                if b <= 2π + 1e-12
                    push!(occupied, (a, min(b, 2π)))
                else
                    push!(occupied, (a, 2π))
                    push!(occupied, (0.0, b - 2π))
                end
            end
            sort!(occupied; by = first)
            merged = NTuple{2, Float64}[]
            for interval in occupied
                if isempty(merged) || interval[1] > last(merged)[2] + 1e-12
                    push!(merged, interval)
                    continue
                end
                interval[1] < last(merged)[2] - 1e-12 && return nothing
                merged[end] = (last(merged)[1], max(last(merged)[2], interval[2]))
            end
            cursor = 0.0
            for interval in merged
                interval[1] - cursor > 1e-12 &&
                    push!(spans, (φ + cursor, interval[1] - cursor))
                cursor = max(cursor, interval[2])
            end
            2π - cursor > 1e-12 && push!(spans, (φ + cursor, 2π - cursor))
        end
    end
    sort!(entries; by = first)
    if length(entries) > 1
        angles = first.(entries)
        separations = [mod(angles[mod1(i + 1, length(angles))] - angles[i], 2π)
                       for i in eachindex(angles)]
        minimum(separations) > 1e-12 || return nothing
    end
    return (center = center, inner_radius = Float64(outer.ri),
        outer_radius = contact_radius, shell_outer_radius = Float64(outer.ro),
        angles = φ .+ first.(entries), holes = last.(entries), outer_spans = spans)
end

"""
$(TYPEDSIGNATURES)

Build the plane surfaces of `contour`, whose coordinates and radii are in \\[m\\]
and angles in \\[rad\\]. If loops share a point, walk their material boundaries.
Otherwise add plane surfaces with clockwise holes. Return their tags.
"""
function faces!(geometry::Geometry, contour::Contour)
    outer = draw(geometry, contour.outer)
    holes = [draw(geometry, path) for path in contour.holes]
    isempty(holes) && return Int[gmsh.model.geo.addPlaneSurface([outer.ccw])]
    seen = Set{Int}()
    touching = false
    for loop in (outer, holes...)
        points = Set(p for edge in loop.curves for p in geometry.ends[abs(edge)])
        touching |= any(p -> p in seen, points)
        union!(seen, points)
    end
    if !touching
        return Int[gmsh.model.geo.addPlaneSurface([outer.ccw; [hole.cw for hole in holes]])]
    end
    surfaces, outside = walk!(geometry, (outer.curves, (-hole.curves for hole in holes)...))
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

Build the compartments of `shape` when its wires are tangent to its inner circle, followed
by the shell's free sectors. Otherwise build its contour's faces. Dimensions and coordinates
are in \\[m\\] and angles in \\[rad\\]. Return tags of plane surfaces.
"""
function faces!(geometry::Geometry, shape::PerforatedShape)
    plan = compartments(shape)
    plan === nothing && return faces!(geometry, Contour(shape))
    surfaces = Int[]
    cx, cy = plan.center
    for i in eachindex(plan.holes)
        j = mod1(i + 1, length(plan.holes))
        a, b = plan.angles[i], plan.angles[j]
        span = mod(b - a, 2π)
        span <= 1e-12 && (span = 2π)
        wire, next_wire = plan.holes[i], plan.holes[j]
        outer_arc = Arc(Placement(cx, cy, a), plan.outer_radius, span)
        next_at = Placement(next_wire.at.x, next_wire.at.y, b)
        next_wire_arc = Arc(next_at, next_wire.r, -π)
        inner_arc = Arc(Placement(cx, cy, b), plan.inner_radius, -span)
        wire_at = Placement(wire.at.x, wire.at.y, a + π)
        wire_arc = Arc(wire_at, wire.r, -π)
        tags = vcat(draw(geometry, outer_arc), draw(geometry, next_wire_arc),
            draw(geometry, inner_arc), draw(geometry, wire_arc))
        members, outside = walk!(geometry, (tags,))
        isempty(members) && throw(ArgumentError("FEM material has no positive-area face"))
        isempty(outside) || throw(ArgumentError("uncontained FEM material hole"))
        append!(surfaces, members)
    end
    for (a, span) in plan.outer_spans
        sector = SectorShaped(plan.outer_radius, plan.shell_outer_radius, span, 0.0, 0.0,
            Placement(cx, cy, a + span / 2))
        append!(surfaces, faces!(geometry, Contour(sector)))
    end
    return surfaces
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
    a, b = segment(0), segment(1)
    return atan(sign(edge) * (b[2] - a[2]), sign(edge) * (b[1] - a[1]))
end

"""
$(TYPEDSIGNATURES)

Return the direction \\[rad\\] of the chord from the first point of oriented `edge`
to distance `ds` \\[m\\] along its stored `arc`. With sense ``s`` and radius ``r``
\\[m\\], the chord direction is the tangent direction plus ``s\\,ds/(2r)``.
"""
function direction(geometry::Geometry, arc::Arc, edge::Int, ds::Real)
    cx, cy, radius = key(arc.at.x, arc.at.y, arc.r)
    p, q = geometry.ends[abs(edge)]
    a, b = geometry.positions[p], geometry.positions[q]
    orientation = sign((a[1] - cx) * (b[2] - cy) - (a[2] - cy) * (b[1] - cx))
    xy = edge > 0 ? a : b
    sense = sign(edge) * orientation
    return atan(sense * (xy[1] - cx), -sense * (xy[2] - cy)) + sense * ds / (2radius)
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
    xy = geometry.positions[edge > 0 ? p : q]
    start, finish = arc(0), arc(1)
    forward = hypot(xy[1] - start[1], xy[2] - start[2]) <=
              hypot(xy[1] - finish[1], xy[2] - finish[2])
    t = forward ? 0 : 1
    θ = arc.φ0 + t * arc.span
    κ₀ = arc.a * arc.b / (arc.a^2 * sin(θ)^2 + arc.b^2 * cos(θ)^2)^(3 / 2)
    κ = κ₀ / (1 + arc.offset * κ₀)
    sense = forward ? sign(arc.span) : -sign(arc.span)
    return rem2pi(direction(arc, t) + (forward ? 0 : π), RoundNearest) + sense * ds * κ / 2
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
        ds = hypot(b[1] - a[1], b[2] - a[2]) / 64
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
    contours = Dict(i => Contour(paths[i], Vector{Curve{Float64}}[]) for i in outers)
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

Partition `annulus` into four-sided patches at its aligned breaks. Coordinates and radii
are in \\[m\\] and angles in \\[rad\\]. Record each patch's region `i`, surface,
arcs, spokes, corners, and fraction of a revolution. Return tags of plane surfaces.
"""
function patches!(geometry::Geometry, annulus::Tubular, i::Int)
    contour = Contour(annulus)
    outer = reduce(vcat, [draw(geometry, curve) for curve in contour.outer]; init = Int[])
    inner = reduce(vcat, [draw(geometry, curve) for curve in only(contour.holes)]; init = Int[])
    surfaces = Int[]
    for (oc, ic) in zip(outer, inner)
        a, b = geometry.ends[abs(oc)]
        p, q = oc > 0 ? (a, b) : (b, a)
        a, b = geometry.ends[abs(ic)]
        ip, iq = ic > 0 ? (a, b) : (b, a)
        start_tag = only(draw(geometry, Segment(geometry.positions[ip], geometry.positions[p])))
        stop_tag = only(draw(geometry, Segment(geometry.positions[iq], geometry.positions[q])))
        loop = gmsh.model.geo.addCurveLoop([oc, -stop_tag, -ic, start_tag])
        surface = gmsh.model.geo.addPlaneSurface([loop])
        push!(geometry.patches,
            (region = i, surface = surface,
                arcs = (abs(oc), abs(ic)), spokes = (abs(start_tag), abs(stop_tag)),
                corners = (p, q, iq, ip),
                fraction = turn(geometry.curves[abs(oc)]).fraction))
        push!(surfaces, surface)
    end
    return surfaces
end

"""
$(TYPEDSIGNATURES)

Partition the conducting region `i` of `shape` into four-sided strips and a core. The strips
lie between the contour and its `parallel` at the depth ``e`` \\[m\\] inside the metal, the
depth of its region's [`section`](@ref). Each curve of each path of the contour bounds one
strip. Its outer side is the curve's drawn pieces, and its inner side the drawn pieces of
its parallel. Cut each arc parallel at its outline's junction angles, then draw it.
A spoke joins each junction of the contour to the junction of the parallels.

Each strip's loop runs counterclockwise. The parallels bound the core. Record each strip's
region, surface, side curves, spokes, corners and depth ``e``. Return the tags of the strips
and of the core.

# Errors

- Throws `DomainError` at a corner whose interior angle exceeds π, where a path of the
  parallel gains a curve.
"""
function strips!(geometry::Geometry, shape::AbstractShape, i::Int, depth::Real)
    contour = Contour(shape)
    inner = parallel(contour, -depth)
    for (path, innerpath) in
        zip((contour.outer, contour.holes...), (inner.outer, inner.holes...))
        length(innerpath) > length(path) &&
            throw(DomainError(shape,
                "region $i has a reflex corner: the inward parallel of its outline " *
                "gains a curve there, so the outline has no strips"))
    end
    surfaces = Int[]
    loops = Int[]
    for (k, (path, innerpath)) in
        enumerate(zip((contour.outer, contour.holes...), (inner.outer, inner.holes...)))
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
            loop = k == 1 ? [outer; t; -reverse(pieces); -s] :
                   [s; pieces; -t; -reverse(outer)]
            corners = k == 1 ? (p, q, q′, p′) : (p, p′, q′, q)
            surface = gmsh.model.geo.addPlaneSurface([gmsh.model.geo.addCurveLoop(loop)])
            push!(geometry.strips,
                (region = i, surface = surface, curves = (abs.(outer), abs.(pieces)),
                    spokes = (s, t), corners = corners, depth = depth))
            push!(surfaces, surface)
            append!(tags, pieces)
        end
        push!(loops, gmsh.model.geo.addCurveLoop(k == 1 ? tags : -reverse(tags)))
    end
    push!(surfaces, gmsh.model.geo.addPlaneSurface(loops))
    return surfaces
end

"""
$(TYPEDSIGNATURES)

Build the geometry of `model` in an initialized Gmsh session under `options`. Add the model
named by the system's `id` and leave it in the session for the caller to remove. With the
native `ThinLayerStrips` control, passive annuli are drawn as patches. Cut the outlines where
the measurement lines of `geometry.targets` meet them. Embed a bridge in a passive face from
each floating hole that encloses metal of a terminal absent from the holes joined to the
outline of the face. Coordinates and radii are in \\[m\\] and angles in \\[rad\\].
Pass ``segments=segments(τ)`` from the options to the drawing. Return the completed geometry.
"""
function build(::Type{Geometry}, model::FieldModel{T},
        options::ComputationOptions{GmshBackend}) where {T}
    system = model.problem.system
    gmsh.model.add(system.id)
    geometry = Geometry(model, options)
    for region in system.regions
        cut!(geometry, region.shape)
    end
    contours = Contour{T}[Contour(resolve(at, design.outer))
                          for (at, design) in zip(system.placements, system.designs)]
    shapes = Contour{T}[Contour(region.shape) for region in system.regions]
    for contour in contours
        cut!(geometry, contour)
    end
    cut!(geometry)
    conductor = [model.materials[g].conductor for g in model.material]
    strips = options.overrides.ThinLayerStrips == 1
    # The measurement line of each terminal, as the docstring of `Geometry.targets` states.
    radii = T[support(design.outer) for design in system.designs]
    group = collect(eachindex(contours))
    for k in eachindex(contours), l in (k + 1):length(contours)

        a, b = system.placements[k], system.placements[l]
        hypot(a.x - b.x, a.y - b.y) - radii[k] - radii[l] <=
        tolerance(radii[k] + radii[l]) || continue
        group[group .== group[l]] .= group[k]
    end
    low::T = minimum(contour -> -support(contour, 3π / 2), contours) - model.scale
    bounds = cumsum([length(design.regions) for design in system.designs])
    for terminal in system.terminals
        metal = [i for i in terminal.regions if conductor[i]]
        k = searchsortedfirst(bounds, first(metal))
        own = contours[k]
        x::T = (support(own, 0) - support(own, π)) / 2
        top::T = support(own, π / 2)
        line = Segment((x, low), (x, top))
        ε = tolerance(support(own))
        crossings = sort!([(line(1)[2], k);
                           [(line(s)[2], c)
                            for (c, outline) in enumerate(contours)
                            for curve in outline.outer
                            for (s, _, d) in stationary(line, curve) if d <= ε]])
        heights, cables = NTuple{2, Float64}[], Vector{Int}[]
        for (y, c) in crossings
            if !isempty(heights) && y - first(last(heights)) <= ε
                heights[end] = (first(last(heights)), y)
                push!(last(cables), c)
            else
                push!(heights, (y, y))
                push!(cables, [c])
            end
        end
        middles = [(lo + hi) / 2 for (lo, hi) in heights]
        vertices = NTuple{2, Float64}[]
        inside = false
        for i in 1:(length(middles) - 1)
            m = (x, (middles[i] + middles[i + 1]) / 2)
            if m in own
                inside || push!(vertices, (x, middles[i]))
                break
            end
            within = any(outline -> m in outline, contours) ||
                     any(c -> any(e -> group[c] == group[e], cables[i + 1]), cables[i])
            within == inside && continue
            push!(vertices, (x, middles[i]))
            inside = within
        end
        entry = last(vertices)
        near = argmin(point -> hypot((point .- entry)...),
            [curve(apsides(curve, entry).near)
             for i in metal if searchsortedfirst(bounds, i) == k
             for path in (shapes[i].outer, shapes[i].holes...)
             for curve in path])::NTuple{2, Float64}
        push!(vertices, hypot((near .- entry)...) > ε ? near : entry)
        push!(geometry.targets, vertices)
    end
    # A hole of a passive region drawn as faces floats in the face when no chain of holes in
    # contact joins it to the outer path, and then no curve of the CAD leads to it. The metals
    # whose outlines start in a hole or on it give the terminals that it encloses. A floating
    # hole gets a bridge when it encloses a terminal absent from the joined holes. The bridge
    # lies on the ray from the centroid of the outer path through the centroid of the hole, or
    # straight down when the two coincide. It starts where the ray leaves the hole and ends on
    # the next curve of the region.
    owner = zeros(Int, length(system.regions))
    for (t, terminal) in enumerate(system.terminals)
        owner[terminal.regions] .= t
    end
    metals = [(owner[r], first(shapes[r].outer)(0))
              for r in eachindex(shapes) if conductor[r]]
    bridges = Tuple{Int, NTuple{2, Float64}, NTuple{2, Float64}}[]
    for i in eachindex(shapes)
        (conductor[i] || strips && model.layer[i]) && continue
        contour = shapes[i]
        isempty(contour.holes) && continue
        paths = [contour.outer, contour.holes...]
        ε = tolerance(support(contour))
        joined = [1]
        for j in joined, k in eachindex(paths)

            k in joined && continue
            gaps = (d for a in paths[k], b in paths[j] for (_, _, d) in stationary(a, b))
            any(<=(ε), gaps) && push!(joined, k)
        end
        holds = map(paths) do path
            inside = Contour(path, Vector{Curve{T}}[])
            return Set(t
            for (t, xy) in metals
            if xy in inside ||
               any(curve -> hypot((curve(apsides(curve, xy).near) .- xy)...) <= ε, path))
        end
        reached = reduce(union, holds[joined[2:end]]; init = Set{Int}())
        o = centroid(Contour(contour.outer, Vector{Curve{Float64}}[]))
        reach = 4support(contour)
        for k in 2:length(paths)
            (k in joined || issubset(holds[k], reached)) && continue
            c = centroid(Contour(paths[k], Vector{Curve{Float64}}[]))
            u = hypot((c .- o)...) > ε ? (c .- o) ./ hypot((c .- o)...) : (0.0, -1.0)
            ray = Segment(c, c .+ reach .* u)
            crossings = [(s, j) for (j, path) in enumerate(paths) for curve in path
                         for (s, _, d) in stationary(ray, curve) if d <= ε]
            leave = maximum(s for (s, j) in crossings if j == k)
            meet = minimum(s for (s, j) in crossings if s > leave + ε / reach)
            push!(bridges, (i, ray(leave), ray(meet)))
        end
    end
    # The measurement line of a terminal enters and leaves the cables at points of their
    # outlines, and a bridge joins two curves of a region. A break of a circle within the
    # `tolerance` of the point along it is that point.
    ends = [xy for vertices in geometry.targets for xy in vertices[1:(end - 1)]]
    for (_, from, to) in bridges
        push!(ends, from, to)
    end
    for xy in ends,
        contour in [contours; shapes],
        path in (contour.outer, contour.holes...), curve in path
        ε = tolerance(support(contour))
        hypot((curve(apsides(curve, xy).near) .- xy)...) <= ε &&
            cut!(geometry, curve, xy, ε)
    end
    annuli = findall(model.layer)
    if strips
        cut!(geometry, Tubular[system.regions[i].shape for i in annuli])
    end
    for (i, region) in enumerate(system.regions)
        depth = section(model, i, options.overrides).depth
        geometry.surfaces[i] = strips && model.layer[i] ?
                               patches!(geometry, region.shape, i) :
                               conductor[i] && depth > 0 ?
                               strips!(geometry, region.shape, i, depth) :
                               faces!(geometry, region.shape)
    end
    for contour in contours
        push!(geometry.outlines, draw(geometry, contour.outer))
    end
    for (in_air, holes, pockets) in ((true, geometry.holes.air, geometry.pockets.air),
        (false, geometry.holes.earth, geometry.pockets.earth))
        append!(holes,
            [-reverse(outline.curves)
             for (outline, air) in zip(geometry.outlines, model.air)
             if air == in_air])
        points = [Set(p for edge in tags for p in geometry.ends[abs(edge)])
                  for tags in holes]
        any(i -> any(j -> !isdisjoint(points[i], points[j]), 1:(i - 1)),
            eachindex(points)) || continue
        members, outside = walk!(geometry, holes)
        append!(pockets, members)
        empty!(holes)
        append!(holes, outside)
    end
    # Each bridge joins the points of the CAD at its ends, in the face of its region that
    # contains its middle.
    drawn = map(bridges) do (i, from, to)
        a,
        b = (argmin(q -> hypot((q .- xy)...), values(geometry.positions))
        for xy in (from, to))
        return (i, draw(geometry, Segment(a, b)), (from .+ to) ./ 2)
    end
    gmsh.model.geo.synchronize()
    for (i, tags, middle) in drawn
        face = only(filter(s -> gmsh.model.isInside(2, s, [middle..., 0.0]) == 1,
            geometry.surfaces[i]))
        gmsh.model.mesh.embed(1, abs.(tags), 2, face)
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
$(TYPEDSIGNATURES)

Return the mesh parameters of region `i` of `model` under the native `controls`. The
parameters are a named tuple of five numbers:

- `h`, the element size in the region \\[m\\], before `MeshSizeFactor`.
- `width`, the width of the law of its conductor \\[m\\].
- `divisions`, the number of parts of that width in the bulk cap.
- `fraction`, the part of that width that the graded layer can take.
- `depth`, the depth of its strips \\[m\\], zero without strips.

The construction of the region selects the size of a strand or of a region laid alone.
`ConductorThicknessElements` gives the divisions of an annular region. A patched passive
annulus, a region of `model.layer` under `ThinLayerStrips` 1, takes at least the size
``2π r_o/n`` \\[m\\]. That is the arc of one of its ``n = segments(τ)`` segments on its
outer circle ``r_o``, for ``τ`` the `ConductorGeometryTolerance` \\[m\\].
"""
function section(model::FieldModel, i::Integer, controls::NamedTuple)
    region = model.problem.system.regions[i]
    parameters = section(
        region.source.primitive, region.shape, model.construction[i], controls)
    model.layer[i] && controls.ThinLayerStrips == 1 || return parameters
    bound = 2π * region.shape.ro / segments(controls.ConductorGeometryTolerance)
    return merge(parameters, (h = max(parameters.h, bound),))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the perforated primitive `x`: the parameters of its outer,
with the resolved `shape`.
"""
function section(x::PerforatedShape, shape::AbstractShape,
        construction::Union{Strand, Solid}, controls::NamedTuple)
    return section(x.outer, shape, construction, controls)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of an offset by its resolved `shape`.
"""
function section(::Offset, shape::AbstractShape, construction::Union{Strand, Solid},
        controls::NamedTuple)
    return section(shape, shape, construction, controls)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of `offset` with the perforated resolved `shape`, through the
outer of `shape`.
"""
function section(
        offset::Offset, shape::PerforatedShape, construction::Union{Strand, Solid},
        controls::NamedTuple)
    return section(offset, shape, shape.outer, construction, controls)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of an offset fill whose container is the annulus `outer`: the
parameters of the annulus.
"""
function section(::Offset, ::PerforatedShape, outer::Tubular,
        construction::Union{Strand, Solid}, controls::NamedTuple)
    return section(outer, outer, construction, controls)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of an offset fill whose container is the layer `outer`: the
parameters of the layer.
"""
function section(offset::Offset, ::PerforatedShape, outer::PerforatedShape,
        construction::Union{Strand, Solid}, controls::NamedTuple)
    return section(offset, outer, construction, controls)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the round strand `x`, a circle of radius ``r`` \\[m\\]. The
size is ``h = r``, with the width ``r``, five divisions, the fraction ``0.5`` and no strips.
"""
function section(x::Circular, ::AbstractShape, ::Strand, ::NamedTuple)
    return (h = x.r, width = x.r, divisions = 5, fraction = 0.5, depth = zero(x.r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the pressed strand `x`, a round wire of radius ``r`` \\[m\\]
whose resolved `shape` is the outline that its group pressed it into. They are those of the
round strand, with the fraction zero. The outline has corners and shares faces with the
wires beside it, and Gmsh extrudes no layer from it.
"""
function section(x::Circular, ::ArcPolygon, ::Strand, ::NamedTuple)
    return (
        h = x.r, width = x.r, divisions = 5, fraction = zero(x.r), depth = zero(x.r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the round region `x` laid alone, a circle. They are those of
a round strand, with the size ``h = r/5``.
"""
function section(x::Circular, ::AbstractShape, ::Solid, ::NamedTuple)
    return (h = x.r / 5, width = x.r, divisions = 5, fraction = 0.5, depth = zero(x.r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the round strand `x`, an ellipse of radius ``r`` \\[m\\]. The
size is ``h = r``, with the width ``r``, five divisions, the fraction ``0.5`` and no strips.
The radius ``r`` is half the `dimension` of the ellipse: the depth at which its inward
parallel first degenerates, as for a circle.
"""
function section(x::Elliptic, ::AbstractShape, ::Strand, ::NamedTuple)
    r = dimension(x) / 2
    return (h = r, width = r, divisions = 5, fraction = 0.5, depth = zero(r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the round region `x` laid alone, an ellipse. They are those
of a round strand, with the size ``h = r/5``.
"""
function section(x::Elliptic, ::AbstractShape, ::Solid, ::NamedTuple)
    r = dimension(x) / 2
    return (h = r / 5, width = r, divisions = 5, fraction = 0.5, depth = zero(r))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the annular region `x`, with the thickness
``w = dimension(shape)`` \\[m\\] of its resolved `shape`. The size is ``h = w/2``, with the width ``w``,
`ConductorThicknessElements` divisions, the fraction ``0.45`` and no strips.
"""
function section(x::Tubular, shape::AbstractShape, ::Union{Strand, Solid}, controls::NamedTuple)
    w = dimension(shape)
    return (h = w / 2, width = w,
        divisions = controls.ConductorThicknessElements, fraction = 0.45, depth = zero(w))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the layer that `offset` declares, of the thickness
``w = offset.t`` \\[m\\]. The size is ``h = w/2``, with the width ``w``,
`ConductorThicknessElements` divisions, the fraction ``0.45`` and no strips.
"""
function section(
        offset::Offset, ::PerforatedShape, ::AbstractShape, ::Union{Strand, Solid},
        controls::NamedTuple)
    w = offset.t
    return (h = w / 2, width = w,
        divisions = controls.ConductorThicknessElements, fraction = 0.45, depth = zero(w))
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the strip strand `x`, a sector with the sides ``a`` and ``b``
\\[m\\] of the rectangle that it bends. The size is ``h = \\min(a, b)/2``. Its resolved
`shape` gives the width ``d = dimension(shape)`` \\[m\\], with five divisions, the fraction
``0.45`` and strips at the depth ``0.45 d``. The sides are

```math
a = r_o - r_i, \\qquad b = \\varphi (r_o + r_i) / 2,
```

where ``r_o`` and ``r_i`` are the outer and inner radii \\[m\\] and ``\\varphi`` is the
angular span \\[rad\\].
"""
function section(x::SectorShaped, shape::AbstractShape, ::Strand, ::NamedTuple)
    a, b = x.ro - x.ri, x.span * (x.ro + x.ri) / 2
    width = dimension(shape)
    fraction = 0.45
    return (h = min(a, b) / 2, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the strip region `x` laid alone, a sector. They are those of
a strip strand, with the size ``h = \\min(a, b)/5``.
"""
function section(x::SectorShaped, shape::AbstractShape, ::Solid, ::NamedTuple)
    a, b = x.ro - x.ri, x.span * (x.ro + x.ri) / 2
    width = dimension(shape)
    fraction = 0.45
    return (h = min(a, b) / 5, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the strip strand `x`, a rectangle, a polygon or an arc polygon
of `dimension` ``d_x`` \\[m\\]. A rectangle's `dimension` is its smaller side. The size is
``h = d_x/2``. Its resolved `shape` gives the width ``d = dimension(shape)`` \\[m\\], with five
divisions, the fraction ``0.45`` and strips at the depth ``0.45 d``.
"""
function section(
        x::Union{Rectangular, Polygonal, ArcPolygon}, shape::AbstractShape, ::Strand,
        ::NamedTuple)
    d = dimension(x)
    width = dimension(shape)
    fraction = 0.45
    return (h = d / 2, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Return the mesh parameters of the strip region `x` laid alone, a rectangle, a polygon or an
arc polygon. They are those of a strip strand, with the size ``h = d_x/5``.
"""
function section(
        x::Union{Rectangular, Polygonal, ArcPolygon}, shape::AbstractShape, ::Solid,
        ::NamedTuple)
    d = dimension(x)
    width = dimension(shape)
    fraction = 0.45
    return (h = d / 5, width = width,
        divisions = 5, fraction = fraction, depth = fraction * width)
end

"""
$(TYPEDSIGNATURES)

Build the geometry of the cross-section of `model` in the caller's Gmsh session, with
[`build`](@ref). Write it to `input/physical.geo` of the run directory at `path`, as the
frequency-independent physical CAD read by the native sources. Write Gmsh's unrolled
geometry beside it, write each point by its coordinates alone, append the native lists and
physical groups, and remove the unrolled file. Return `path`.

The geometry has no frequency, and one file serves every sample of a run.
Coordinates, radii, thicknesses and arc lengths are in \\[m\\].
Angular fractions are dimensionless, and the angular match is in \\[rad\\].
Numbers use 17 significant digits. Each patch lists the pairs of circular arcs that touch
inside one another at its arcs' ends, the larger first, with both fractions.

Each terminal lists its skin: the curves around its metal, without those around a void. A
void is a part of a passive region that the metal of the terminal encloses alone. It
encloses no current, and no skin forms on its outline. Each conductor region states which
of its curves are of the skin of its terminal.

Each terminal lists the points of its measurement line in \\[m\\] and the point of the CAD at
each of them. It lists the curves of its line inside the cables, those that the line runs
along from their first point and those that it runs the other way.
"""
function make_mesh(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    geometry = build(Geometry, model, options)
    gmsh.model.geo.synchronize()
    system = model.problem.system
    material_surfaces = [Int[] for _ in model.materials]
    for (i, g) in enumerate(model.material)
        append!(material_surfaces[g], geometry.surfaces[i])
    end
    terminal_surfaces = [reduce(vcat, geometry.surfaces[terminal.regions]; init = Int[])
                         for terminal in system.terminals]
    cable_curves = [abs.(outline.curves) for outline in geometry.outlines]
    owner = zeros(Int, length(system.regions))
    for (t, terminal) in enumerate(system.terminals)
        owner[terminal.regions] .= t
    end
    passive_boundaries = [curves([surface])
                          for (i, g) in enumerate(model.material)
                          if !model.materials[g].conductor
                          for surface in geometry.surfaces[i]]
    skins = map(terminal_surfaces) do surfaces
        contour = Set(curves(surfaces))
        voids = reduce(
            vcat, filter(boundary -> issubset(boundary, contour), passive_boundaries);
            init = Int[])
        return setdiff!(contour, voids)
    end
    layers = [(shape = region.shape, curves = curves(geometry.surfaces[i]))
              for (i, region) in enumerate(system.regions)
              if model.layer[i]]
    conductor_boundaries = [curves(geometry.surfaces[i])
                            for i in eachindex(system.regions)
                            if model.materials[model.material[i]].conductor]
    conductor_curves = reduce(vcat, conductor_boundaries; init = Int[])
    layer_boundaries = reduce(vcat, [layer.curves for layer in layers]; init = Int[])
    layer_curves = sort!(setdiff(unique(layer_boundaries), conductor_curves))
    boundaries = map(layer_curves) do edge
        adjacent = filter(layer -> edge in layer.curves, layers)
        shape = first(adjacent).shape
        p = first(geometry.ends[edge])
        xy = geometry.positions[p]
        radius = hypot(xy[1] - shape.at.x, xy[2] - shape.at.y)
        thickness = minimum(dimension(layer.shape) for layer in adjacent)
        points = unique(last.(gmsh.model.getBoundary([(1, edge)], false, false, false)))
        cables = [k - 1 for (k, tags) in enumerate(cable_curves) if edge in tags]
        return (radius = radius, thickness = thickness, points = points,
            cables = cables, fraction = turn(geometry.curves[abs(edge)]).fraction)
    end
    incident = Dict{Int, Vector{Int}}()
    for ((circle, (p, q)), tag) in geometry.arcs
        push!(get!(incident, p, Int[]), tag)
        push!(get!(incident, q, Int[]), tag)
    end
    tangencies = map(geometry.patches) do patch
        entries = NTuple{4, Float64}[]
        for A in patch.arcs, e in geometry.ends[A], N in get(incident, e, Int[])
            N == A && continue
            a = first(geometry.ends[A]) == e ? A : -A
            n = first(geometry.ends[N]) == e ? N : -N
            ds = turn(geometry.curves[A]).length
            δa = direction(geometry, a, ds) - direction(geometry, a, 0)
            δn = direction(geometry, n, ds) - direction(geometry, n, 0)
            Δ = direction(geometry, n, 0) - direction(geometry, a, 0)
            cos(Δ) > 0 && abs(sin(Δ)) <= tolerance(one(sin(Δ))) || continue
            sign(δa) * sign(δn) > 0 || continue
            L, S = abs(δa) < abs(δn) ? (A, N) : (N, A)
            push!(entries, (L, S, turn(geometry.curves[L]).fraction,
                turn(geometry.curves[S]).fraction))
        end
        return entries
    end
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
        boundary_radii = [boundary.radius for boundary in boundaries]
        boundary_thicknesses = [boundary.thickness for boundary in boundaries]
        boundary_fractions = [boundary.fraction for boundary in boundaries]
        for (name, entries) in (
            ("FEMMaterialSurfaces", reduce(vcat, material_surfaces; init = Int[])),
            ("FEMCableCurves", unique(reduce(vcat, cable_curves; init = Int[]))),
            ("FEMLayerBoundaryCurves", layer_curves),
            ("FEMLayerBoundaryRadii", boundary_radii),
            ("FEMLayerBoundaryThicknesses", boundary_thicknesses),
            ("FEMLayerBoundaryFractions", boundary_fractions))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        for (i, patch) in enumerate(geometry.patches)
            for (name, entries) in (("Arcs", patch.arcs), ("Spokes", patch.spokes),
                ("Corners", patch.corners))
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "FEMAnnular", name, "~{", i - 1, "}() = {",
                    join(numbers, ", "), "};")
            end
            println(io, "FEMAnnularSurface~{", i - 1, "} = ", patch.surface, ";")
            println(io, "FEMAnnularRegion~{", i - 1, "} = ", patch.region - 1, ";")
            shape = system.regions[patch.region].shape
            for (name, number) in (("Fraction", patch.fraction), ("Radius", shape.ro),
                ("Thickness", dimension(shape)))
                println(io, "FEMAnnular", name, "~{", i - 1, "} = ",
                    @sprintf("%.17g", Float64(number)), ";")
            end
            for (name, entries) in (
                ("Contacts", [number for pair in tangencies[i] for number in pair[1:2]]),
                ("ContactFractions",
                    [number for pair in tangencies[i] for number in pair[3:4]]))
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "FEMAnnular", name, "~{", i - 1, "}() = {",
                    join(numbers, ", "), "};")
            end
        end
        println(io, "FEMAnnularPatches = ", length(geometry.patches), ";")
        println(io, "FEMAngularMatch = ", @sprintf("%.17g", tolerance(1.0)), ";")
        for (k, strip) in enumerate(geometry.strips)
            println(io, "FEMStripRegion~{", k - 1, "} = ", strip.region - 1, ";")
            println(io, "FEMStripSurface~{", k - 1, "} = ", strip.surface, ";")
            for (name, entries) in
                (("OuterCurves", strip.curves[1]), ("InnerCurves", strip.curves[2]),
                ("InnerLengths",
                    [turn(geometry.curves[c]).length for c in strip.curves[2]]),
                ("Spokes", strip.spokes), ("Corners", strip.corners))
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(
                    io, "FEMStrip", name, "~{", k - 1, "}() = {", join(numbers, ", "), "};")
            end
        end
        println(io, "FEMStrips = ", length(geometry.strips), ";")
        for (i, boundary) in enumerate(boundaries)
            lists = (("Points", boundary.points), ("Cables", boundary.cables))
            for (name, entries) in lists
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "FEMLayerBoundary", name, "~{", i - 1, "}() = {",
                    join(numbers, ", "), "};")
            end
        end
        for (medium, holes, pockets) in (("Air", geometry.holes.air, geometry.pockets.air),
            ("Earth", geometry.holes.earth, geometry.pockets.earth))
            println(io, "FEM", medium, "Holes() = {};")
            for tags in holes
                println(io, "FEMHole = newll; Curve Loop(FEMHole) = {", join(tags, ","), "};")
                println(io, "FEM", medium, "Holes() += {FEMHole};")
            end
            numbers = [@sprintf("%.17g", Float64(number)) for number in pockets]
            println(io, "FEM", medium, "Pockets() = {", join(numbers, ", "), "};")
        end
        for (k, tags) in enumerate(cable_curves)
            numbers = [@sprintf("%.17g", Float64(number)) for number in tags]
            println(io, "FEMCableCurves~{", k - 1, "}() = {", join(numbers, ", "), "};")
            name = @sprintf("LCM/cable_contour/%04d/%s", k, system.designs[k].id)
            escaped = replace(name, '\\' => "\\\\", '"' => "\\\"")
            println(io, "Physical Curve(\"", escaped, "\",", TAGS.cable_contour_base + k,
                ") = {", join(tags, ","), "};")
        end
        # The cables in contact around a pocket of earth form a group, with the cables around every
        # pocket that shares a cable with it. The outlines of the cables of a group are one physical
        # curve, numbered by the first cable of the group.
        group = collect(eachindex(cable_curves))
        for pocket in geometry.pockets.earth
            edges = abs.(last.(gmsh.model.getBoundary([(2, pocket)], false, false, false)))
            cables = findall(tags -> !isdisjoint(tags, edges), cable_curves)
            for k in cables
                group[group .== group[k]] .= group[first(cables)]
            end
        end
        for k in unique(group)
            cables = findall(==(k), group)
            length(cables) > 1 || continue
            println(io, "Physical Curve(\"", @sprintf("LCM/contact/%04d", k), "\",",
                TAGS.contact_base + k, ") = {",
                join(reduce(vcat, cable_curves[cables]), ","), "};")
        end
        # The point of the CAD at each point of the measurement lines, 0 where there is none.
        for (t, vertices) in enumerate(geometry.targets)
            tags = map(vertices) do xy
                tag = argmin(p -> hypot((geometry.positions[p] .- xy)...),
                    collect(keys(geometry.positions)))
                hypot((geometry.positions[tag] .- xy)...) <= tolerance(model.scale) ?
                tag : 0
            end
            println(io, "FEMTargetPoints~{", t - 1, "}() = {", join(tags, ", "), "};")
            for (name, coordinate) in (("FEMTargetX", 1), ("FEMTargetY", 2))
                numbers = [@sprintf("%.17g", point[coordinate]) for point in vertices]
                println(io, name, "~{", t - 1, "}() = {", join(numbers, ", "), "};")
            end
        end
        # Inside the cables the line of a terminal is the shortest chain of curves of the CAD
        # from each point where it enters a cable to the point where it leaves it, and from the
        # last to the metal of the terminal. The field E + grad(p) has no tangential component
        # on the contour of a terminal, where v and p have one coefficient each: the chain
        # crosses a metal from any point of its contour to any other at no length. A curve is
        # along the line when the chain runs from its first point to its last.
        contours = [Set(p for edge in curves(surfaces) for p in geometry.ends[edge])
                    for surfaces in terminal_surfaces]
        adjacent = Dict{Int, Vector{Tuple{Int, Int, Float64}}}()
        for (edge, (p, q)) in geometry.ends
            ds = turn(geometry.curves[edge]).length
            push!(get!(adjacent, p, Tuple{Int, Int, Float64}[]), (edge, q, ds))
            push!(get!(adjacent, q, Tuple{Int, Int, Float64}[]), (-edge, p, ds))
        end
        metals = Dict{Int, Vector{Int}}()
        for (s, points) in enumerate(contours), p in points

            push!(get!(metals, p, Int[]), s)
        end
        for (t, vertices) in enumerate(geometry.targets)
            sense = Dict{Int, Int}()
            for k in 1:2:(length(vertices) - 1)
                final = k + 1 == length(vertices)
                from,
                to = map(vertices[k:(k + 1)]) do xy
                    tag = argmin(p -> hypot((geometry.positions[p] .- xy)...),
                        collect(keys(geometry.positions)))
                    return hypot((geometry.positions[tag] .- xy)...) <=
                           tolerance(model.scale) ? tag : 0
                end
                (from == 0 || to == 0 && !final) && throw(ArgumentError(
                    "the measurement line of terminal $t meets an outline at no point of the CAD"))
                distance = Dict(from => 0.0)
                via = Dict{Int, NTuple{2, Int}}()
                done = Set{Int}()
                spread = Set{Int}()
                p = from
                while !(final ? p in contours[t] : p == to)
                    push!(done, p)
                    steps = copy(get(adjacent, p, Tuple{Int, Int, Float64}[]))
                    for s in get(metals, p, Int[])
                        s in spread && continue
                        push!(spread, s)
                        append!(steps, [(0, q, 0.0) for q in contours[s]])
                    end
                    for (edge, q, ds) in steps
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
            for (name, s) in (("Along", 1), ("Against", -1))
                println(io, "FEMTarget", name, "~{", t - 1, "}() = {",
                    join(sort!([edge for (edge, n) in sense if n == s]), ", "), "};")
            end
        end
        for (i, surfaces) in enumerate(geometry.surfaces)
            edges = curves(surfaces)
            dimtags = [(1, edge) for edge in edges]
            tags = unique(last.(gmsh.model.getBoundary(dimtags, false, false, false)))
            lists = (("Surfaces", surfaces), ("Curves", edges), ("Points", tags))
            for (name, entries) in lists
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "FEMRegion", name, "~{", i - 1, "}() = {",
                    join(numbers, ", "), "};")
            end
            material = model.material[i]
            conductor = model.materials[material].conductor
            println(io, "FEMPassive~{", i - 1, "} = ", Int(!conductor), ";")
            println(io, "FEMConductor~{", i - 1, "} = ", Int(conductor), ";")
            conductor || continue
            println(io, "FEMConductorMaterial~{", i - 1, "} = ", material, ";")
            owned = [strip for strip in geometry.strips if strip.region == i]
            println(io, "FEMConductorStrips~{", i - 1, "} = ", length(owned), ";")
            if !isempty(owned)
                println(io, "FEMStripDepth~{", i - 1, "} = ",
                    @sprintf("%.17g", first(owned).depth), ";")
            end
            arcs = [turn(geometry.curves[abs(edge)]) for edge in edges]
            thicknesses = map(edges) do edge
                thickness = Inf
                for layer in layers
                    edge in layer.curves || continue
                    thickness = min(thickness, dimension(layer.shape))
                end
                return isfinite(thickness) ? thickness : 0.0
            end
            for (name, entries) in (("ArcLengths", [arc.length for arc in arcs]),
                ("ArcFractions", [arc.fraction for arc in arcs]),
                ("LayerThickness", thicknesses),
                ("Skin", [edge in skins[owner[i]] for edge in edges]),
                ("BulkSurfaces", setdiff(surfaces, [strip.surface for strip in owned])))
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "FEMConductor", name, "~{", i - 1, "}() = {",
                    join(numbers, ", "), "};")
            end
        end
        for (g, material) in enumerate(model.materials)
            escaped = replace(material.name, '\\' => "\\\\", '"' => "\\\"")
            println(io, "Physical Surface(\"", escaped, "\",", material.tag, ") = {",
                join(material_surfaces[g], ","), "};")
        end
        conductor = Int[]
        passive = Int[]
        for (g, material) in enumerate(model.materials)
            append!(material.conductor ? conductor : passive, material_surfaces[g])
        end
        for (tag, name, entities) in
            ((TAGS.conductors, "LCM/domain/conductors", conductor),
            (TAGS.passive, "LCM/domain/passive_cable_media", passive))
            isempty(entities) && continue
            println(io, "Physical Surface(\"", name, "\",", tag, ") = {",
                join(entities, ","), "};")
        end
        for (t, skin) in enumerate(skins)
            println(
                io, "FEMTerminalSkin~{", t - 1, "}() = {", join(sort!(collect(skin)), ", "),
                "};")
            println(io, "FEMTerminalSkinLength~{", t - 1, "} = ",
                @sprintf("%.17g",
                    maximum(turn(geometry.curves[edge]).length for edge in skin)),
                ";")
        end
        for (t, surfaces) in enumerate(terminal_surfaces)
            groups = (
                ("Surface", TAGS.terminal_base + t,
                    @sprintf("LCM/terminal/%04d/%s", t, system.terminals[t].label), surfaces),
                ("Curve", TAGS.terminal_contour_base + t,
                    @sprintf("LCM/terminal_contour/%04d", t), curves(surfaces)))
            for (entity, tag, name, entities) in groups
                escaped = replace(name, '\\' => "\\\\", '"' => "\\\"")
                println(io, "Physical ", entity, "(\"", escaped, "\",", tag, ") = {",
                    join(entities, ","), "};")
            end
        end
        return
    end
    rm(raw)
    return path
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
    center = point!(geometry, (arc.at.x, arc.at.y))
    major = point!(geometry, arc.at(arc.a >= arc.b ? (arc.a, 0) : (0, arc.b)))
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
                α₁ = direction(curve, 0) - sign(curve.span) * π / 2
                Δα = sign(curve.span) * 2π * turn(curve).fraction
                m = max(2, ceil(Int, geometry.segments * turn(curve).fraction))
                points = [p]
                for j in 1:(m - 1)
                    push!(points, point!(geometry, curve(apsides(curve, α₁ + j * Δα / m).near)))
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
function cut!(geometry::Geometry, ::EllipticArc)
    return geometry
end
