
function Base.reverse(C::Contour{T}) where {T}
    Contour{T}([Curve{T}[reverse(c) for c in reverse(p)] for p in C.paths])
end

"""
$(TYPEDSIGNATURES)

Return the unit tangent of the curve `c` at the parameter `t`, a complex number of modulus 1
in the sense in which `c` runs.
"""
direction(c::Curve, t::Real) = sign(derivative(c, t))
# The signed radius of curvature, positive where the curve turns left.
radius(c::Arc, t) = sign(c.span) * c.r
function radius(c::EllipticArc, t)
    θ = c.φ0 + t * c.span
    sign(c.span) * (hypot(c.a * sin(θ), c.b * cos(θ))^3 / (c.a * c.b) + c.offset)
end

"""
$(TYPEDSIGNATURES)

Return the parameter of the round curve `c` where its unit tangent is the unit complex number
`u`, as `parameter(c, θ)` reads the angle ``θ`` of that point. There the normal that points
away from the center is ``n=-i\\,u\\,\\mathrm{sign}(span)``. Of an arc, ``θ`` is the angle of
``n``. Of an elliptic arc, with ``n=e^{iψ}`` in the frame of its ellipse, ``θ`` is the
parametric angle ``\\operatorname{atan}(b\\sin ψ, a\\cos ψ)``.
"""
function parameter(c::Arc, u::Complex)
    parameter(c, angle(-im * u * sign(c.span)))
end
function parameter(c::EllipticArc, u::Complex)
    n = -im * u * sign(c.span) * cis(-c.at.φ)
    parameter(c, atan(c.b * imag(n), c.a * real(n)))
end

# The parameter of the point of the whole line, circle or ellipse of c nearest z.
foot(c::Segment, z) = (v = derivative(c, 0); real(conj(v) * (z - c(0))) / abs2(v))
foot(c::Arc, z) = parameter(c, angle(z - c.at(0)))
function foot(c::EllipticArc{T}, z) where {T}
    s = copysign(2T(π), c.span)
    whole = EllipticArc{T}(c.at, c.a, c.b, c.φ0, s, c.offset)
    apsides(whole, z).near * s / c.span
end

# The height of z above that line, circle or ellipse, its signed distance positive on its
# left, and its gradient.
function height(c, z)
    t = foot(c, z)
    n = im * direction(c, t)
    (real(conj(n) * (z - c(t))), n)
end

# The zeros of f between knots where it is monotone. Each call of f gives its value and its
# slope.
function zeros_of(f, knots, T)
    found = T[]
    for k in 1:(length(knots) - 1)
        lo, hi = knots[k], knots[k + 1]
        l, h = nominal(f(lo)[1]), nominal(f(hi)[1])
        hi > lo && l * h <= 0 || continue
        x = iszero(l) ? lo : iszero(h) ? hi : (lo + hi) / 2
        # The parameter runs over [0, 2]: a step of two spacings of the floats at one is all
        # it resolves. The bracket loses a float at every step, which bounds the steps.
        while true
            v, slope = nominal.(f(x))
            iszero(v) && break
            v * l > 0 ? (lo = x) : (hi = x)
            y = x - v / slope
            y = lo < y < hi ? y : (lo + hi) / 2
            abs(y - x) <= 2eps(1.0) && break
            x = y
        end
        v, slope = f(x)
        push!(found, iszero(nominal(slope)) || isnan(nominal(slope)) ? T(x) :
                     x - (v - nominal(v)) / slope)
    end
    found
end

# The nearest and farthest points of c from m, among its ends and the feet of the normals
# through m. Over sin θ cos θ the condition f is monotone between the quadrant ends and the
# angles ϑ. A foot within rounding of a knot may leave the sign of f the same across its
# interval. Each knot gives a candidate too, after one step, for such a foot. The angle is
# in half turns, where the sine and cosine of the quadrant ends are exact.
function apsides(c::EllipticArc{T}, m::Complex) where {T}
    a, b, e = c.a, c.b, c.b^2 - c.a^2
    x, y = reim(cis(-c.at.φ) * (c.at(0) - m))
    f(u) = ((s, q) = sincospi(u);
        (e * s * q - a * x * s + b * y * q, π * (e * (q^2 - s^2) - a * x * q - b * y * s)))
    R = typeof(f(0.0)[1])
    X, Y = nominal(a * x / e), nominal(-b * y / e)
    ϑ = iszero(Y) ? acos(clamp(X, -1, 1)) :
        iszero(X) ? asin(clamp(Y, -1, 1)) : atan(cbrt(Y / X))
    ϑ′ = iszero(Y) ? -ϑ : iszero(X) ? π - ϑ : ϑ + π
    knots = sort!([0, 0.5, 1, 1.5, 2, mod(ϑ / π, 2), mod(ϑ′ / π, 2)])
    ts = R[0, 1]
    for u in
        [zeros_of(f, knots, R); [u - v / slope for u in knots for (v, slope) in (f(u),)]]
        t = parameter(c, π * u)
        nominal(t) <= 1 && push!(ts, t)
    end
    return (near = argmin(t -> nominal(abs(c(t) - m)), ts),
        far = argmax(t -> nominal(abs(c(t) - m)), ts))
end

# The pairs (s, t) with a normal in common, on the whole line, circle or ellipse of each.
function normals(a::Segment, b::Segment)
    sine = imag(conj(direction(a, 0)) * direction(b, 0))
    [(s, foot(b, a(s))) for s in middles(a, b) if abs(nominal(sine)) <= tolerance(1.0)]
end
function normals(a::Round, b::Segment)
    [(s, foot(b, a(s))) for u in (1, -1) for s in (parameter(a, u * direction(b, 0)),)]
end
function normals(a::Arc, b::Arc)
    w = im * (b.at(0) - a.at(0))        # square to the line of centres
    # One centre, within the rounding of two placed points: two products and two sums in
    # each coordinate.
    nominal(abs(w)) <= 8eps(nominal(abs(a(0)) + a.r)) &&
        return [(s, foot(b, a(s))) for s in middles(a, b)]
    vec([(parameter(a, u), parameter(b, v)) for u in (w, -w), v in (w, -w)])
end
function normals(a::Round{S}, b::Round{T}) where {S, T}
    R = promote_type(S, T)
    found = Tuple{R, R}[]
    for side in (1, -1)
        partner(s) = parameter(b, side * direction(a, s))
        function f(s)
            u, t = direction(a, s), partner(s)
            chord = b(t) - a(s)
            (real(conj(u) * chord),
                (side * radius(b, t) - radius(a, s) + real(conj(im * u) * chord)) *
                abs(derivative(a, s)) / radius(a, s))
        end
        # Knots at every sixteenth of a revolution of the span of each curve.
        ka,
        kb = (range(0.0, 1.0; length = 1 + ceil(Int, nominal(abs(c.span)) * 8 / π)) for c in
                                                                                        (
            a, b))
        knots = sort!([ka;
                       filter(<(1), [nominal(parameter(a, side * direction(b, t)))
                                     for t in kb])])
        scale = maximum(x -> nominal(abs(a(x))), (0, 1)) + nominal(abs(radius(a, 0)))
        # At one distance all along: the chord is square to the tangent at every knot,
        # within the rounding of its two ends and of the tangent.
        roots = all(s -> abs(nominal(f(s)[1])) <= 16eps(scale), knots) ? middles(a, b) :
                zeros_of(f, sort!([knots; zeros_of(s -> (f(s)[2], NaN), knots, Float64)]), R)
        append!(found, [(s, partner(s)) for s in roots])
    end
    found
end
# Curves at one distance all along: the middles of the stretches between their ends.
function middles(a::Curve{S}, b::Curve{T}) where {S, T}
    cuts = sort!(promote_type(S, T)[0, 1, (apsides(a, b(e)).near for e in (0, 1))...]; by = nominal)
    [(cuts[k] + cuts[k + 1]) / 2 for k in 1:3]
end

"""
$(TYPEDSIGNATURES)

Return the triples `(s, t, d)` of the parameters `s` of `a` and `t` of `b` at which the
distance ``d=|b(t)-a(s)|`` \\[m\\] is stationary, the ends of either curve included: the
pairs with a common normal, the points where `a` crosses `b`, at ``d=0``, and the point of
each curve nearest to an end of the other. The least distance of the two curves is the least
`d`. Two curves at one distance all along give the middles of the stretches between their
ends.
"""
function stationary(a::Curve{S}, b::Curve{T}) where {S, T}
    R = promote_type(S, T)
    common = normals(a, b)
    found = Tuple{R, R, R}[(s, t, abs(b(t) - a(s))) for (s, t) in common]
    knots = sort!(Float64[0, 1, filter(s -> 0 < s < 1, nominal.(first.(common)))..., folds(
        a, b)...])
    f(s) = ((d, n) = height(b, a(s)); (d, real(conj(n) * derivative(a, s))))
    append!(found, [(s, foot(b, a(s)), zero(R)) for s in zeros_of(f, knots, R)])
    for e in (zero(R), one(R)),
        (s, t) in ((e, apsides(b, a(e)).near), (apsides(a, b(e)).near, e))

        push!(found, (s, t, abs(b(t) - a(s))))
    end
    filter!(((s, t, d),) -> 0 <= nominal(s) <= 1 && 0 <= nominal(t) <= 1, found)
end
stationary(a::Segment, b::Round) = [(s, t, d) for (t, s, d) in stationary(b, a)]
stationary(a::Arc, b::EllipticArc) = [(s, t, d) for (t, s, d) in stationary(b, a)]
# Where the signed distance from b along a is not smooth and no common normal lies: on the
# long axis of an ellipse. That from a line is smooth, and that from a circle has its kink
# at a common normal.
folds(a, b::Union{Segment, Arc}) = Float64[]
function folds(a, b::EllipticArc)
    c = b.at(0)
    w = cis(b.at.φ) * (nominal(b.a) >= nominal(b.b) ? b.a : im * b.b)
    axis = Segment(c - w, c + w)
    nominal.(first.(stationary(a, axis)))
end

# The point z where the lines real(conj(m) z) = p and real(conj(n) z) = q cross.
crossing(m, p, n, q) = im * (q * m - p * n) / imag(conj(m) * n)

# The turn at the joint of a and b, left positive, and none where they are tangent.
function bend(a, b)
    τ = angle(conj(direction(a, 1)) * direction(b, 0))
    istangent(a, b) ? zero(τ) : τ
end

# The smallest circle that osculates c from its left.
circle(c::Segment{T}) where {T} = (r = T(Inf), z = c(0))
circle(c::Arc{T}) where {T} = (r = nominal(c.span) > 0 ? c.r : T(Inf), z = c.at(0))
# The radius of curvature of an elliptic arc is least at an end or where the arc passes an
# end of an axis.
function circle(c::EllipticArc{T}) where {T}
    ts = (0.0, 1.0, ntuple(k -> Float64(nominal(parameter(c, (k - 1) * π / 2))), 4)...)
    t = argmin(t -> t <= 1 ? nominal(sign(c.span) * radius(c, t)) : Inf, ts)
    r = radius(c, t)
    (r = nominal(c.span) > 0 ? r : T(Inf), z = c(t) + im * direction(c, t) * r)
end

"""
$(TYPEDSIGNATURES)

Return the distance across the metal of `curve`, the metal on its left \\[m\\]: twice the
least radius of curvature of the curve where it turns toward its left, where its inward
parallel degenerates first. It is infinite for a segment and for a curve that turns away.
An arc has its radius. An elliptic arc with the normal offset ``d`` has the radius
``ρ(θ)+d``, with ``ρ(θ)=(a^2\\sin^2θ+b^2\\cos^2θ)^{3/2}/(ab)``, least at an end of the arc or
where the arc passes an end of an axis.
"""
dimension(curve::Curve) = 2circle(curve).r

# The circle that touches c where its parallel vanishes between those of its neighbours a
# and b.
function circle(a::Curve{T}, c::Curve{T}, b::Curve{T}) where {T}
    z, r, h = c(0.5), zero(T), Inf
    function side(x, e, τ, z, r)
        nominal(τ) > 0 && return ((d, n) = height(x, z); (n, r - d, 1))
        u = direction(c, e)
        (u, -real(conj(u) * (z - c(e))), 0)
    end
    # Newton's steps, as long as each is shorter than the one before.
    while true
        d, n = height(c, z)
        (m₁, p₁, k₁),
        (m₂, p₂, k₂) = side(a, 0, bend(a, c), z, r), side(b, 1, bend(c, b), z, r)
        δ = crossing(m₁ - k₁ * n, p₁ - k₁ * (r - d), m₂ - k₂ * n, p₂ - k₂ * (r - d))
        isfinite(nominal(abs(δ))) || return (r = T(Inf), z = z)
        nominal(abs(δ)) < h || break
        r += real(conj(n) * δ) - (r - d)
        z += δ
        h = nominal(abs(δ))
    end
    (r = nominal(r) > 0 ? r : T(Inf), z = z)
end

"""
$(TYPEDSIGNATURES)

Return the distance across the region of `C`, on the left of its curves \\[m\\]: the diameter
of the smallest circle inscribed in the region that touches its boundary where an inward
parallel degenerates. The candidates are the osculating circle of each curve, the circle that
touches a curve and its two neighbours, and the circle on the chord of each stationary pair
of curves that are not adjacent. The distance is zero where two curves that are not adjacent
meet, and infinite where no candidate lies in the region.
"""
function dimension(C::Contour{T}) where {T}
    curves = reduce(vcat, C.paths)
    next = reduce(vcat,
        [[(k + 1):(k + length(p) - 1); k]
         for (p, k) in zip(C.paths, cumsum([1; length.(C.paths[1:(end - 1)])]))])
    # Two lengths of the contour are equal within the rounding of a foot, a difference and a
    # modulus, each a few spacings of the floats at the scale of its points and its
    # tangents.
    slack = 64eps(maximum(c -> nominal(abs(c(0)) + abs(derivative(c, 0))), curves))
    touching = [(circle(c)..., i, i) for (i, c) in enumerate(curves)]
    for (i, j) in enumerate(next)
        k = next[j]
        a, c, b = curves[i], curves[j], curves[k]
        l, m = nominal(bend(a, c)) > 0, nominal(bend(c, b)) > 0
        (l || m) && push!(touching, (circle(a, c, b)..., l ? i : j, m ? k : j))
    end
    for i in eachindex(curves), j in 1:(i - 1)

        for (s, t, d) in stationary(curves[i], curves[j])
            if nominal(d) <= slack
                next[i] == j || next[j] == i || return zero(T)
            else
                push!(touching, (d / 2, (curves[i](s) + curves[j](t)) / 2, i, j))
            end
        end
    end
    filter!(x -> isfinite(nominal(x[1])), touching)
    sort!(touching; by = x -> nominal(x[1]))
    k = findfirst(touching) do (r, z, i, j)
        nominal(max(distance(curves[i], z), distance(curves[j], z))) <=
        nominal(r) + slack &&
            all(c -> nominal(distance(c, z)) >= nominal(r) - slack, curves) && z in C
    end
    k === nothing ? T(Inf) : 2touching[k][1]
end

# The end of the parallel of a and the start of that of b, at the distance d to the right.
function joint(a, b, d)
    nominal(bend(a, b) * d) < 0 || return (parallel(a, d)(1), parallel(b, d)(0))
    z, h = a(1), Inf
    # Newton's steps, as long as each is shorter than the one before.
    while true
        (p, m), (q, n) = height(a, z), height(b, z)
        δ = crossing(m, -d - p, n, -d - q)
        nominal(abs(δ)) < h || break
        z += δ
        h = nominal(abs(δ))
    end
    (z, z)
end

"""
$(TYPEDSIGNATURES)

Return the parallel of the contour `C` at the distance `d` \\[m\\], positive outward from the
region on the left of its curves and negative into it. Each curve becomes its parallel, cut
where it meets the parallels of its neighbours. At a joint where the path turns away from the
side of the parallel, an arc of radius ``|d|`` about the joint joins the two parallels.

# Errors

- Throws `DomainError` when ``|d|`` reaches half the distance across on the side of the
  parallel, where the parallel has degenerated.
"""
function parallel(C::Contour{T}, d::Real) where {T}
    across = dimension(nominal(d) < 0 ? C : reverse(C))
    nominal(abs(d)) < nominal(across) / 2 ||
        throw(DomainError(d, "the parallel at $d m has degenerated: the distance across is $across m"))
    R = promote_type(T, typeof(d))
    Contour(map(C.paths) do p
        n = length(p)
        joints = [joint(p[k], p[mod1(k + 1, n)], d) for k in 1:n]
        path = Curve{R}[]
        for k in 1:n
            c = parallel(p[k], d)
            ends = (joints[mod1(k - 1, n)][2], joints[k][1])
            push!(path, n == 1 ? c : c((apsides(c, z).near for z in ends)...))
            τ = bend(p[k], p[mod1(k + 1, n)])
            if nominal(τ * d) > 0
                w = joints[k][1] - p[k](1)
                push!(path, Arc(Placement(p[k](1), angle(w)), abs(d), τ))
            end
        end
        path
    end)
end
