"""
$(TYPEDSIGNATURES)

Return the derivative `(dx/dt, dy/dt)` of the curve position, in \\[m\\],
with respect to the dimensionless parameter `t`.
For a segment this is the endpoint difference. For a circular arc it is the
rotated vector ``r\\,span(-\\sin θ,\\cos θ)``, where ``θ=t\\,span``.
For an elliptic arc it is the rotated vector

```math
span\\left(1+\\frac{d ab}{ρ^3}\\right)(-a\\sin θ,b\\cos θ),
\\qquad ρ=\\sqrt{a^2\\sin^2 θ+b^2\\cos^2 θ},
```

where ``θ=φ0+t\\,span``, ``a,b`` are semi-axes \\[m\\], ``d`` is the normal
offset \\[m\\], and ``span`` and ``φ0`` are angles \\[rad\\].
"""
function derivative(curve::Segment, t::Real)
    return curve.q - curve.p
end

function derivative(curve::Arc, t::Real)
    return im * curve.r * curve.span * cis(curve.at.φ + t * curve.span)
end

function derivative(curve::EllipticArc, t::Real)
    sine, cosine = sincos(curve.φ0 + t * curve.span)
    v = complex(-curve.a * sine, curve.b * cosine)
    return curve.span * (1 + curve.offset * curve.a * curve.b / abs(v)^3) * v *
           cis(curve.at.φ)
end

"""
$(TYPEDEF)

Represent the logarithmic energy of two regions,

```math
I = \\int\\int \\log\\frac{1}{|x-y|}\\,dμ_A(x)\\,dμ_B(y),
```

with ``μ`` the uniform unit measure of a region, or the unit mass of a point. Their geometric
mean distance is ``\\log g = -I`` [grover1981inductance](@cite). A region is given by its
[`Contour`](@ref), or by a shape of the data model. A curve `B` stands for its term in the
boundary form of the integral over its region's area. With a curve `A`, it is the term of the
two curves in the double contour form. With a round region `A`, it is the term of its measure
against the curve.

[`integrate`](@ref) evaluates it, with the controls of [`defaults`](@ref) and the data of
each region that [`initialize_buffers`](@ref) prepared.

$(TYPEDFIELDS)
"""
struct LogEnergyIntegral{P, Q}
    "First region, point or curve."
    A::P
    "Second region or curve."
    B::Q
end

# The Gauss rule of order 32 on (0, 1). It costs 72 µs to build, and is built once.
const RULE = let (x, w) = QuadGK.gauss(32)
    ((x .+ 1) ./ 2, w ./ 2)
end

"""
$(TYPEDSIGNATURES)

Return the controls of [`LogEnergyIntegral`](@ref).

# Returns

- `rule`: Gauss nodes and weights on (0, 1), of order 32.
- `order`: the degree of the moment series, 62, the highest whose moments the rule
  integrates exactly on a segment.
- `atol`: the bound on the remainder of the series, in ``\\log g``, within which the series
  is taken, and beyond which the double contour form.
"""
defaults(::Type{LogEnergyIntegral}) = (rule = RULE, order = 62, atol = 1e-11)

"""
    integrate(f, curve, t₀, section)

Return ``\\int_0^1 f(c(t), c'(t))\\,dt`` along `curve` by the rule of `section`, on each side
of the parameter `t₀`, graded toward it by ``t = t_0 ± L v^3``. A side is empty where `t₀` is
an end. On an arc each node is one rotation of the point at `t₀` about the center, and the
tangent is the radius turned by a right angle.
"""
function integrate(f, c::Curve, t₀::Real, section)
    v, w = section.rule
    return sum(abs(L) * 3v[k]^2 * w[k] *
               f(c(t₀ + L * v[k]^3), derivative(c, t₀ + L * v[k]^3))
    for L in (-t₀, 1 - t₀) if !iszero(L) for k in eachindex(v))
end

function integrate(f, c::Arc, t₀::Real, section)
    v, w = section.rule
    o = complex(c.at.x, c.at.y)
    ρ₀ = c(t₀) - o
    return sum(abs(L) * 3v[k]^2 * w[k] *
               (ρ = ρ₀ * cis(L * v[k]^3 * c.span); f(o + ρ, im * c.span * ρ))
    for L in (-t₀, 1 - t₀) if !iszero(L) for k in eachindex(v))
end

"""
    integrate(f, a, b, section)

Return ``\\int_0^1 f(a(t), a'(t))\\,dt`` along the curve `a` by the rule of `section`, on the
parts of `a` between its ends and its points nearest the ends of the curve `b`, graded to
both ends of each part by ``t = v^2(3 - 2v)``.
"""
function integrate(f, a::Curve, b::Curve, section)
    v, w = section.rule
    n = map(nominal, a)
    p,
    q = minmax(nominal(apsides(n, nominal(b(0))).near), nominal(apsides(n, nominal(b(1))).near))
    return sum((hi - lo) * 6v[k] * (1 - v[k]) * w[k] *
               (t = lo + (hi - lo) * v[k]^2 * (3 - 2v[k]); f(a(t), derivative(a, t)))
    for (lo, hi) in ((0.0, p), (p, q), (q, 1.0)) if hi > lo for k in eachindex(v))
end

"""
    integrate(integral::LogEnergyIntegral, Val(:gauss), section, buffers)

Return the term of two curves ``∮_a∮_b H(|x-y|)\\,dx⋅dy`` with ``H(r)=r^2(\\log r-1)/4``, which
vanishes with its gradient where ``x`` meets ``y``. The outer integral is along `a`. Along a
segment the inner integral is the difference of the primitive

```math
F(u,h)=(u^3/24+h^2u/8)\\log(u^2+h^2)-u^3/9-5h^2u/12+h^3\\arctan(u/h)/6,
```

where ``u`` is the distance along the segment from the foot of the outer point and ``h`` its
distance from the segment \\[m\\]. The last terms of the two ends are together ``h^3`` times
the angle that the segment subtends at the outer point, over 6, and zero where the outer
point is an end of the segment. Along a round curve the inner integral is the rule graded
toward the point nearest the outer point. The term is symmetric, and a segment is taken
inner.
"""
function integrate(I::LogEnergyIntegral{<:Curve, <:Segment}, ::Val{:gauss}, section, buffers)
    a, b = I.A, I.B
    L = abs(b.q - b.p)
    e = (b.q - b.p) / L
    return integrate(a, b, section) do x, τ
        s, h = reim(conj(e) * (b.p - x))
        function G(z)
            (r² = z^2 + h^2;
                iszero(nominal(r²)) ? zero(r²) :
                (z^3 / 24 + h^2 * z / 8) * log(r²) - z^3 / 9 - 5h^2 * z / 12)
        end
        (G(s + L) - G(s) +
         (nominal(x) in (nominal(b.p), nominal(b.q)) ? zero(h) :
          h^3 * angle((b.p - x) * conj(b.q - x)) / 6)) * real(conj(e) * τ)
    end
end

function integrate(I::LogEnergyIntegral{<:Segment, <:Round}, method::Val{:gauss}, section,
        buffers)
    return integrate(LogEnergyIntegral(I.B, I.A), method, section, buffers)
end

function integrate(I::LogEnergyIntegral{<:Curve, <:Round}, ::Val{:gauss}, section, buffers)
    a, b = I.A, I.B
    n = map(nominal, b)
    # Of two curves of one type, the inner rule runs the reduction of the outer one again,
    # and Julia's limit on recursion leaves its type unknown, so the type is stated.
    return integrate(a, b, section) do x, τ
        integrate(b, apsides(n, nominal(x)).near, section) do y,
        dy
            r² = abs2(y - x)
            iszero(nominal(r²)) ? zero(r²) :
            r² * (log(r²) / 2 - 1) / 4 *
            real(conj(dy) * τ)
        end::promote_type(eltype(a), eltype(b))
    end
end

"""
    initialize_buffers(LogEnergyIntegral, contour, section)

Return what the integral reads of the region that `contour` bounds, for all its pairs: its
curves cut in pieces on which the normal turns by at most an eighth of a revolution, its area
`A`, its centroid `o`, the radius `R` about `o` that holds it, and its moments
``m_j = \\mathbb E[((z-o)/R)^j]`` for ``j`` up to the order of `section`, by Green,

```math
\\int (z-o)^j\\,dA = \\frac{1}{2i}\\oint \\overline{(z-o)}\\,(z-o)^j\\,dz.
```

Those of degree 0 and 1 are 1 and 0. A curve is cut in equal parts of its parameter, and a
part on which the normal turns by more is halved: the normal of an elliptic arc turns fastest
at the ends of its major axis, where the unit normal of its offset has branch points in the
parameter.
"""
function initialize_buffers(::Type{LogEnergyIntegral}, C::Contour{T}, section) where {T}
    pieces = Curve{T}[]
    for path in C.paths, c in path

        n = max(1, ceil(Int, 8nominal(turn(c))))
        parts = [c((k - 1) / n, k / n) for k in n:-1:1]
        while !isempty(parts)
            q = pop!(parts)
            nominal(turn(q)) <= 1 / 8 ? push!(pieces, q) :
            push!(parts, q(1 / 2, 1), q(0, 1 / 2))
        end
    end
    A, o = area(C), centroid(C)
    R = maximum(pieces) do q
        n = map(nominal, q)
        abs(n(apsides(n, nominal(o)).far) - nominal(o))
    end
    v, w = section.rule
    m = zeros(Complex{T}, section.order + 1)
    for q in pieces, k in eachindex(v)

        z = (q(v[k]) - o) / R
        f = w[k] * R * conj(z) * z^2 * derivative(q, v[k]) / 2im
        for j in 3:lastindex(m)
            m[j] += f
            f *= z
        end
    end
    m ./= A
    m[1], m[2] = 1, 0
    return (; C, pieces, A, o, R, m)
end

"""
    integrate(integral::LogEnergyIntegral, section, buffers)

Return the integral of two contours by the moment series where its remainder, below
``χ^{K+1}/((K+1)(1-χ))`` for ``χ=(R_A+R_B)/|D|`` and the order ``K``, meets the `atol` of
`section`, and by the double contour form otherwise. ``D`` is the separation of the
centroids \\[m\\].
"""
function integrate(I::LogEnergyIntegral{<:Contour, <:Contour}, section, (a, b))
    χ = (a.R + b.R) / abs(nominal(b.o - a.o))
    K = section.order
    series = χ < 1 && χ^(K + 1) <= section.atol * (K + 1) * (1 - χ)
    return integrate(I, series ? Val(:series) : Val(:gauss), section, (a, b))
end

# The double contour form is the sum of the terms of every two pieces. A contour with itself
# takes each two pieces once, the term of two curves being symmetric in them.
function integrate(
        I::LogEnergyIntegral{<:Contour, <:Contour}, method::Val{:gauss}, section,
        (a, b))
    s = zero(promote_type(eltype(I.A), eltype(I.B)))
    same = a === b
    for i in eachindex(a.pieces), j in (same ? i : 1):lastindex(b.pieces)

        v = integrate(LogEnergyIntegral(a.pieces[i], b.pieces[j]), method, section,
            nothing)::typeof(s)
        s += same && j > i ? 2v : v
    end
    return s / (a.A * b.A)
end

"""
    integrate(integral::LogEnergyIntegral, Val(:series), section, buffers)

Return the integral of two contours whose discs lie apart by their moments,

```math
I = -\\log|D| + \\operatorname{Re}\\sum_{k=2}^{K}\\frac{(-1)^k}{k}
\\sum_{j=0}^{k}\\binom{k}{j}\\mathbb E[ω^j]\\,\\mathbb E[(-ζ)^{k-j}],
```

with ``ζ=(x-o_A)/D`` and ``ω=(y-o_B)/D``, ``\\mathbb E[(-ζ)^j]=(-R_A/D)^j m_{A,j}`` and
``\\mathbb E[ω^j]=(R_B/D)^j m_{B,j}``.
"""
function integrate(I::LogEnergyIntegral{<:Contour, <:Contour}, ::Val{:series}, section,
        (a, b))
    K = section.order
    D = b.o - a.o
    p = (-a.R / D) .^ (0:K) .* a.m
    q = (b.R / D) .^ (0:K) .* b.m
    s = zero(real(eltype(p)))
    for k in 2:K
        c, u = 1.0, zero(eltype(p))
        for j in 0:k
            u += c * q[j + 1] * p[k - j + 1]
            c *= (k - j) / (j + 1)
        end
        s += (-1)^k / k * real(u)
    end
    return s - log(abs(D))
end

"""
    gmd(A, B)

Return the geometric mean distance of the regions `A` and `B` in \\[m\\], each a
[`Contour`](@ref) or a shape of the data model: ``\\log g = -I`` with ``I`` their
[`LogEnergyIntegral`](@ref). For a region paired with itself, the result is its geometric mean
radius, and the region is prepared once. Each region lies on the left of the curves of its
contour, so that the orientation of the curves of a hole gives its sign.
"""
function gmd(A, B)
    section = defaults(LogEnergyIntegral)
    a = initialize_buffers(LogEnergyIntegral, A, section)
    b = A === B ? a : initialize_buffers(LogEnergyIntegral, B, section)
    return exp(-integrate(LogEnergyIntegral(A, B), section, (a, b)))
end
