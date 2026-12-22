"""
$(TYPEDSIGNATURES)

Return what [`LogEnergyIntegral`](@ref) reads of the shape `S` for all its pairs: of a
[`Circular`](@ref) or a [`Tubular`](@ref) region, its center `o` and its outer radius `b`, and
of any other shape, the data of its contour.
"""
function initialize_buffers(::Type{LogEnergyIntegral}, S::Union{Circular, Tubular}, section)
    return (o = S.at(0), b = r_ex(S))
end

function initialize_buffers(::Type{LogEnergyIntegral}, S::AbstractShape, section)
    return initialize_buffers(LogEnergyIntegral, Contour(S), section)
end

"""
    integrate(integral::LogEnergyIntegral, section, buffers)

Return the logarithmic energy of a point and a round region, in closed form, by Maxwell,
§692 [maxwell1881treatise](@cite), from the distance ``r`` of the point from the center
\\[m\\]. For an annulus of inner radius ``a`` and outer radius ``b``, ``-I`` is ``\\log r``
outside, constant in the hole,

```math
-I = \\log b - \\frac12 + \\frac{a^2}{b^2-a^2}\\log\\frac{b}{a},
```

and in the wall the sum of the part within ``r``, which acts as its center, and the part
beyond, in whose hole the point lies. A disk, or a tube without bore, has
``-I = \\log b + (r^2/b^2 - 1)/2`` within it.
"""
function integrate(I::LogEnergyIntegral{<:Complex, <:Circular}, section, buffers)
    A = I.B
    b, r² = A.r, abs2(I.A - A.at(0))
    return -(nominal(r²) >= nominal(b^2) ? log(r²) / 2 : log(b) + (r² / b^2 - 1) / 2)
end

function integrate(I::LogEnergyIntegral{<:Complex, <:Tubular}, section, buffers)
    A = I.B
    a, b, r² = A.ri, A.ro, abs2(I.A - A.at(0))
    nominal(r²) >= nominal(b^2) && return -log(r²) / 2
    iszero(nominal(a)) && return -(log(b) + (r² / b^2 - 1) / 2)
    nominal(r²) <= nominal(a^2) &&
        return -(log(b) - 1 / 2 + a^2 * log1p((b - a) / a) / ((b - a) * (b + a)))
    return -(log(b) + (a^2 * log1p((b^2 - r²) / r²) - (b^2 - r²)) / (2(b - a) * (b + a)))
end

"""
    integrate(integral::LogEnergyIntegral, Val(:gauss), section, buffers)

Return the term of a round region and a curve. The potential ``U`` of the region's unit
measure is radial about its center ``o``, and ``\\operatorname{div}((x-o)F) = U`` for

```math
F(r) = \\frac{U(r)}{2} + \\frac{Q(r)}{2r^2},\\qquad Q(r)=\\int_0^r t\\,m(t)\\,dt,
```

with ``m(t)`` the share of the region within ``t``: ``F`` is bounded, and ``F(0)=U(0)/2``.
The term of the curve is ``∫F\\,\\operatorname{Im}(\\overline{(x-o)}\\,dx)``, by the rule graded
toward the point of the curve nearest ``o``, on each part of the curve between its crossings
of the circles ``r=a`` and ``r=b``, where the second derivative of ``F`` jumps. A crossing
within the tolerance of an end, or of the crossing before it, is that point.

For a contour, it is the sum of the terms of its pieces over its area.
"""
function integrate(I::LogEnergyIntegral{<:Union{Circular, Tubular}, <:Curve},
        method::Val{:gauss}, section, buffers)
    A, c = I.A, I.B
    o, a, b = A.at(0), r_in(A), r_ex(A)
    function F(x, dx)
        z = x - o
        r² = abs2(z)
        ρ² = min(r², b^2)
        Q = (max(ρ², a^2) - a^2)^2 / (4(b - a) * (b + a)) + (r² - ρ²) / 2
        return (integrate(LogEnergyIntegral(x, A), section, A) / 2 +
                (iszero(nominal(r²)) ? zero(Q) : Q / (2r²))) * imag(conj(z) * dx)
    end
    n, m = map(nominal, c), nominal(o)
    p = apsides(n, m)
    near, far = abs(n(p.near) - m), abs(n(p.far) - m)
    any(r -> near < r < far, (nominal(a), nominal(b))) ||
        return integrate(F, c, p.near, section)
    tol = tolerance(nominal(b))
    t = meets(c, Contour(A), tol)
    cuts = [zero(eltype(t))]
    for s in t
        nominal(min(abs(c(s) - c(last(cuts))), abs(c(s) - c(1)))) > tol && push!(cuts, s)
    end
    push!(cuts, one(eltype(t)))
    return sum(integrate(F, q, apsides(map(nominal, q), m).near, section)
    for q in (c(cuts[k], cuts[k + 1]) for k in 1:(length(cuts) - 1)))
end

function integrate(I::LogEnergyIntegral{<:Union{Circular, Tubular}, <:Contour},
        method::Val{:gauss}, section, (A, b))
    s = zero(promote_type(eltype(I.A), eltype(I.B)))
    for q in b.pieces
        s += integrate(LogEnergyIntegral(I.A, q), method, section, nothing)::typeof(s)
    end
    return s / b.A
end

"""
    integrate(integral::LogEnergyIntegral, section, buffers)

Return the logarithmic energy of two shapes. A round region keeps its closed forms, and any
other shape is its contour. Of two round regions, the same region gives its own term,
``\\log b - δ``. When one lies outside the other's disc, or in its hole, the other acts as its
center. Else the term is that of one against the other's contour.
"""
function integrate(I::LogEnergyIntegral{<:Union{Circular, Tubular}, <:AbstractShape},
        section, (A, b))
    return integrate(LogEnergyIntegral(I.A, b.C), Val(:gauss), section, (A, b))
end

function integrate(I::LogEnergyIntegral{<:AbstractShape, <:Union{Circular, Tubular}},
        section, (a, B))
    return integrate(LogEnergyIntegral(I.B, I.A), section, (B, a))
end

function integrate(I::LogEnergyIntegral{<:AbstractShape, <:AbstractShape}, section, (a, b))
    return integrate(LogEnergyIntegral(a.C, b.C), section, (a, b))
end

function integrate(
        I::LogEnergyIntegral{<:Union{Tubular, Circular}, <:Union{Tubular, Circular}},
        section, (p, q))
    A, B = I.A, I.B
    # Discs that lie apart act as their centers.
    r² = abs2(p.o - q.o)
    nominal(r²) >= nominal(p.b + q.b)^2 && return -log(r²) / 2
    A === B && return δ(A) - log(r_ex(A))
    cA, cB = A.at(0), B.at(0)
    d = abs(cA - cB)
    tol = tolerance(max(nominal(r_ex(A)), nominal(r_ex(B))))
    (nominal(d) >= nominal(r_ex(A) + r_ex(B)) - tol ||
     nominal(d + r_ex(A)) <= nominal(r_in(B)) + tol) &&
        return integrate(LogEnergyIntegral(cA, B), section, B)
    nominal(d + r_ex(B)) <= nominal(r_in(A)) + tol &&
        return integrate(LogEnergyIntegral(cB, A), section, A)
    C = Contour(B)
    return integrate(LogEnergyIntegral(A, C), Val(:gauss), section,
        (A, initialize_buffers(LogEnergyIntegral, C, section)))
end

"""
    integrate(integral::LogEnergyIntegral, section, buffers)

Return the logarithmic energy of a rectangle of sides ``w`` and ``h`` \\[m\\] with itself,
by Maxwell, §692 (6) [maxwell1881treatise](@cite):

```math
-I = \\log\\sqrt{w^2+h^2} - \\frac{w^2}{12h^2}\\log\\Bigl(1+\\frac{h^2}{w^2}\\Bigr)
- \\frac{h^2}{12w^2}\\log\\Bigl(1+\\frac{w^2}{h^2}\\Bigr) + \\frac{2w}{3h}\\arctan\\frac{h}{w}
+ \\frac{2h}{3w}\\arctan\\frac{w}{h} - \\frac{25}{12},
```

each logarithm of one plus a ratio taken by `log1p`, which keeps the digits of a thin
rectangle. Of two rectangles, the term is that of their contours.
"""
function integrate(I::LogEnergyIntegral{<:Rectangular, <:Rectangular}, section, (a, b))
    I.A === I.B || return integrate(LogEnergyIntegral(a.C, b.C), section, (a, b))
    w, h = I.A.w, I.A.h
    return -(log(hypot(w, h)) - w^2 / (12h^2) * log1p(h^2 / w^2) -
             h^2 / (12w^2) * log1p(w^2 / h^2) + 2w / (3h) * atan(h / w) +
             2h / (3w) * atan(w / h) - 25 / 12)
end

"""
    integrate(integral::LogEnergyIntegral, section, (P, w, b))

Return the sum over the pairs of the cross-sections ``S_i`` of one conductor, each with its
part ``w_i`` of the current,

```math
\\sum_{i<j} w_i w_j (b - \\log \\operatorname{gmd}(S_i,S_j)),
```

where `P[i]` is the data of ``S_i`` for all its pairs and `b` the logarithm of a
radius near their distances.
"""
function integrate(I::LogEnergyIntegral{<:AbstractVector, <:AbstractVector}, section,
        (P, w, b))
    S = I.A
    s = zero(b)
    for i in eachindex(S), j in (i + 1):lastindex(S)

        s += w[i] * w[j] *
             (b +
              integrate(LogEnergyIntegral(S[i], S[j]), section, (P[i], P[j]))::typeof(b))
    end
    return s
end

"""
$(TYPEDSIGNATURES)

Return the internal term ``δ = \\log b - \\log g`` \\[dimensionless\\] of the region `S` with
itself at unit permeability, ``b`` its outer radius \\[m\\]: by Maxwell, §692
[maxwell1881treatise](@cite), for an annulus of inner radius ``a``,

```math
δ = \\frac{a^4\\log(b/a)}{(b^2-a^2)^2}-\\frac{3a^2-b^2}{4(b^2-a^2)},
```

and ``1/4`` for a disk and for any other cross-section, by the convention of the disk. With
``s=(b-a)/(b+a)`` and ``\\log(b/a)=2\\operatorname{atanh}s``, the leading power of ``s``
factors out:

```math
δ = \\frac{s}{8}\\Bigl(5-4s+s^2+(1-s)^4\\sum_{k\\ge1}\\frac{s^{2k-2}}{2k+1}\\Bigr),
```

summed for `nominal(s) ≤ 1/3` until the first omitted term, which bounds the tail by
``s^{2k}/(1-s^2)``, is below the spacing of the floats at one.
"""
δ(S::AbstractShape{T}) where {T} = oneunit(T) / 4

function δ(A::Tubular)
    a, b = A.ri, A.ro
    iszero(nominal(a)) && return oneunit(b) / 4
    s = (b - a) / (b + a)
    nominal(s) <= 1 / 3 ||
        return a^4 / (b^2 - a^2)^2 * log(b / a) - (3a^2 - b^2) / (4 * (b^2 - a^2))
    x = s^2
    p, tail, n = one(s), zero(s), 3
    while nominal(p) > eps(one(nominal(s))) * (1 - nominal(x))
        tail += p / n
        p *= x
        n += 2
    end
    return s * (5 - 4s + s^2 + (1 - s)^4 * tail) / 8
end

"""
$(TYPEDSIGNATURES)

Return the geometric mean radius ``g`` \\[m\\] of a conductor of cross-section `S` and
relative permeability `μ` \\[dimensionless\\]. A circle or an annulus of outer radius ``b``
\\[m\\] has ``\\log g = \\log b - μδ``, with ``δ`` its internal term. Any other cross-section
follows the convention of the disk:

```math
\\log g = \\log \\operatorname{gmd}(S,S) - (μ - 1)δ,\\qquad δ = \\frac14.
```

The radius depends on the cross-section alone, wherever it lies. At ``μ = 1`` it is the
[`gmd`](@ref) of `S` with itself.
"""
gmr(S::Union{Circular, Tubular}, μ::Real) = exp(log(r_ex(S)) - μ * δ(S))
gmr(S::AbstractShape, μ::Real) = exp(log(gmd(S, S)) - (μ - 1) * δ(S))
