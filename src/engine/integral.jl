"""
$(TYPEDEF)

Represent a Sommerfeld integral of two half-spaces over ``[0, \\infty)``, along a complex path:

```math
\\mathcal{S} = \\int_0^\\infty \\sum_k c_k \\frac{N_k(a)}{D_k(a)} M_k(\\lambda)
    e^{w_k - \\sum_t a_t h_{kt}}
    \\Bigl[1 - e^{-\\sum_t a_t \\Delta h_{kt}}\\Bigr]
    \\cos(\\lambda y) \\, \\mathrm{d}\\lambda, \\qquad
a_t = \\sqrt{\\lambda^2 + \\kappa_t^2}.
```

The integrand is this one expression, and the integral contains no function. An earth-return
formula gives the coefficients of its terms. Each term ``k`` is a named tuple with the keys
of the table. [`integrate`](@ref) evaluates the integral with the method of the section
`integral` of the formula's options.

The key `r` gives the mean ``M_k = J_0(\\lambda r_k)``, and the key `Δr` gives
``M_k = J_0(\\lambda \\Delta r_k) - 1``. A term without either key has ``M_k = 1``. A term has the
last bracket only with the key `Δh`.

| Symbol | Quantity | Place |
| --- | --- | --- |
| ``\\kappa_t`` | wavenumber of medium ``t`` \\[1/m\\], whose sign selects the sheet of ``a_t`` | field `κ` |
| ``y`` | horizontal separation of the cosine \\[m\\] | field `y` |
| ``c_k`` | constant factor of the term, 1 by default | key `c` |
| ``N_k`` | numerator: the coefficients ``(n_1, n_2)`` of ``n_1 a_1 + n_2 a_2``, 1 by default | key `n` |
| ``D_k`` | denominator: its factors, each the coefficients ``(d_1, d_2)`` of ``d_1 a_1 + d_2 a_2`` | key `d` |
| ``h_{kt}`` | vertical distance of the term in medium ``t`` \\[m\\] | key `h` |
| ``r_k`` | radius of the mean ``J_0(\\lambda r_k)`` at the interface \\[m\\] | key `r` |
| ``\\Delta r_k`` | radius of the mean less its value on the axis, ``J_0(\\lambda \\Delta r_k) - 1`` \\[m\\] | key `Δr` |
| ``\\Delta h_{kt}`` | vertical length in medium ``t`` between the two heights of the bracket \\[m\\] | key `Δh` |
| ``w_k`` | real exponent added to that of the term \\[dimensionless\\], 0 by default | key `w` |
| ``\\lambda_0``, ``\\zeta`` | knee and step of the path \\[1/m\\] | field `path` |
| ``\\pm\\mathrm{j}\\kappa_t`` | branch points of the first and the last medium \\[1/m\\] | field `branch_points` |
| ``\\lambda_p`` | poles, the zeros of the factors of the denominators \\[1/m\\] | field `poles` |
|  | real scales of the path \\[1/m\\] | field `breakpoints` |

The path runs straight from the origin to its knee ``\\lambda_0``. From the knee it runs along
``\\lambda = \\lambda_0 + \\zeta u`` for ``u \\geq 0``. With a zero knee the path is the ray
``\\lambda = \\zeta u``.

The root ``a_t`` is ``\\kappa_t`` at ``\\lambda = 0``. On a ray with every ``\\kappa_t`` on its
principal root it is the principal square root. On any other path [`integrate`](@ref) writes
each root in the form whose cut the path avoids. A zero ``\\kappa_t`` gives ``a_t = \\lambda``.

`SommerfeldIntegral(κ, y, terms...)` lays the path from the coefficients. The constructor
with every field takes the path, the branch points, the poles and the breakpoints as given.

$(TYPEDFIELDS)
"""
struct SommerfeldIntegral{K <: Tuple, Y <: Number, T <: Tuple, C <: Number, B <: Tuple,
    P <: Tuple, Q <: Tuple}
    "Wavenumber of each medium \\[1/m\\]. Its sign selects the sheet of the root of that medium."
    κ::K
    "Horizontal separation of the cosine \\[m\\]."
    y::Y
    "Terms of the integrand, each a named tuple of coefficients."
    terms::T
    "Knee λ₀ and step ζ of the path \\[1/m\\]. The path runs straight from the origin to λ₀, then along λ = λ₀ + ζ u for u ≥ 0. A zero knee makes it a ray."
    path::Tuple{C, C}
    "Branch points of the first and the last medium \\[1/m\\]."
    branch_points::B
    "Poles of the integrand \\[1/m\\]. A zero entry is no pole."
    poles::P
    "Real scales of the path \\[1/m\\]. A zero entry is no scale."
    breakpoints::Q
end

"""
$(TYPEDSIGNATURES)

Evaluate a Sommerfeld integral along its path by adaptive Gauss–Kronrod quadrature with
QuadGK. Substitute ``\\lambda = \\zeta u`` for ``u \\geq 0`` and transform ``u`` into ``t``:

```math
\\int_0^{\\infty} g(\\zeta u)\\,\\zeta\\,\\mathrm{d}u
= \\int_0^1 \\zeta\\, g\\!\\left(\\frac{\\zeta t}{1-t}\\right)\\frac{\\mathrm{d}t}{(1-t)^2}.
```

Here ``g`` is the integrand of [`SommerfeldIntegral`](@ref) and ``\\zeta`` the step of its
path. On a path with a knee ``\\lambda_0`` the variable ``|\\zeta| u`` is the length along the
path. Up to ``|\\lambda_0|`` the coordinate is ``\\lambda = \\lambda_0 |\\zeta| u / |\\lambda_0|``.
Beyond it the coordinate is ``\\lambda = \\lambda_0 + \\zeta (u - |\\lambda_0| / |\\zeta|)``. Each
leg has its own Jacobian.

The quadrature subdivides at points of the coordinate ``u``. Each nonzero breakpoint
contributes half, once, and twice its value. The knee is one more point. Each branch point
and each nonzero pole contributes up to five positive points around its projection on the leg
from the knee. For one behind the knee the points lie around the nearest point of the leg
to the knee.

Bridge gaps by factors of four, divide points by ``|\\zeta|``, include zero and one, then
sort and remove duplicates. Map each point ``u_b`` to ``t_b = u_b / (1 + u_b)`` in ``[0, 1)``
and seed one segment between adjacent points. The error norm is the magnitude of the nominal
value.

On a ray with every ``\\kappa_t`` on its principal root, each root is the principal square
root. On a path with a knee, or with a ``\\kappa_t`` off its principal root, the root has two
forms:

```math
a_t = \\kappa_t \\sqrt{1 + \\frac{\\lambda^2}{\\kappa_t^2}}, \\qquad
a_t = \\lambda \\sqrt{1 + \\frac{\\kappa_t^2}{\\lambda^2}}.
```

The medium with the larger ``|\\kappa_t|`` takes the first form. Its cuts run from
``\\pm\\mathrm{j}\\kappa_t`` away from the origin, and it is ``\\kappa_t`` at the origin. The other
medium takes the second form. Its cut is the segment between ``-\\mathrm{j}\\kappa_t`` and
``\\mathrm{j}\\kappa_t``, and it approaches ``\\lambda`` at the far end.

The exponent of a term takes each root in the form

```math
a_t - \\lambda = \\frac{\\kappa_t^2}{a_t + \\lambda},
```

which has no cancellation for a large ``\\lambda``. The cosine is the mean of two
exponentials, and the mean ``J_0`` is the exponentially scaled Bessel function. The bracket
of the key `Δh` is `-expm1` of its exponent. With the key `Δr` the mean is `i0m1` of
``\\mathrm{j} \\Delta r \\lambda`` for a nominal ``|\\Delta r \\lambda| < 0.5``. Above, it is the
scaled Bessel term less the term without the mean.

# Arguments

- `integral`: Sommerfeld integral with its path.
- `Val(:quad)`: adaptive quadrature method tag.
- `section`: controls `rtol`, `atol`, and `maxevals` from [`defaults`](@ref).
- `buffers`: computation arrays with the `integral` block. The method writes the points
  into `points` of that block.

# Returns

- The integral value, in the unit of the integrand times its coordinate.
- The estimated absolute error, in the unit of the integral value.

# Notes

An estimated error above `max(atol, rtol * abs(nominal(value)))`, or a nonfinite estimate,
produces a warning. The method still returns the value.

# Errors

- Throws `DomainError` for a negative or nonfinite breakpoint, or a nonfinite integral
  value.
- Throws `DomainError` for a step of the path that gives a nonfinite point.
"""
function integrate(integral::SommerfeldIntegral, ::Val{:quad}, section::NamedTuple, buffers)
    block = buffers.integral
    R = eltype(block.mapped)
    (; κ, y, terms) = integral
    λ₀, ζ = integral.path
    magnitude = R(abs(ζ))
    rotation = ζ / magnitude
    # The leg from the origin to the knee: its length and its direction. A ray has none.
    knee = R(abs(λ₀))
    turn = iszero(knee) ? rotation : λ₀ / knee
    empty!(block.scales)
    for scale in integral.breakpoints
        isfinite(scale) && scale >= 0 ||
            throw(DomainError(scale, "breakpoints must be finite nonnegative real scales"))
        iszero(scale) || push!(block.scales, R(scale))
    end
    unique!(sort!(block.scales; alg = Base.Sort.QuickSort))
    points = empty!(block.points)
    push!(points, zero(R))
    for scale in block.scales
        append!(points, (scale / 2, scale, 2scale))
    end
    iszero(knee) || push!(points, knee)
    for location in (integral.branch_points..., integral.poles...)
        # The points lie around the point of the leg from the knee nearest to the location.
        # For a location behind the knee they lie on the leg to the knee.
        projected = (location - λ₀) / rotation
        centre = knee + R(real(projected))
        width = R(abs(imag(projected)))
        if !iszero(knee) && real(projected) < 0
            centre = clamp(R(real(location / turn)), zero(R), knee)
            width = R(abs(location - turn * centre))
        end
        centre > 0 || continue
        width = max(width, 64eps(R) * centre)
        for offset in (-4, -1, 0, 1, 4)
            point = centre + offset * width
            point > 0 && isfinite(point) && push!(points, point)
        end
    end
    unique!(sort!(points; alg = Base.Sort.QuickSort))
    for i in 2:(length(points) - 1)
        point = 4points[i]
        while point < points[i + 1]
            push!(points, point)
            point *= 4
        end
    end
    points ./= magnitude
    push!(points, one(R))
    unique!(sort!(points; alg = Base.Sort.QuickSort))
    mapped = empty!(block.mapped)
    push!(mapped, zero(R))
    for point in block.points
        isfinite(point) && point >= 0 ||
            throw(DomainError(point, "integration points must be finite nonnegative real coordinates"))
        push!(mapped, R(point) / (one(R) + R(point)))
    end
    push!(mapped, one(R))
    unique!(sort!(mapped; alg = Base.Sort.QuickSort))
    seeds = empty!(block.seeds)
    sample = block.prototype
    for i in 1:(length(mapped) - 1)
        quadgk(_ -> sample, mapped[i], mapped[i + 1];
            segbuf = block.seed, norm = z -> abs(nominal(z)))
        append!(seeds, block.seed)
    end
    # On a ray with every κ on its principal root, the root of a medium is the principal root.
    κ² = map(k -> k^2, κ)
    principal = iszero(knee) &&
                all(k -> real(sqrt(nominal(k)^2) * conj(nominal(k))) >= 0, κ)
    # On any other path the root of the medium with the larger |κ| has its cuts from ±jκ
    # outward. The root of the other medium has its cut between −jκ and jκ.
    outward = abs2(nominal(first(κ))) < abs2(nominal(last(κ))) ? (false, true) :
              (true, false)
    # The knee in the coordinate u. A ray is on the leg from the knee everywhere.
    bend = knee / magnitude
    value,
    estimate = quadgk(
        t -> begin
            scale = inv(one(R) - t)
            u = t * scale
            λ = u < bend ? turn * (magnitude * u) : λ₀ + ζ * (u - bend)
            a = if principal
                map((k, k²) -> iszero(k) ? λ : sqrt(λ^2 + k²), κ, κ²)
            else
                map(κ, κ², outward) do k, k², far
                    iszero(k) && return λ
                    return far ? k * sqrt(1 + λ^2 / k²) : λ * sqrt(1 + k² / λ^2)
                end
            end
            (u < bend ? turn * magnitude : ζ) *
            sum(map(terms) do term
                n, Δh, h = get(term, :n, ()), get(term, :Δh, ()), term.h
                amplitude = get(term, :c, 1) *
                            (isempty(n) ? 1 : n[1] * a[1] + n[2] * a[2]) /
                            prod(map(d -> d[1] * a[1] + d[2] * a[2], term.d))
                isempty(Δh) ||
                    (amplitude *= -expm1(-(a[1] * Δh[1] + a[2] * Δh[2])))
                exponent = get(term, :w, 0) -
                           (iszero(h[1]) || iszero(κ²[1]) ? zero(λ) :
                            h[1] * κ²[1] / (a[1] + λ)) -
                           (iszero(h[2]) || iszero(κ²[2]) ? zero(λ) :
                            h[2] * κ²[2] / (a[2] + λ))
                H = h[1] + h[2]
                r, Δr = get(term, :r, 0), get(term, :Δr, ())
                if !isempty(Δr)
                    growth = abs(imag(Δr * λ))
                    plain = (exp(exponent - (H + im * y) * λ) +
                             exp(exponent - (H - im * y) * λ)) / 2
                    abs(nominal(Δr * λ)) < 0.5 &&
                        return amplitude * plain * i0m1(im * (Δr * λ))
                    weight = (exp(exponent - (H + im * y) * λ + growth) +
                              exp(exponent - (H - im * y) * λ + growth)) / 2
                    return amplitude *
                           ((iszero(abs(nominal(weight))) ? zero(weight) :
                             weight * besseljx(0, Δr * λ)) - plain)
                end
                if iszero(r)
                    return amplitude * (exp(exponent - (H + im * y) * λ) +
                            exp(exponent - (H - im * y) * λ)) / 2
                end
                growth = abs(imag(r * λ))
                weight = (exp(exponent - (H + im * y) * λ + growth) +
                          exp(exponent - (H - im * y) * λ + growth)) / 2
                return iszero(abs(nominal(weight))) ? amplitude * weight :
                       amplitude * weight * besseljx(0, r * λ)
            end) * scale^2
        end, zero(R),
        one(R); rtol = section.rtol, atol = section.atol,
        maxevals = section.maxevals, segbuf = block.segments,
        eval_segbuf = seeds, norm = z -> abs(nominal(z)))
    isfinite(value) || throw(DomainError(value, "QuadGK returned a nonfinite integral"))
    target = max(section.atol, section.rtol * abs(nominal(value)))
    if !isfinite(estimate) || estimate > target
        @warn("QuadGK returned an estimated error above the requested target", value,
            estimate, target, rtol=section.rtol, atol=section.atol,
            maxevals=section.maxevals)
    end
    return value, estimate
end

"""
$(TYPEDSIGNATURES)

Evaluate the modified Bessel difference without subtraction near zero:

```math
I_0(z)-1=\\sum_{n=1}^{\\infty}\\frac{(z^2/4)^n}{(n!)^2}.
```

Here ``I_0`` is the modified Bessel function of order zero. For nominal ``|z|\\leq0.5``,
sum at most 1000 terms and stop when another term leaves the sum unchanged. Otherwise,
evaluate ``e^{|\\operatorname{Re}z|}I_{0,\\mathrm{scaled}}(z)-1`` with the exponentially
scaled Bessel function.

# Arguments

- `z`: Bessel argument in \\[dimensionless\\].

# Returns

- The difference ``I_0(z)-1``, in \\[dimensionless\\].
"""
function i0m1(z)
    if abs(nominal(z)) > 0.5
        return besselix(0, z) * exp(abs(real(z))) - one(z)
    end
    term = z * z / 4
    result = term
    for n in 2:1000
        term *= (z / (2n))^2
        next = result + term
        next == result && return next
        result = next
    end
    return result
end

"""
$(TYPEDSIGNATURES)

Return the declared controls of adaptive Gauss–Kronrod quadrature.

# Arguments

- `integrate`: integral evaluation function.
- `Val(:quad)`: adaptive quadrature method tag.

# Returns

- `method`: `:quad`.
- `rtol`: relative tolerance, `1e-8`.
- `atol`: absolute tolerance in the unit of the integral, `0.0`.
- `maxevals`: evaluation limit, `10^7`.
"""
function defaults(::typeof(integrate), ::Val{:quad})
    return (method = :quad, rtol = 1e-8, atol = 0.0, maxevals = 10^7)
end

# A method without a tag of its own has no section.
function defaults(::typeof(integrate), ::Val{M}) where {M}
    throw(ArgumentError("unknown integration method :$M; the methods are (:quad,)"))
end

"""
$(TYPEDSIGNATURES)

Check the quadrature controls before an integral evaluation.

# Arguments

- `section`: integration controls.
- `integrate`: consumer of the controls.
- `Val(:quad)`: adaptive quadrature method tag.

# Returns

- `section`, unchanged.

# Errors

- Throws `ArgumentError` for a negative or nonfinite tolerance, two zero tolerances, or a
  nonpositive evaluation limit.
"""
function validate(section::NamedTuple, ::typeof(integrate), ::Val{:quad})
    isfinite(section.rtol) && section.rtol >= 0 ||
        throw(ArgumentError("rtol must be finite and nonnegative"))
    isfinite(section.atol) && section.atol >= 0 ||
        throw(ArgumentError("atol must be finite and nonnegative"))
    section.rtol > 0 || section.atol > 0 ||
        throw(ArgumentError("at least one integration tolerance must be positive"))
    section.maxevals > 0 || throw(ArgumentError("maxevals must be positive"))
    return section
end

"""
$(TYPEDSIGNATURES)

Allocate the integral arrays. Coordinates use the type of the nominal value of `T`, and
integrand values use `Complex{T}`.

# Arguments

- `SommerfeldIntegral`: integral type whose arrays the computation needs.
- `Val(:quad)`: adaptive quadrature method tag.
- `T`: numerical type of the formula.
- `buffers`: arrays already allocated.

# Returns

- `buffers` extended with the `integral` block. It holds breakpoint and scale vectors plus
  mapped points, QuadGK segment arrays, and a zero prototype.
"""
function initialize_buffers(
        ::Type{SommerfeldIntegral}, ::Val{:quad}, ::Type{T}, buffers) where {T}
    R = typeof(nominal(one(T)))
    return merge(buffers,
        (integral = (
            points = sizehint!(R[], 128),
            scales = sizehint!(R[], 16),
            segments = alloc_segbuf(R, Complex{T}, R; size = 128),
            seeds = alloc_segbuf(R, Complex{T}, R; size = 128),
            seed = alloc_segbuf(R, Complex{T}, R; size = 1),
            prototype = zero(Complex{T}),
            mapped = sizehint!(R[], 128)),))
end

"""
$(TYPEDSIGNATURES)

Build an integration section from method defaults and supplied controls, replace its
method identifier with a `Val` tag, and check the section for its method.

# Arguments

- `default`: pair of `integrate` and the default method identifier.
- `given`: supplied controls, with or without a `method` key.

# Returns

- A named tuple with the method keys and their declared value types.

# Errors

- Throws `ArgumentError` for an unknown method or an unknown control key.
- Throws `ArgumentError` for a negative or nonfinite tolerance, two zero tolerances, or a
  nonpositive evaluation limit.
"""
function select(default::Pair{typeof(integrate), Symbol}, given::NamedTuple)
    tag = Val(merge((method = last(default),), given).method)
    section = merge(select(defaults(integrate, tag), given), (method = tag,))
    return validate(section, integrate, tag)
end

# The declared default stands for a section that the user did not give.
function select(default::Pair{typeof(integrate), Symbol},
        ::Pair{typeof(integrate), Symbol})
    return select(default, (;))
end

"""
$(TYPEDSIGNATURES)

Construct a Sommerfeld integral and lay its path from the coefficients of its terms. Where
a ray lies between the limits below, the path is the ray ``\\lambda = \\zeta u`` for
``u \\geq 0``, from the knee ``\\lambda_0 = 0``:

```math
\\zeta = R e^{\\mathrm{j}\\theta}, \\qquad
R = \\max\\!\\left(\\max_t |\\kappa_t|,\\frac{1}{h}\\right), \\qquad
h\\cos\\theta-x|\\sin\\theta| > 0.
```

Here ``h`` is the least ``\\sum_t h_{kt}`` of the terms, and ``x`` is ``y`` plus the largest
``r_k``. The angle is

```math
\\theta = \\min\\left(\\frac{\\pi}{6},
    \\arctan\\frac{h}{2 \\max(x, \\epsilon)},
    \\min_{p} \\frac{\\arg p}{2}\\right),
```

where ``\\epsilon`` is the machine epsilon of the coordinate type and ``p`` runs over the
branch points and the poles in the open first quadrant. These choices make the geometric
weight ``e^{-h\\lambda}\\cos(x\\lambda)`` decay along the path.

The path lies between the branch points ``\\lambda_1 = \\mathrm{j}\\kappa_1`` of the first medium
and ``\\lambda_2 = -\\mathrm{j}\\kappa_2`` of the last. It passes below ``\\lambda_1`` and above
``\\lambda_2`` while they lie in the right half-plane. It passes above ``-\\lambda_1`` and below
``-\\lambda_2`` when these do. It also lies below the poles of the first quadrant and within
``|\\theta| < 0.9 \\arctan(h/x)``. The angle above already lies between these limits for
wavenumbers with a positive real part. Otherwise ``\\theta`` is the mean of the limits.

Where no ray lies between the limits, the path has a knee. This happens for wavenumbers off
their principal roots. The branch point nearer the origin then has its direction at or beyond
that of the farther one. Or its direction lies beyond the limit of the geometric weight. The
path leaves the origin at

```math
\\theta_a = \\frac{1}{2} \\left(\\max\\left(\\max_p \\arg p, 0\\right) + \\frac{\\pi}{2}\\right),
```

with ``p`` the points that it passes above. It turns at
``\\lambda_0 = \\sqrt{R_a R_b}\\, e^{\\mathrm{j}\\theta_a}``. Here ``R_a`` is the largest modulus
of those points. ``R_b`` is the smallest modulus of the points that it passes below with
``\\arg p \\leq \\theta_a``. Where there is none, the knee is ``4 R_a e^{\\mathrm{j}\\theta_a}``.
From the knee the path runs at

```math
\\theta = \\min\\left(\\frac{\\pi}{6}, \\arctan\\frac{h}{2 \\max(x, \\epsilon)},
    0.891 \\arctan\\frac{h}{x}, \\min_q \\frac{\\arg(q - \\lambda_0)}{2}\\right),
```

with ``q`` the points that it passes below and that lie above the knee. A point ahead of the
knee and not above it lowers ``\\theta`` to ``\\pi/18`` below its direction from the knee.

For a wavenumber off its principal root [`integrate`](@ref) writes the root of each medium in
one of two forms. A path with a knee meets the cut of neither. The root of the medium with
the larger ``|\\kappa_t|`` approaches ``\\lambda`` at the far end. The root of the other medium is
``\\kappa_t`` at the origin. On a ray between the limits the two forms are one function.

The branch points are ``\\pm\\mathrm{j}\\kappa_t`` of the first and the last medium. A factor
``d_1 a_1 + d_2 a_2`` of a denominator with two nonzero coefficients and
``d_1^2 \\neq d_2^2`` gives the candidates

```math
\\lambda_p = \\pm\\sqrt{\\frac{d_2^2 \\kappa_2^2 - d_1^2 \\kappa_1^2}{d_1^2 - d_2^2}}.
```

A candidate is a pole where the factor vanishes on the roots that [`integrate`](@ref) writes.
With a wavenumber off its principal root, one form of the root is odd in ``\\lambda``. Each of
the two candidates then has its own test.

Such a factor also gives the scales ``|\\kappa_2 d_2 / d_1|`` and ``|\\kappa_1 d_1 / d_2|``. For
any other factor these entries are zero. The breakpoints are the magnitudes ``|\\kappa_t|`` and
the scales of the factors. The reciprocal geometric decay is one more breakpoint. Use nominal
values for all decisions.

# Arguments

- `κ`: tuple of the wavenumbers of the media \\[1/m\\]. The first and the last are the two
  half-spaces.
- `y`: horizontal separation of the cosine \\[m\\].
- `terms`: named tuples of coefficients, with the keys of [`SommerfeldIntegral`](@ref).

# Returns

- The integral with its path, branch points, poles and breakpoints, all in \\[1/m\\].

# Errors

- Throws `DomainError` when neither a ray nor a path with a knee lies between the limits.
- Throws `DomainError` when the path with a knee meets a cut of the two roots.
- Throws `DomainError` when the geometric weight does not decay along the path.
"""
function SommerfeldIntegral(
        κ::Tuple, y::Number, terms::Vararg{NamedTuple, N}) where {N}
    R = real(typeof(nominal(first(κ))))
    κ₁, κ₂ = nominal(first(κ)), nominal(last(κ))
    height = R(minimum(map(term -> nominal(sum(term.h)), terms)))
    reach = R(nominal(y) +
              maximum(map(term -> nominal(max(get(term, :r, 0), get(term, :Δr, 0))), terms)))
    # With every κ on its principal root, `integrate` writes each root as the principal root.
    principal = all(k -> real(sqrt(k^2) * conj(k)) >= 0, (κ₁, κ₂))
    # A factor of a denominator gives λ_p where it vanishes at λ_p, then where it vanishes at
    # −λ_p, on the roots that `integrate` writes. It also gives its two scales.
    singular = map(foldl((factors, term) -> (factors..., term.d...), terms; init = ())) do factor
        d₁, d₂ = nominal(factor[1]), nominal(factor[2])
        if iszero(d₁) || iszero(d₂) || d₁^2 == d₂^2
            return (zero(κ₁), zero(κ₁), zero(R), zero(R))
        end
        λ_p = sqrt((d₂^2 * κ₂^2 - d₁^2 * κ₁^2) / (d₁^2 - d₂^2))
        # Off the principal roots one form of the root is odd in λ, so each candidate has
        # its own test.
        kept = map((λ_p, -λ_p)) do p
            a, b = if principal
                (d₁ * sqrt(p^2 + κ₁^2), d₂ * sqrt(p^2 + κ₂^2))
            elseif abs2(κ₁) < abs2(κ₂)
                (d₁ * p * sqrt(1 + κ₁^2 / p^2), d₂ * κ₂ * sqrt(1 + p^2 / κ₂^2))
            else
                (d₁ * κ₁ * sqrt(1 + p^2 / κ₁^2), d₂ * p * sqrt(1 + κ₂^2 / p^2))
            end
            return abs(a + b) <= sqrt(eps(R)) * (abs(a) + abs(b)) ? λ_p : zero(λ_p)
        end
        return (kept..., R(abs(κ₂ * d₂ / d₁)), R(abs(κ₁ * d₁ / d₂)))
    end
    branch_points = (-im * κ₁, -im * κ₂, im * κ₁, im * κ₂)
    poles = (map(first, singular)..., map(x -> -x[2], singular)...)
    θ = min(R(π) / 6, atan(height / (2max(reach, eps(R)))))
    for location in (branch_points..., poles...)
        real(location) > 0 && imag(location) > 0 || continue
        θ = min(θ, atan(imag(location), real(location)) / 2)
    end
    # The geometric weight limits the angle of a ray, and so do the branch points and the poles.
    geometric = R(9) / 10 * atan(height / max(reach, eps(R)))
    upper = geometric
    lower = -upper
    λ₁, λ₂ = im * κ₁, -im * κ₂
    real(λ₁) > 0 && (upper = min(upper, R(angle(λ₁))))
    real(λ₁) < 0 && (lower = max(lower, R(angle(-λ₁))))
    real(λ₂) > 0 && (lower = max(lower, R(angle(λ₂))))
    real(λ₂) < 0 && (upper = min(upper, R(angle(-λ₂))))
    for p in poles
        real(p) > 0 && imag(p) > 0 && (upper = min(upper, R(angle(p))))
    end
    magnitude = max(R(abs(κ₁)), R(abs(κ₂)), inv(height))
    λ₀ = zero(magnitude * cis(θ))
    if upper > lower
        lower < θ < upper || (θ = lower + (upper - lower) / 2)
    else
        # No ray lies between the limits: a path with a knee. A zero entry is no point.
        above = (real(λ₁) < 0 ? -λ₁ : zero(λ₁), real(λ₂) > 0 ? λ₂ : zero(λ₂))
        below = (real(λ₁) > 0 ? λ₁ : zero(λ₁), real(λ₂) < 0 ? -λ₂ : zero(λ₂),
            map(p -> real(p) > 0 && imag(p) > 0 ? p : zero(p), poles)...)
        inner = maximum(p -> R(abs(p)), above)
        iszero(inner) && throw(DomainError((lower, upper),
            "no spectral ray lies between the branch points"))
        θa = (max(maximum(p -> iszero(p) ? zero(R) : R(angle(p)), above), zero(R)) +
              R(π) / 2) / 2
        outer = minimum(p -> iszero(p) || angle(p) > θa ? R(Inf) : R(abs(p)), below)
        λ₀ = (isfinite(outer) ? sqrt(inner * outer) : 4inner) * cis(θa)
        abs(λ₀) > inner || throw(DomainError((inner, outer),
            "no knee of the spectral path lies between the branch points"))
        θ = min(R(π) / 6, atan(height / (2max(reach, eps(R)))), R(99) / 100 * geometric)
        for p in below
            iszero(p) && continue
            φ = R(angle(p - λ₀))
            φ > 0 && (θ = min(θ, φ / 2))
            φ <= 0 && real(p - λ₀) > 0 && (θ = min(θ, φ - R(π) / 18))
        end
        θ > -geometric || throw(DomainError(θ,
            "no spectral path with a knee lies below the branch points"))
        # The cuts of the two roots on this path. The root of the medium with the larger
        # wavenumber has its cuts from ±jκ outward, the other between −jκ and jκ.
        larger = abs2(κ₁) < abs2(κ₂) ? 2 : 1
        for t in 1:2
            k = (κ₁, κ₂)[t]
            iszero(k) && continue
            # Where the leg from the knee meets the line through the branch points ±jκ, as
            # a fraction of the distance of jκ from the origin.
            slope = imag(cis(θ) / (im * k))
            x = iszero(slope) ? R(Inf) : -imag(λ₀ / (im * k)) / slope
            met = x > 0 ? R(abs(real((λ₀ + cis(θ) * x) / (im * k)))) : R(NaN)
            if t == larger
                (met > 1 || real(cis(θ) / k) <= 0) && throw(DomainError((t, met),
                    "the spectral path with a knee meets the cut of the root of the larger wavenumber"))
            else
                (met < 1 || real(cis(θa) * sqrt(k * k / cis(θa)^2) / k) <= 0) &&
                    throw(DomainError((t, met),
                        "the spectral path with a knee meets the cut of the root of the smaller wavenumber"))
            end
        end
    end
    decay = height * cos(θ) - reach * abs(sin(θ))
    decay > 0 ||
        throw(DomainError(θ, "spectral contour has a growing geometric weight"))
    return SommerfeldIntegral(κ, y, terms, (λ₀, magnitude * cis(θ)), branch_points, poles,
        (R(abs(κ₁)), R(abs(κ₂)), map(x -> x[3], singular)..., map(last, singular)...,
            inv(decay)))
end
