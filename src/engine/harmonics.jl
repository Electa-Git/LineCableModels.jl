"""
$(TYPEDSIGNATURES)

Return the Green's function of the Laplace equation from a `source` to a `target`, two circles in a circular `bore`. It
is the potential on the target, averaged over it, for a unit source spread evenly over the source, a unit constant of the
medium and zero potential on the bore at the order 0. The orders above it give the rest of the image in the bore:

```math
\\Lambda = \\ln \\frac{c}{d},
```

with the radius ``c`` of the bore and the distance ``d`` between the axes. From a circle to itself, ``d`` is its radius.
"""
function Λ(target::Circular, source::Circular, bore::Circular)
    return log(bore.r / (target === source ? target.r : abs(target.at(0) - source.at(0))))
end

"""
$(TYPEDSIGNATURES)

Return the cosine and the sine of the order `n` that a unit source spread evenly over the circle `source` gives on the
`target`. The target is a circle outside the source, or the `bore` around it:

```math
\\Lambda_n = \\frac{1}{n} \\left( \\frac{b}{q' - q} \\right)^{*n}, \\qquad
\\Lambda_n = \\frac{1}{n} \\left( \\frac{q'}{c} \\right)^n,
```

with the axis ``q`` and the radius ``b`` of the target, the axis ``q'`` of the source, and the radius ``c`` of the bore.
The real part belongs to the cosine, and the imaginary part to the sine.
"""
function Λ(n::Int, target::Circular, source::Circular, bore::Circular)
    δ = source.at(0) - target.at(0)
    return reim((target === bore ? (δ / bore.r)^n : conj((target.r / δ)^n)) / n)
end

"""
$(TYPEDSIGNATURES)

Return the cosine and the sine of the order `n` on the `target`, in the rows, for the cosine and the sine of the order `m`
on the circle `source`, in the columns. A unit source of the order ``m`` has the potential ``1 / m`` on its own circle.
With ``\\delta`` from the axis of the source to that of the target,

```math
\\Lambda_{nm} = \\frac{(n + m - 1)!}{n!\\, m!} \\left( \\frac{b}{\\delta} \\right)^m \\left( \\frac{b'}{-\\delta} \\right)^n, \\qquad
\\Lambda_{nm} = \\frac{1}{m} \\binom{n - 1}{m - 1} \\left( \\frac{b}{c} \\right)^m \\left( \\frac{q}{c} \\right)^{n - m},
```

with the radii ``b`` of the source and ``b'`` of the target. The second is that from a circle at ``q`` to the `bore`, and is
zero for ``n < m``. The matrix from the target to the source is the transpose.
"""
function Λ(n::Int, target::Circular, m::Int, source::Circular, bore::Circular)
    # A binomial coefficient has the type of its nominal value.
    choose(n, k) = binomial(oftype(nominal(bore.r), n), k)
    b, δ = source.r, target.at(0) - source.at(0)
    if target === bore
        z = n < m ? zero(δ) :
            choose(n - 1, m - 1) / m * (b / bore.r)^m * (-δ / bore.r)^(n - m)
        return [real(z) -imag(z); imag(z) real(z)]
    end
    z = choose(n + m - 1, n) / m * (b / δ)^m * (target.r / -δ)^n
    return [real(z) -imag(z); -imag(z) -real(z)]
end

"""
    Λ(target::Segment, source::Segment, bore)
    Λ(target::Circular, source::Segment, bore)
    Λ(n, target::Circular, source::Segment, bore)

Return the same Green's function for the segments of an outline, each with its source spread evenly over it. The mean over the
segments from ``p_1`` to ``p_2`` and from ``q_1`` to ``q_2`` has a closed form. With the vector ``d`` between their middles,

```math
\\Lambda = \\ln \\frac{c}{|d|} + \\frac{3}{2} - \\operatorname{Re}
    \\frac{F(p_1 - q_2) + F(p_2 - q_1) - F(p_1 - q_1) - F(p_2 - q_2)}{2 (p_2 - p_1)(q_2 - q_1)}, \\qquad
F(z) = z^2 \\ln \\frac{z}{d} .
```

From a segment of the length ``\\ell`` to itself it is ``\\ln(c / \\ell) + 3/2``. A circle outside the source has the
potential at its axis as its mean, and the mean of ``\\ln |z|`` and of ``z^{\\pm n}`` over a segment follows from their integrals.
"""
function Λ(target::Segment, source::Segment, bore::Circular)
    p, q = target.q - target.p, source.q - source.p
    target === source && return log(bore.r / abs(p)) + 3 // 2
    d = (target.p + target.q - source.p - source.q) / 2
    F(z) = iszero(nominal(z)) ? zero(z) : z^2 * log(z / d)
    ends = F(target.p - source.q) + F(target.q - source.p) -
           F(target.p - source.p) - F(target.q - source.q)
    return log(bore.r / abs(d)) + 3 // 2 - real(ends / (2p * q))
end
function Λ(target::Circular, source::Segment, bore::Circular)
    a, b = source.p - target.at(0), source.q - target.at(0)
    d = (a + b) / 2
    return log(bore.r / abs(d)) + 1 - real((b * log(b / d) - a * log(a / d)) / (b - a))
end
Λ(target::Segment, source::Circular, bore::Circular) = Λ(source, target, bore)
function Λ(n::Int, target::Circular, source::Segment, bore::Circular)
    a, b = (source.p - target.at(0)) / target.r, (source.q - target.at(0)) / target.r
    # The exponent plus 1 of the power whose integral is taken.
    m = target === bore ? n + 1 : 1 - n
    mean = (iszero(m) ? log(b / a) : (b^m - a^m) / m) / (b - a)
    return reim((target === bore ? mean : conj(mean)) / n)
end

"""
$(TYPEDSIGNATURES)

Return the matrix ``\\Lambda`` between the sources on the `shapes`, circles and segments, in a `bore` at zero potential, and the rows of
their orders. `N` has the number of orders of each of the `shapes` and then of the bore. A segment has none. The first rows of the matrix are the
sources spread evenly over each circle or segment. The orders of each circle follow, and then those of the bore, each with a cosine and a sine. The matrix is
symmetric, and the orders of the bore do not act on one another.

The image of a source ``j`` in the bore is the sum over the orders ``b`` of the bore, up to their number:

```math
\\Lambda_{ij} = \\Lambda^\\mathrm{direct}_{ij} - \\sum_b n_b \\Lambda_{ib} \\Lambda_{bj} .
```
"""
function Λ(shapes::Vector, bore::Circular{T}, N::Vector{Int}) where {T <: Real}
    P = length(shapes)
    rows = UnitRange{Int}[(stop - 2n + 1):stop for (stop, n) in zip(cumsum(2N), N)]
    matrix = zeros(T, P + 2sum(N), P + 2sum(N))
    pair(k, n) = P .+ rows[k][(2n - 1):2n]
    for j in 1:P, i in 1:j

        matrix[i, j] = matrix[j, i] = Λ(shapes[i], shapes[j], bore)
    end
    for k in 1:(P + 1), n in 1:N[k]

        place = k > P ? bore : shapes[k]
        for j in 1:P
            j == k && continue
            for (row, value) in zip(pair(k, n), Λ(n, place, shapes[j], bore))
                matrix[row, j] = matrix[j, row] = value
            end
        end
        for l in 1:(k - 1), m in 1:N[l]

            block = Λ(n, place, m, shapes[l], bore)
            matrix[pair(k, n), pair(l, m)] = block
            matrix[pair(l, m), pair(k, n)] = transpose(block)
        end
    end
    around, inside = last(rows), 1:(P + 2sum(N[1:P]))
    to = matrix[P .+ around, inside]
    n = T[(l + 1) ÷ 2 for l in eachindex(around)]
    matrix[inside, inside] .-= transpose(to) * (n .* to)
    return matrix, rows
end

"""
    primitive(quantity, outline, member, filler)

Return the primitive shapes on which the [`SurfaceCurrent`](@ref) or the [`BoundaryCharge`](@ref) of a `member` lies in the material
`filler`. A round `outline` gives the circle of the outermost tube of the member. Any other outline gives its
[`segments`](@ref LineCableModels.DataModel.segments), in these cases:

- The current of one solid conductor. The insulation around it is a part of the filler for the magnetic field.
- The charge of a member with an [`electrode`](@ref). An insulation whose permittivity ``\\varepsilon`` is above that of the filler,
  ``\\varepsilon_f``, attracts the field almost as metal does. The segments then lie outside the electrode by
  ``t (1 - \\varepsilon_f / \\varepsilon)`` for each layer of the thickness ``t``. The rest of the layer has the capacitance of the same
  thickness of filler.

In any other case the member has the circle too, which is Ametani's cylinder, with its current or its charge on the axis.
"""
function primitive(::Type, ::AbstractShape{T}, member::CableData{T}, ::Material) where {T <: Real}
    at = Placement{T}(reim(centroid(member))..., zero(T))
    return Circular{T}(r_ex(last(member.tubes).shape), at)
end

"""
$(TYPEDSIGNATURES)

Return the sources of a `cable` with members, on the circles and the segments of their outlines in the `filler`. `N` is the number of
orders of the field around the cable. The method warns where a circle replaces a conductor or a bore of another outline.
"""
function (Source::Type{<:Union{SurfaceCurrent, BoundaryCharge}})(
        filler::PerforatedShape{T}, cable::CableData{T}, order, N::Int) where {T <: Real}
    (; id, regions, tubes, members) = cable
    bore, medium = first(tubes).shape::Circular{T}, first(tubes).material
    places = Union{Circular{T}, Vector{Segment{T}}}[primitive(Source, outline, member, medium)
                                                    for (outline, member) in zip(filler.holes, members)]
    replaced = outermost(members[Bool[place isa Circular && !(outline isa Circular)
                                      for (place, outline) in zip(places, filler.holes)]])
    filler.outer isa Circular || push!(replaced, ":$(first(regions).tag)")
    isempty(replaced) ||
        @warn "the coaxial formulation computes the $(first(computed(Source))) of the cable $id with circles in the place of $(join(replaced, ", "))"
    counts = orders(Source, places, filler, cable, order, N)
    # The first segment of an outline stands for its member in the first rows, and the others follow.
    P = length(members)
    shapes = Union{Circular{T}, Segment{T}}[place isa Circular ? place : first(place) for place in places]
    others = fill(1:0, P)
    for (k, place) in enumerate(places)
        place isa Circular && continue
        others[k] = (length(shapes) + 1):(length(shapes) + length(place) - 1)
        append!(shapes, view(place, 2:length(place)))
    end
    numbers = zeros(Int, length(shapes) + 1)
    numbers[1:P], numbers[end] = counts[1:P], counts[end]
    whole, found = Λ(shapes, bore, numbers)
    # The layers around the filler of a screened bore return nothing to the image, and the orders of the bore have no source.
    inside = 1:(size(whole, 1) - (screened(Source, cable) ? length(last(found)) : 0))
    matrix, offset = whole[inside, inside], length(shapes) - P
    rows = UnitRange{Int}[place isa Circular ? found[k] .+ offset : others[k] .- P
                          for (k, place) in enumerate(places)]
    push!(rows, (first(last(found)) + offset):(last(inside) - P))
    metals = IdDict{Any, Matrix{Complex{T}}}()
    sources = Source{T}[Source(member, order, counts[k]) for (k, member) in enumerate(members)]
    for (k, place) in enumerate(places)
        place isa Circular && continue
        sources[k] = Source(sources[k], matrix, pushfirst!(collect(P .+ rows[k]), k), place, members[k], medium, metals)
    end
    return Source(matrix, rows, sources, cable, N)
end

# The sources of a cable from their matrix and the `members`. `N` is the number of orders of the field around the cable.
function (Source::Type{<:Union{SurfaceCurrent, BoundaryCharge}})(
        matrix::Matrix{T}, rows::Vector{UnitRange{Int}}, members::Vector,
        cable::CableData{T}, N::Int) where {T <: Real}
    n, moved = length(cable), isempty(rows) ? 0 : last(last(rows))
    # A field of an order that the bore has not does not enter.
    entering = isempty(rows) ? 0 : min(2N, length(last(rows)))
    return Source(matrix, rows,
        zeros(Complex{T}, moved, sum(length, cable.members; init = 0) + entering),
        zeros(Complex{T}, 2N, 2N), zeros(Complex{T}, 2N, n), members)
end

# The largest number of orders without the option `order`. No number is the last for two conductors in contact. With 60, the
# capacitances of insulated cores beside a bare wire on a screen are within 1e-9 of those with 240. Those of cores whose
# semicons touch are 1 % below.
const LAST_ORDER = 60

"""
$(TYPEDSIGNATURES)

Return the number of harmonic orders of each member of a cable, and then of the bore, for the `quantity`.

Each number is the largest for the [`surfaces`](@ref) of the member, or of the bore, with those of the others.

Of two circles, the smaller one needs fewer orders, about in proportion to the radii. Both have 60 where the smaller one
needs more, and the method then warns once. For two conductors this is so at a gap below 0.4 % to 1.3 % of the smaller radius.
No number of orders is enough for the capacitance between conductors in contact, and the warning gives their names. For
insulations it gives the number of orders that they need.

The segments of an outline have no orders. They determine those of the circles beside them and of the bore by the distance ``d`` of the nearest
segment from the axis of the circle, ``N = \\ln(100 \\rho) / 2 \\left| \\ln(d / a) \\right|`` with its radius ``a``. The image of a charge in a
[`screened`](@ref) bore does not add an unknown, and has up to 6000 orders. A conductor with a circle in the place of its outline has the order 0, and is
a point for the others. A bore of another outline has the order 0 too.

An `order` that the caller gives replaces the numbers of the circles without a warning.

# Arguments

- `quantity`: [`SurfaceCurrent`](@ref) or [`BoundaryCharge`](@ref).
- `places`: circle or segments of each member, from [`primitive`](@ref).
- `filler`: region between the conductors of the `cable`, from [`outlines`](@ref).
- `cable`: data of the cable.
- `order`: the option of the formula, `()` without a value.
- `N`: number of orders of the external field at the outer surface of the cable. The bore has at least as
  many, because each order passes the layers around the filler by itself.
"""
function orders(quantity::Type, places::Vector, filler::PerforatedShape{T},
        cable::CableData{T}, order, N::Int) where {T <: Real}
    order === () || return Int[outline isa Circular ? order : 0
               for outline in AbstractShape{T}[filler.holes; filler.outer]]
    limit = LAST_ORDER
    (; id, regions, tubes, members) = cable
    met = surfaces(quantity, places, filler, cable)
    # The bore follows the members, on its own axis.
    axes = Complex{typeof(nominal(zero(T)))}[place isa Circular ? nominal(place.at(0)) : 0 for place in places]
    push!(axes, nominal(first(tubes).shape.at(0)))
    counts = zeros(Int, length(members) + 1)
    counts[end] = filler.outer isa Circular ? N : 0
    needed, touching = limit, Tuple{Int, Int}[]
    for j in eachindex(met), i in 1:(j - 1)

        here, there = met[i], met[j]
        here.k == there.k && continue
        δ, ρ, open = abs(axes[here.k] - axes[there.k]), here.ρ * there.ρ, here.open || there.open
        # With `open`, the conductors lie anywhere in one of the circles.
        n, n′ = map(((here.r, there.r), (there.r, here.r))) do (a, b)
            return open ? orders(a, abs(δ - sign(a) * abs(b)), ρ) : orders(a, b, δ, ρ)
        end
        if min(n, n′) > limit
            if isone(ρ) && (!open || isinf(n))
                push!(touching, (here.k, there.k))
            else
                needed = max(needed, ceil(Int, max(n, n′)))
            end
            n = n′ = oftype(n, limit)
        end
        counts[here.k] = max(counts[here.k], ceil(Int, n))
        counts[there.k] = max(counts[there.k], ceil(Int, n′))
    end
    for (l, place) in enumerate(places), (; k, r, ρ) in met

        place isa Circular && continue
        near, far = extrema(segment -> abs(nominal(segment.p) - axes[k]), place)
        # A segment sends and receives its field through the circle, and the part above the order n falls as (r / d)^2n. With
        # 1 % of it at the nearest segment, Z and Y are within 3e-4 of those with 150 orders.
        n = max(zero(r), log(100ρ) / 2abs(log((r < 0 ? far : near) / abs(r))))
        most = r < 0 && screened(quantity, cable) ? 100limit : limit
        if n > most
            isone(ρ) ? push!(touching, (l, k)) : (needed = max(needed, ceil(Int, n)))
            n = oftype(n, limit)
        end
        counts[k] = max(counts[k], ceil(Int, n))
    end
    terms, formula = computed(quantity)
    if !isempty(touching)
        bore = findfirst(region -> ends(quantity, region.material), regions)
        names = push!(String[join(outermost([member]), ", ") for member in members],
            ":$(regions[something(bore, end)].tag)")
        pairs = join(("$(names[k]) and $(names[l])" for (k, l) in touching), ", ")
        @warn "the coaxial formulation computes the $terms of the cable $id at $limit harmonic orders, because $pairs touch or nearly touch"
    elseif needed > limit
        @warn "the coaxial formulation computes the $terms of the cable $id at $limit harmonic orders, where its surfaces need $needed. Give the option `order` of `$formula` for more orders."
    end
    return counts
end

"""
$(TYPEDSIGNATURES)

Return the circles in and around the filler of a cable that reflect a part of the field of the `quantity`. Each has the number `k` of
its member, or of the bore after the members, its nominal radius `r` \\[m\\] and the reflected part `ρ`. The radius of a
circle around the members is negative.

A member has the circle around its metal with ``\\rho = 1``, and the outer surface of each tube outside
it. In a member without metal of its own, the conductors lie anywhere in the first circle, and `open` is `true`. The bore
has the outer surface of each tube from the filler to the first conductor. The medium around the cable is not known here,
and the outer surface of its last tube has ``\\rho = 1``. A member with a circle in the place of its outline is a point. A bore that is no circle
is left out.
"""
function surfaces(quantity::Type, places::Vector, filler::PerforatedShape{T},
        cable::CableData{T}) where {T <: Real}
    (; tubes, members) = cable
    F = typeof(nominal(zero(T)))
    met = @NamedTuple{k::Int, r::F, ρ::F, open::Bool}[]
    for (k, member) in enumerate(members)
        places[k] isa Circular || continue
        layers, metal = member.tubes, electrode(quantity, member)
        round = filler.holes[k] isa Circular
        r = !round ? zero(F) :
            metal === nothing ?
            nominal(maximum(hole -> far(hole, places[k].at(0)), outlines(quantity, member).holes)::T) :
            nominal(r_ex(layers[metal].shape))
        push!(met, (; k, r, ρ = one(F), open = metal === nothing))
        round || continue
        for l in (something(metal, 0) + 1):lastindex(layers)
            next = l < lastindex(layers) ? layers[l + 1] : first(tubes)
            ρ = reflection(quantity, layers[l].material, next.material)
            push!(met, (; k, r = nominal(r_ex(layers[l].shape)), ρ, open = false))
        end
    end
    filler.outer isa Circular || return met
    for l in eachindex(tubes)
        ρ = l == lastindex(tubes) ? one(F) :
            reflection(quantity, tubes[l].material, tubes[l + 1].material)
        push!(met,
            (; k = length(members) + 1,
                r = -nominal(r_ex(tubes[l].shape)), ρ, open = false))
        isone(ρ) && break
    end
    return met
end

"""
    orders(a, b, δ, ρ)
    orders(a, d, ρ)

Return the number of harmonic orders on a circle of the radius `a` for the images between it and a circle of the
radius `b`, with the axes `δ` apart. The two reflect together the part `ρ` of the field, the product of their
[`reflection`](@ref)s. The radius of a circle around the other is negative.

The image that both have reflected ``k`` times has the amplitude ``\\rho^k``. Its harmonics fall with the order ``n`` as
``q_k^n``, and ``N`` is the least number with ``\\rho^k q_k^N \\le 10^{-3}`` for every ``k \\ge 1``. The images approach one
point in each circle, and

```math
q_k \\le e^{-\\eta}, \\quad \\cosh \\eta = \\frac{\\left| \\delta^2 + a^2 - b^2 \\right|}{2 \\delta \\left| a \\right|}, \\qquad
q_k \\le \\frac{k + 1}{k + 1 + w}, \\quad w = \\frac{\\left| b \\right|}{\\left| a + b \\right|} .
```

The first limit alone gives ``N = \\ln(10^3 \\rho) / \\eta``, and it is the only one of two metals. The second is that of
circles in contact. With ``m = \\ln(10^3 \\rho)`` and ``L = -\\ln \\rho`` it gives the largest value of
``(m - (k - 1) L)(k + 1 + w) / w`` over ``k``. The method returns the smaller of the two numbers.

With the distance `d` from the center of the circle to a source, ``\\eta = \\left| \\ln (d / a) \\right|``.
"""
function orders(a, b, δ, ρ)
    m = log(1000ρ)
    # Concentric circles have no image above the order 0.
    (m <= 0 || iszero(δ)) && return zero(m)
    η = acosh(max(one(m), abs(δ^2 + a^2 - b^2) / (2δ * abs(a))))
    isone(ρ) && return m / η
    L, w = -log(ρ), abs(b / (a + b))
    contact = m <= (2 + w) * L ? m * (1 + 2 / w) : (m + (2 + w) * L)^2 / (4w * L)
    return min(m / η, contact)
end
function orders(a, d, ρ)
    m = log(1000ρ)
    return m <= 0 ? zero(m) : m / abs(log(d / abs(a)))
end

"""
$(TYPEDSIGNATURES)

Return the region between the conductors of a `cable` with members: the outline of its filler, with that of the
[`electrode`](@ref) of each member as a hole. A member without an electrode has its own outline. The solution of the
`quantity` is a method for the shapes of these outlines.
"""
function outlines(quantity::Type, cable::CableData{T}) where {T <: Real}
    holes = AbstractShape{T}[boundary(member.regions[something(
                                 electrode(quantity, member), lastindex(member.regions))])
                             for member in cable.members]
    return PerforatedShape{T}(boundary(first(cable.regions)), holes)
end

# The names of the outermost conductors of `cables`, for a message.
function outermost(cables::Vector{<:CableData})
    return mapreduce(vcat, cables; init = String[]) do (; regions, members)
        metal = findlast(region -> region.material isa CONDUCTOR, regions)
        return metal === nothing ? outermost(members) : [":$(regions[metal].tag)"]
    end
end

"""
$(TYPEDSIGNATURES)

Change a symmetric matrix `A` between the parts of an outline, in the rows and columns `places`, to the evenly spread source and those
that move on the outline. The evenly spread source has the share ``w_i / \\sum w`` on each part, and takes the first of the `places`. The others
are a unit source on a part and its opposite spread evenly.
"""
function spread!(A::AbstractMatrix, places::AbstractVector{Int}, w::Vector)
    whole, even = sum(w), first(places)
    for c in axes(A, 2)
        mean = sum(l -> w[l] * A[places[l], c], eachindex(w)) / whole
        for place in places
            A[place, c] -= mean
        end
        A[even, c] = mean
    end
    for r in axes(A, 1)
        mean = sum(l -> w[l] * A[r, places[l]], eachindex(w)) / whole
        for place in places
            A[r, place] -= mean
        end
        A[r, even] = mean
    end
    return A
end

# Take the Green's function between the parts of one outline out of the matrix `Λ` of the cable. The evenly spread source of the
# member keeps its entry.
function outline!(Λ::Matrix, places::Vector{Int}, w::Vector)
    spread!(Λ, places, w)
    own = Λ[places, places]
    Λ[places, places] .= 0
    Λ[first(places), first(places)] = first(own)
    return own
end

# The orders of the bore do not act on one another. The closed form for sectors has the sources that they move on the sectors in
# their entries, and these act on every order.
eliminated((; Λ, rows)::Union{SurfaceCurrent, BoundaryCharge}) = !isempty(last(rows)) && iszero(Λ[end, end])

# The rows and the columns of the matrix in which each filler of the cables is solved. Where the orders of the bore do not act
# on one another, `evaluate!` eliminates them, and they have columns only. The impedance of the metal in an outline takes two more matrices.
function unknowns(source::Union{SurfaceCurrent, BoundaryCharge})
    (; rows, own, members) = source
    outline = size(own) .* (1, source isa SurfaceCurrent ? 3 : 1)
    isempty(rows) && return outline
    bore = last(rows)
    filler = last(bore) - (eliminated(source) ? length(bore) : 0), last(bore)
    return max.(outline, filler, unknowns(members))
end
function unknowns(sources::Vector{<:Union{SurfaceCurrent, BoundaryCharge}})
    return mapfoldl(unknowns, (a, b) -> max.(a, b), sources; init = (0, 0))
end

"""
$(TYPEDSIGNATURES)

Return the reflection of the `layers` of a `cable`, given by their numbers, at the harmonic order ``n`` and their
transmission to the far side,

```math
R_n = \\frac{Z_n - z / n}{Z_n + z / n}, \\qquad
T_n = \\frac{2 z_\\mathrm{far} / n}{Z_n + z / n} \\, J_n,
```

where ``z`` is the constant of the medium on the `near` side at the order 1 and ``z_\\mathrm{far}``
that of the medium on the `far` side, in \\[Ω/m\\] or \\[m/F\\]. The layers are crossed in their order, from
the far side to the near one. ``Z_n`` is their input impedance with the load ``z_\\mathrm{far} / n``, and
``J_n`` the current or the charge in the load for a unit one at the near side. Each layer changes both by
[`loaded`](@ref), for the `formulas` of the quantity. The near side is the outer one where the field arrives
`inward`.
"""
function across(n::Int, formulas::Tuple, cable::CableData, layers::AbstractRange,
        near::Complex, far::Complex, inward::Bool, state)
    (; regions, tubes) = cable
    Z, J = far / n, one(far)
    for l in layers
        Z, passed = loaded(formulas..., n, regions[l], tubes[l], Z, inward, state)
        J *= passed
    end
    return (Z - near / n) / (Z + near / n), 2 * (far / n) * J / (Z + near / n)
end

"""
    loaded(internal, insulation, n, region, tube, Z, inward, state)
    loaded(shunt, n, region, tube, Z, inward, state)
    loaded(dielectric, n, region, tube, Z, state)

Return what a layer presents to a field of the harmonic order `n` with the load `Z` at its far side, and the part
of the current or of the charge that passes to the load. The layer is a `region` with its equivalent `tube`.

In the impedances, metal has the outer, inner and transfer impedances of the formula `internal`, and the field passes it:

```math
Z' = z_\\mathrm{near} - \\frac{z_\\mathrm{transfer}^2}{z_\\mathrm{far} + Z}.
```

In the potential coefficients, metal is at one potential. The field ends on it, and `loaded` returns zero twice.
An insulator or a semicon is a line in both, by the formula `insulation` or `shunt`, along the radius of its tube. A
method for the `region` of a sector replaces the tube for the sectors.
"""
@inline function loaded(
        internal::InternalImpedance.Formula, insulation::InsulationImpedance.Formula,
        n::Int, region::Solid, tube, Z::Complex, inward::Bool, state)
    tube.material isa CONDUCTOR || return loaded(insulation, n, region, tube, Z, state)
    (; inner, outer, transfer) = internal(n, region, tube, state)
    near, far = inward ? (outer, inner) : (inner, outer)
    return near - transfer^2 / (far + Z), transfer / (far + Z)
end
@inline function loaded(
        shunt::Shunt.Formula, n::Int, region::Solid, tube, Z::Complex, ::Bool, state)
    tube.material isa CONDUCTOR && return zero(Z), zero(Z)
    return loaded(shunt, n, region, tube, Z, state)
end
@inline function loaded(
        dielectric::Union{InsulationImpedance.Formula, Shunt.Formula}, n::Int,
        ::Solid, tube, Z::Complex, state)
    return dielectric(n, tube.shape, dielectric(n, medium(state, tube.material)...), Z)
end

"""
$(TYPEDSIGNATURES)

Add to `M` the terms of the members of a cable and of the field in its filler, and write into `R` and `S` of the `source` what
they show at the bore.

# Equations

Every conductor is at one potential along its outline. The sources ``\\mathbf q`` that move on the outlines, for a unit current or charge of
each conductor, are the solution of

```math
\\mathbf q = \\mathbf S + \\mathbf R\\, \\mathbf x, \\qquad
\\mathbf x = \\boldsymbol\\Lambda_0 + \\boldsymbol\\Lambda\\, \\mathbf q,
```

where ``\\mathbf R`` and ``\\mathbf S`` are those of the members. ``z\\mathbf x`` is the field of the others at each outline, with the constant ``z`` of the
filler. ``\\boldsymbol\\Lambda_0`` has the columns of the Green's function [`Λ`](@ref) for the evenly spread sources, and ``\\boldsymbol\\Lambda`` those for the moved ones. In
both, the bore is at zero potential. The layers around the filler leave a potential on it, and the sources at the bore have ``R_n = n (1 + \\rho_n)`` at the order ``n``, with the
reflection ``\\rho_n`` of [`across`](@ref). For the charges it is zero under a screen. The entries of `M` are increased by

```math
z \\left( \\boldsymbol\\Lambda_{00} + \\boldsymbol\\Lambda_0^\\mathsf{T} \\mathbf q
    + \\mathbf S^\\mathsf{T} \\mathbf x \\right) .
```

The first two terms are the mean potential on the outline of each member. By reciprocity, the third is what the
conductors of a member receive through its own sources ``\\mathbf S`` [Hoidalen2025](@cite).

A field that enters through the bore is that of a unit source of each order at the bore. It gives the other columns of ``\\mathbf q``, and with them `R`.

The orders of the bore do not act on one another, except in the closed form for sectors. They are then eliminated, and the matrix that is factorized has the rows of
the members ``h`` alone, with the bore ``b``:

```math
\\left( \\mathbf I - \\mathbf R_h \\left( \\boldsymbol\\Lambda_{hh}
    + \\boldsymbol\\Lambda_{hb} \\mathbf R_b \\boldsymbol\\Lambda_{bh} \\right) \\right) \\mathbf q_h
    = \\mathbf S + \\mathbf R_h \\left( \\boldsymbol\\Lambda_{h0}
    + \\boldsymbol\\Lambda_{hb} \\mathbf R_b \\boldsymbol\\Lambda_{b0} \\right) .
```

# Arguments

- `M`: matrix of the conductors of the cable, in \\[Ω/m\\] or \\[m/F\\]. The conductors around the filler have
  no field in it.
- `source`: `SurfaceCurrent` or `BoundaryCharge` of the cable.
- `formulas`: formulas of the quantity.
- `cable`: data of the cable.
- `z`, `around`: constants of the filler and of the medium around the cable at the order 1.
- `state`: computation at the frequency.
"""
function evaluate!(M::AbstractMatrix, source::Union{SurfaceCurrent, BoundaryCharge},
        formulas::Tuple, cable::CableData, z::Complex, around::Complex, state)
    (; rows, R, S, members) = source
    (; matrix, returned, pivots) = state.buffers.filler
    q, P, U, bore = sources(source), length(members), last(last(rows)), last(rows)
    even, moved = 1:P, (P + 1):(P + U)
    @views Λ₀₀, Λ₀, Λ = source.Λ[even, even], source.Λ[moved, even], source.Λ[moved, moved]
    n = sum(length, cable.members)
    entering = (n + 1):size(q, 2)
    gate = bore[1:length(entering)]
    k = 0
    for (member, inside) in zip(cable.members, members)
        own = (k + 1):(k += length(member))
        assemble!(view(M, own, own), inside, formulas, member, z, state)
    end
    # The layers around the filler, from the outside in.
    layers = length(cable.tubes):-1:2
    for n in 1:(length(bore) ÷ 2)
        returned[n] = n * (1 + first(across(n, formulas, cable, layers, z, around, false, state)))
    end
    alone = eliminated(source)
    held = 1:(alone ? U - length(bore) : U)
    A = view(matrix, held, 1:U)
    for (β, inside) in enumerate(members)
        own, k = rows[β], 0
        @views mul!(A[own, :], inside.R, Λ[own, :], -1, 0)
        @views mul!(q[own, entering], inside.R, Λ[own, gate])
        for (κ, member) in enumerate(cable.members), j in (k + 1):(k += length(member))

            @views mul!(q[own, j], inside.R, Λ₀[own, κ])
            κ == β && (@views q[own, j] .+= inside.S[:, j - k + length(member)])
        end
    end
    if alone
        # The field of the sources at the bore on the members.
        for (l, row) in enumerate(bore)
            @views A[:, row] .*= returned[(l + 1) ÷ 2]
        end
        k = 0
        for (κ, member) in enumerate(cable.members), j in (k + 1):(k += length(member))

            @views mul!(q[held, j], A[:, bore], Λ₀[bore, κ], -1, true)
        end
        @views mul!(A[:, held], A[:, bore], Λ[bore, held], true, true)
    else
        for (l, row) in enumerate(bore)
            r, k = returned[(l + 1) ÷ 2], 0
            @views A[row, :] .= .-r .* Λ[row, :]
            @views q[row, entering] .= r .* Λ[row, gate]
            for (κ, member) in enumerate(cable.members), j in (k + 1):(k += length(member))

                q[row, j] = r * Λ₀[row, κ]
            end
        end
    end
    for l in held
        A[l, l] += 1
    end
    isempty(held) || @views ldiv!(factorize!(A[:, held], pivots), q[held, :])
    if alone
        @views mul!(q[bore, :], Λ[bore, held], q[held, :])
        k = 0
        for (κ, member) in enumerate(cable.members), j in (k + 1):(k += length(member))

            @views q[bore, j] .+= Λ₀[bore, κ]
        end
        for (l, row) in enumerate(bore)
            @views q[row, :] .*= returned[(l + 1) ÷ 2]
        end
    end
    k = 0
    for (κ, member) in enumerate(cable.members), j in (k + 1):(k += length(member))

        i = 0
        for (β, (target, inside)) in enumerate(zip(cable.members, members))
            own = (i + 1):(i += length(target))
            mean = complex(Λ₀₀[β, κ])
            for l in 1:U
                mean += Λ₀[l, β] * q[l, j]
            end
            @views M[own, j] .+= z * mean
            # A round conductor without members has its evenly spread source alone.
            isempty(target.members) && isempty(inside.own) && continue
            for (m, row) in enumerate(rows[β])
                x = complex(Λ₀[row, κ])
                for l in 1:U
                    x += Λ[l, row] * q[l, j]
                end
                @views M[own, j] .+= z * x .* inside.S[m, :]
            end
        end
        for (m, row) in enumerate(gate)
            S[m, j] = Λ₀[row, κ]
        end
    end
    inside = 1:length(entering)
    @views mul!(S[inside, 1:n], Λ[gate, :], q[:, 1:n], true, true)
    @views R[inside, inside] .= Λ[gate, gate]
    @views mul!(R[inside, inside], Λ[gate, :], q[:, entering], true, true)
    return M
end

"""
$(TYPEDSIGNATURES)

Compute what a cable with an outline that is no circle shows around it, into `R` and `S` of the `source`, and add to `M` the
terms of the cable inside its outline and those in series with its sources.

The parts of the outline are at one potential. With the matrix ``\\mathbf B`` of their potentials over the constant ``z`` of the medium
`around` the cable, the evenly spread source 0 and the moved ones ``m`` give

```math
\\mathbf R = -\\mathbf B_{mm}^{-1}, \\qquad \\mathbf S = \\mathbf R\\, \\mathbf B_{m0}, \\qquad
M \\leftarrow M + D_{00} + z\\, \\mathbf B_{0m} \\mathbf S .
```

``\\mathbf B`` is the sum of the Green's function `own` and of ``\\mathbf D / z``, the terms of [`series!`](@ref) with each part.
"""
function evaluate!(M::AbstractMatrix, source::Union{SurfaceCurrent, BoundaryCharge},
        formulas::Tuple, cable::CableData, around::Complex, state)
    (; w, own, R, S) = source
    (; matrix, pivots) = state.buffers.filler
    n = length(w)
    B = view(matrix, 1:n, 1:n)
    series!(B, M, source, formulas, cable, around, state)
    spread!(B, 1:n, w)
    M .+= B[1, 1]
    B .= B ./ around .+ own
    moved = 2:n
    @views S .= .-B[moved, 1]
    fill!(R, 0)
    for l in axes(R, 1)
        R[l, l] = -1
    end
    factor = @views factorize!(B[moved, moved], pivots)
    ldiv!(factor, S)
    ldiv!(factor, R)
    for j in axes(M, 2)
        mean = zero(around)
        for l in moved
            mean += B[1, l] * S[l - 1, j]
        end
        @views M[:, j] .+= around * mean
    end
    return M
end
