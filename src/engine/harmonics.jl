"""
$(TYPEDEF)

The solution of the field between circles in a circle, for the currents of a [`Proximity`](@ref) or the charges
of a [`BoundaryCharge`](@ref). It is the geometry alone, computed once. The field between the
circles is that of a source on the axis of each, of the harmonic order 0, and of the harmonics of the orders 1 to
``N`` that leave each circle and the bore.

`Harmonics(filler, N, n)` takes a filler whose holes and outline are circles, the number of orders `N` of each
hole and then of the bore, and the number of conductors `n` in each hole.

Each order has two rows, the amplitudes of its cosine and of its sine. An amplitude is the value of its field
on the circle. The conductors of one hole have equal columns.

$(TYPEDFIELDS)
"""
struct Harmonics{T <: Real}
    "Rows of the orders of each hole, and then those of the bore."
    rows::Vector{UnitRange{Int}}
    "Columns of the conductors of each hole."
    columns::Vector{UnitRange{Int}}
    """
    Term ``\\ln(c / d)`` of the order 0 between two holes, with the radius ``c`` of the bore. The distance
    ``d`` is that of their axes, or the radius of a hole on the diagonal.
    """
    Λ::Matrix{T}
    "Translation ``\\mathbf K`` of the field that leaves each circle onto the others."
    K::Matrix{T}
    "Field ``\\mathbf t`` of the source of each conductor on the circles of the others."
    t::Matrix{T}
    "Value ``\\mathbf o`` of the field that leaves each circle on the axis of each conductor."
    o::Matrix{T}
end

function Harmonics(filler::PerforatedShape{T, Circular{T}, Circular{T}}, N::Vector{Int},
        n::Vector{Int}) where {T <: Real}
    (; outer, holes) = filler
    ranges(counts) = [(stop - n + 1):stop for (stop, n) in zip(cumsum(counts), counts)]
    rows, columns = ranges(2N), ranges(n)
    P, U, c = length(holes), 2sum(N), outer.r
    # The axis of each hole from that of the bore, and its radius.
    q,
    b = Complex{T}[hole.at(0) - outer.at(0) for hole in holes], T[hole.r for hole in holes]
    Λ = T[log(c / (β == κ ? b[β] : abs(q[β] - q[κ]))) for β in 1:P, κ in 1:P]
    K, t, o = zeros(T, U, U), zeros(T, U, sum(n)), zeros(T, U, sum(n))
    pair(β, ν) = rows[β][(2ν - 1):2ν]
    # A binomial coefficient has the type of its nominal value.
    choose(n, k) = binomial(oftype(nominal(c), n), k)
    for β in eachindex(rows), ν in 1:N[β]

        for κ in eachindex(rows), μ in 1:N[κ]

            if β == κ
                continue
            elseif β <= P && κ <= P
                δ = q[β] - q[κ]
                z = choose(ν + μ - 1, μ) * (b[β] / -δ)^ν * (b[κ] / δ)^μ
                K[pair(κ, μ), pair(β, ν)] .= [real(z) -imag(z); -imag(z) -real(z)]
            elseif β <= P && μ >= ν
                z = choose(μ - 1, ν - 1) * (b[β] / c)^ν * (q[β] / c)^(μ - ν)
                K[pair(κ, μ), pair(β, ν)] .= [real(z) -imag(z); imag(z) real(z)]
            elseif β > P && μ <= ν
                z = choose(ν, μ) * (q[κ] / c)^(ν - μ) * (b[κ] / c)^μ
                K[pair(κ, μ), pair(β, ν)] .= [real(z) imag(z); -imag(z) real(z)]
            end
        end
        for j in 1:P
            j == β && continue
            ζ = β <= P ? conj((b[β] / (q[j] - q[β]))^ν) : (q[j] / c)^ν
            o[pair(β, ν), columns[j]] .= (real(ζ), imag(ζ))
            t[pair(β, ν), columns[j]] .= (real(ζ) / ν, imag(ζ) / ν)
        end
    end
    return Harmonics{T}(rows, columns, Λ, K, t, o)
end

"""
$(TYPEDSIGNATURES)

Return the number of harmonic orders of each hole of a `filler`, and then of its bore, for the `quantity`.

Each number is the largest that [`between`](@ref) returns for the [`surfaces`](@ref) of the member, or of the bore, with
those of the others.

Of two circles, the smaller one needs fewer orders, about in proportion to the radii. Both have 60 where the smaller one
needs more, and the method then warns once. For two conductors this is so at a gap below 0.4 % to 1.3 % of the smaller radius.
No number of orders is enough for the capacitance between conductors in contact, and the warning gives their names. For
insulations it gives the number of orders that they need.

A conductor whose outline is no circle has its current or its charge on its axis. Its order is 0, and it is a point for
the others. A bore of another outline has the order 0 too.

An `order` that the caller gives replaces these numbers without a warning, and the order 0 of an outline that is no
circle stays.

# Arguments

- `quantity`: [`Proximity`](@ref) or [`BoundaryCharge`](@ref).
- `filler`: region between the conductors of the `cable`, from [`outlines`](@ref).
- `circles`: the same region with the [`equivalent_tubular`](@ref) of each hole and of the outline.
- `cable`: data of the cable.
- `order`: the option of the formula, `()` without a value.
- `N`: number of orders of the external field at the outer surface of the cable. The bore has at least as
  many, because each order passes the layers around the filler by itself.
"""
function orders(quantity::Type{Q}, filler::PerforatedShape{T},
        circles::PerforatedShape{T, Circular{T}, Circular{T}},
        cable::CableData{T}, order, N::Int) where {Q, T <: Real}
    order === () || return Int[outline isa Circular ? order : 0
               for outline in AbstractShape{T}[filler.holes; filler.outer]]
    # No number is the last for two conductors in contact. With 60, the capacitances of insulated cores beside a bare
    # wire on a screen are within 1e-9 of those with 240. Those of cores whose semicons touch are 1 % below.
    limit = 60
    (; id, regions, members) = cable
    met = surfaces(quantity, filler, cable)
    # The bore follows the holes, on its own axis.
    q = [[nominal(hole.at(0) - circles.outer.at(0)) for hole in circles.holes]; 0]
    counts = [zeros(Int, length(members)); filler.outer isa Circular ? N : 0]
    needed, touching = limit, Tuple{Int, Int}[]
    for j in eachindex(met), i in 1:(j - 1)

        here, there = met[i], met[j]
        here.k == there.k && continue
        δ, ρ, open = abs(q[here.k] - q[there.k]), here.ρ * there.ρ, here.open || there.open
        n, n′ = between(here.r, there.r, δ, ρ, open), between(there.r, here.r, δ, ρ, open)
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
    terms, formula = computed(quantity)
    if !isempty(touching)
        bore = findfirst(region -> ends(quantity, region.material), regions)
        names = [[join(outermost([member]), ", ") for member in members];
                 ":$(regions[something(bore, end)].tag)"]
        pairs = join(("$(names[k]) and $(names[l])" for (k, l) in touching), ", ")
        @warn "the coaxial formulation computes the $terms of the cable $id at $limit harmonic orders, because $pairs touch or nearly touch"
    elseif needed > limit
        @warn "the coaxial formulation computes the $terms of the cable $id at $limit harmonic orders, where its surfaces need $needed. Give the option `order` of `$formula` for more orders."
    end
    return counts
end

"""
$(TYPEDSIGNATURES)

Return the circles in and around a `filler` that reflect a part of the field of the `quantity`. Each has the number `k` of
its hole, or of the bore after the holes, its nominal radius `r` \\[m\\] and the reflected part `ρ`. The radius of a
circle around the holes is negative.

A member has the circle around its metal ([`reach`](@ref)) with ``\\rho = 1``, and the outer surface of each tube outside
it. In a member without metal of its own, the conductors lie anywhere in the first circle, and `open` is `true`. The bore
has the outer surface of each tube from the filler to the first conductor. The medium around the cable is not known here,
and the outer surface of its last tube has ``\\rho = 1``. A hole that is no circle is a point, and a bore that is no circle
is left out.
"""
function surfaces(quantity::Type{Q}, filler::PerforatedShape{T},
        cable::CableData{T}) where {Q, T <: Real}
    (; tubes, members) = cable
    F = typeof(nominal(zero(T)))
    met = @NamedTuple{k::Int, r::F, ρ::F, open::Bool}[]
    for (k, member) in enumerate(members)
        layers, metal = member.tubes, electrode(quantity, member)
        round = filler.holes[k] isa Circular
        r = round ? reach(quantity, member) : zero(F)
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
$(TYPEDSIGNATURES)

Return the part of a field of the `quantity` that the outer surface of a tube reflects, from the materials `inside` and
`outside` it,

```math
\\rho = \\frac{\\left| \\kappa - \\kappa' \\right|}{\\kappa + \\kappa'},
```

with the [`constant`](@ref) ``\\kappa`` of each. It is 1 where one of them [`ends`](@ref) the field.
"""
function reflection(quantity::Type{Q}, inside::Material, outside::Material) where {Q}
    κ, κ′ = nominal(constant(quantity, inside)), nominal(constant(quantity, outside))
    return ends(quantity, inside) || ends(quantity, outside) ? one(κ) :
           abs(κ - κ′) / (κ + κ′)
end

"""
$(TYPEDSIGNATURES)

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
``(m - (k - 1) L)(k + 1 + w) / w`` over ``k``. `between` returns the smaller of the two numbers.

With `open`, the conductors lie anywhere in one of the circles, and ``\\eta = \\left| \\ln (d / a) \\right|``. The distance ``d``
is that from the center of the circle `a` to the nearest metal of the other, or from the center of the bore to the farthest.
"""
function between(a, b, δ, ρ, open::Bool)
    m = log(1000ρ)
    m <= 0 && return zero(m)
    open && return m / abs(log(abs(δ - sign(a) * abs(b)) / abs(a)))
    # Concentric circles have no image above the order 0.
    iszero(δ) && return zero(m)
    η = acosh(max(one(m), abs(δ^2 + a^2 - b^2) / (2δ * abs(a))))
    isone(ρ) && return m / η
    L, w = -log(ρ), abs(b / (a + b))
    contact = m <= (2 + w) * L ? m * (1 + 2 / w) : (m + (2 + w) * L)^2 / (4w * L)
    return min(m / η, contact)
end

"""
$(TYPEDSIGNATURES)

Return the nominal radius of the circle about the axis of a cable around its metal \\[m\\]: the outer radius of its
[`electrode`](@ref) for the `quantity`, or the circle around those of its members where it has none of its own.
"""
function reach(quantity::Type, cable::CableData)
    (; tubes, members) = cable
    l = electrode(quantity, cable)
    l === nothing || return nominal(r_ex(tubes[l].shape))
    axis = centroid(cable)
    return maximum(
        member -> nominal(abs(centroid(member) - axis)) + reach(quantity, member), members)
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

# The rows and the columns of the matrix in which a solution is computed.
unknowns(::Nothing) = (0, 0)
# The bore has columns only, because `evaluate!` eliminates its orders.
unknowns((; rows, K)::Harmonics) = (first(last(rows)) - 1, size(K, 2))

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

Add to `M` the terms of the members of a cable and of the field in its filler. Write what they show at the bore into
`R` and `S` of the `field`, a [`Proximity`](@ref) or a [`BoundaryCharge`](@ref).

The amplitudes ``\\mathbf y`` of the orders that leave the circles, for a unit current or charge of each
conductor, are the solution of

```math
(\\mathbf I - \\mathbf R \\mathbf K) \\, \\mathbf y = \\mathbf S + z \\, \\mathbf R \\, \\mathbf t, \\qquad
\\mathbf x = \\mathbf K \\mathbf y + z \\, \\mathbf t,
```

where ``\\mathbf R`` and ``\\mathbf S`` are those of the members. The bore returns the field that the layers around the
filler reflect, by [`across`](@ref). ``\\mathbf x`` is the field incident on each circle, and ``z`` the constant of the
filler. The entries of `M` are increased by

```math
z \\, \\Lambda + \\mathbf o^\\mathsf{T} \\mathbf y + \\frac{1}{z} \\, \\mathbf S^\\mathsf{T} \\mathbf N \\, \\mathbf x .
```

The first term is that of the order 0. The second is the field on the axis of each member. By reciprocity, the third
is the field that the conductors inside a member receive through its layers [Hoidalen2025](@cite). The diagonal matrix
``\\mathbf N`` has the order of each row.

A unit field of each order that enters through the bore gives the other columns of ``\\mathbf y``, and with them `R`.

The bore ``b`` has no field on itself, and ``\\mathbf K_{bb} = 0``. Its amplitudes are eliminated, and the matrix that is
factorized has the rows of the holes ``h`` alone:

```math
\\begin{aligned}
\\mathbf y_b &= \\mathbf R_b \\left( \\mathbf K_{bh} \\mathbf y_h + z \\, \\mathbf t_b \\right), \\\\
\\left( \\mathbf I - \\mathbf R_h \\left( \\mathbf K_{hh} + \\mathbf K_{hb} \\mathbf R_b \\mathbf K_{bh} \\right) \\right) \\mathbf y_h
    &= \\mathbf S + z \\, \\mathbf R_h \\left( \\mathbf t_h + \\mathbf K_{hb} \\mathbf R_b \\mathbf t_b \\right) .
\\end{aligned}
```

# Arguments

- `M`: matrix of the conductors of the cable, in \\[Ω/m\\] or \\[m/F\\]. The conductors around the filler have
  no field in it.
- `harmonics`: geometry of the circles.
- `y`: the amplitudes, a field of `field`.
- `field`: `Proximity` or `BoundaryCharge` of the cable.
- `formulas`: formulas of the quantity.
- `cable`: data of the cable.
- `z`, `around`: constants of the filler and of the medium around the cable at the order 1.
- `state`: computation at the frequency.
"""
function evaluate!(
        M::AbstractMatrix, harmonics::Harmonics, y::Matrix, field, formulas::Tuple,
        cable::CableData, z::Complex, around::Complex, state)
    (; rows, columns, Λ, K, t, o) = harmonics
    (; R, S, members) = field
    (; matrix, reflected, pivots) = state.buffers.filler
    # The layers around the filler, from the outside in.
    layers = length(cable.tubes):-1:2
    for (own, member, inside) in zip(columns, cable.members, members)
        assemble!(view(M, own, own), inside, formulas, member, z, state)
    end
    for κ in eachindex(columns), β in eachindex(columns)

        @views M[columns[β], columns[κ]] .+= z * Λ[β, κ]
    end
    U = size(t, 1)
    conductors, entering = axes(t, 2), (size(t, 2) + 1):size(y, 2)
    bore = last(rows)
    holes, gate = 1:(first(bore) - 1), bore[1:length(entering)]
    A = view(matrix, holes, 1:U)
    for (β, member) in enumerate(members)
        own = rows[β]
        @views mul!(A[own, :], member.R, K[own, :], -1, 0)
        @views mul!(y[own, conductors], member.R, t[own, :], z, 0)
        @views y[own, columns[β]] .+= member.S
        @views mul!(y[own, entering], member.R, K[own, gate])
    end
    for n in 1:(length(bore) ÷ 2)
        reflected[n], _ = across(n, formulas, cable, layers, z, around, false, state)
        @views A[:, bore[(2n - 1):2n]] .*= reflected[n]
    end
    if !isempty(holes)
        # The field that the bore returns to the holes.
        @views mul!(y[holes, conductors], A[:, bore], t[bore, :], -z, true)
        @views mul!(A[:, holes], A[:, bore], K[bore, holes], true, true)
        for l in holes
            A[l, l] += 1
        end
        @views ldiv!(factorize!(A[:, holes], pivots), y[holes, :])
    end
    @views mul!(y[bore, :], K[bore, holes], y[holes, :])
    @views y[bore, conductors] .+= z .* t[bore, :]
    for (l, row) in enumerate(bore)
        @views y[row, :] .*= reflected[(l + 1) ÷ 2]
    end
    @views mul!(M[conductors, conductors], transpose(o), y[:, conductors], true, true)
    for (β, member) in enumerate(members)
        # The current or the charge of a cable without members is on its axis.
        isempty(member.members) && continue
        for j in conductors, (l, row) in enumerate(rows[β])

            x = z * t[row, j]
            for k in 1:U
                x += K[row, k] * y[k, j]
            end
            @views M[columns[β], j] .+= ((l + 1) ÷ 2 * x / z) .* member.S[l, :]
        end
    end
    inside = 1:length(entering)
    @views mul!(S[inside, conductors], K[gate, :], y[:, conductors])
    @views S[inside, conductors] .+= z .* t[gate, :]
    @views mul!(R[inside, inside], K[gate, :], y[:, entering])
    return M
end
