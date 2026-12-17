"""
$(TYPEDEF)

The proximity effect in the filler of a cable, for the magnetic or the electric field. The bodies
are the members of the cable and then its bore. Each body reflects the harmonic orders 1 to
``N`` of the field onto the others. The currents or the charges of the members are the sources
of the field, and the reflected field at the axes of the members is the image matrix ``\\mathbf A`` of [`evaluate!`](@ref evaluate!(::Proximity)).

`Proximity{T}(data, N)` computes the geometric terms of the filler of the cable `data` and
allocates the rest. At ``N = 0``, the image matrix is zero. The arrays of a cable without
members are empty.

Each order of a body has two rows, the amplitudes of its cosine and of its sine. The rows run
over the amplitudes, then over the orders, then over the bodies. The matrices ``\\mathbf t``,
``\\mathbf o`` and ``\\mathbf x`` have one column per member.

$(TYPEDFIELDS)
"""
struct Proximity{T <: Real}
    """
    Radius of the gap term of each pair of members \\[m\\]: the distance between their axes,
    or the outer radius of one member.
    """
    d::Matrix{T}
    "Translation ``\\mathbf K`` of the field reflected by each body onto the others."
    K::Matrix{T}
    "Field ``\\mathbf t`` of the source of each member on the other bodies."
    t::Matrix{T}
    "Value ``\\mathbf o`` of the field reflected by each body at the axis of each member."
    o::Matrix{T}
    "Reflection ``R_n`` of each body, by amplitude, order and body."
    R::Array{Complex{T}, 3}
    "Reflected fields ``\\mathbf x``."
    x::Matrix{Complex{T}}
    "Image matrix ``\\mathbf A``, one row and one column per member."
    A::Matrix{Complex{T}}
    "The matrix ``\\mathbf I - \\mathbf R \\mathbf K``, overwritten by its LU decomposition."
    matrix::Matrix{Complex{T}}
    "Row interchanges of the LU decomposition."
    pivots::Vector{BlasInt}
    "Proximity effect in each member."
    members::Vector{Proximity{T}}
end

function Proximity{T}(data::CableData{T}, N::Int) where {T <: Real}
    (; tubes) = data
    # The cables of a system are in the media of the problem, outside any filler.
    members = isempty(tubes) ? CableData{T}[] : data.members
    P = length(members)
    B = P == 0 ? 0 : P + 1
    # The axis of each member from that of the bore, and its outer radius.
    q = Complex{T}[complex((centroid(member) .- centroid(data))...) for member in members]
    b = T[last(member.tubes).r_ex for member in members]
    d = T[β == κ ? b[β] : abs(q[β] - q[κ]) for β in 1:P, κ in 1:P]
    K, t, o = zeros(T, 2, N, B, 2, N, B), zeros(T, 2, N, B, P), zeros(T, 2, N, B, P)
    for β in 1:B, ν in 1:N
        # The outer radius of the filler. A binomial coefficient has the type of its nominal
        # value.
        c = first(tubes).r_ex
        choose(n, k) = binomial(oftype(nominal(c), n), k)
        for κ in 1:B, μ in 1:N

            if β == κ
                continue
            elseif β <= P && κ <= P
                δ = q[β] - q[κ]
                z = choose(ν + μ - 1, μ) * (b[β] / -δ)^ν * (b[κ] / δ)^μ
                K[:, μ, κ, :, ν, β] .= [real(z) -imag(z); -imag(z) -real(z)]
            elseif β <= P && μ >= ν
                z = choose(μ - 1, ν - 1) * (b[β] / c)^ν * (q[β] / c)^(μ - ν)
                K[:, μ, κ, :, ν, β] .= [real(z) -imag(z); imag(z) real(z)]
            elseif β > P && μ <= ν
                z = choose(ν, μ) * (q[κ] / c)^(ν - μ) * (b[κ] / c)^μ
                K[:, μ, κ, :, ν, β] .= [real(z) imag(z); -imag(z) real(z)]
            end
        end
        for j in 1:P
            j == β && continue
            ζ = β <= P ? conj((b[β] / (q[j] - q[β]))^ν) : (q[j] / c)^ν
            o[:, ν, β, j] .= (real(ζ), imag(ζ))
            t[:, ν, β, j] .= (real(ζ) / ν, imag(ζ) / ν)
        end
    end
    U = 2N * B
    return Proximity{T}(
        d, reshape(K, U, U), reshape(t, U, P), reshape(o, U, P),
        zeros(Complex{T}, 2, N, B), zeros(Complex{T}, U, P), zeros(Complex{T}, P, P),
        Matrix{Complex{T}}(undef, U, U), Vector{BlasInt}(undef, U),
        Proximity{T}[Proximity{T}(member, N) for member in data.members])
end

"""
$(TYPEDSIGNATURES)

Compute the image matrix from the reflections of the bodies. The reflected
fields ``\\mathbf x`` are the solution of

```math
(\\mathbf I - \\mathbf R \\mathbf K) \\mathbf x = \\mathbf R \\mathbf t, \\qquad
\\mathbf A = \\mathbf o^\\mathsf{T} \\mathbf x,
```

where ``\\mathbf R`` is the diagonal of the reflections, ``\\mathbf K`` translates the field
reflected by each body onto the others, ``\\mathbf t`` is the field of the sources of the
members, and ``\\mathbf o`` gives the reflected fields at the axes of the members
[Hoidalen2025](@cite).

# Arguments

- `proximity`: geometric terms, reflections `R` and arrays of the proximity effect.

# Returns

- The image matrix `A` \\[dimensionless\\].
"""
function evaluate!(proximity::Proximity)
    (; K, t, o, R, x, A, matrix, pivots) = proximity
    isempty(R) && return A
    for l in axes(K, 2), k in axes(K, 1)

        matrix[k, l] = (k == l) - R[k] * K[k, l]
    end
    for j in axes(t, 2), k in axes(t, 1)

        x[k, j] = R[k] * t[k, j]
    end
    ldiv!(factorize!(matrix, pivots), x)
    for j in axes(x, 2), i in axes(o, 2)

        A[i, j] = sum(o[k, i] * x[k, j] for k in axes(o, 1))
    end
    return A
end

# The admittivity of a material at the frequency and the temperature of the computation.
function admittivity(state::Computation{<:CoaxialFormulation, T}, material::Material) where {T <:
                                                                                             Real}
    return admittivity(state.formulation, material, state.f, state.problem.temperature)::Complex{T}
end

"""
$(TYPEDSIGNATURES)

Return the input impedance \\[Ω/m\\] of the `tubes` of a cable, crossed in their order, at the
harmonic order ``n``, with the load `Z` on the far side. With the shunt as `dielectric`, the
value is a potential coefficient \\[m/F\\]. A dielectric transforms the
load as a line, and a conductor by its surface terms.
"""
function across(n::Int, conductor::F, dielectric, state, tubes, Z::Complex,
        outward::Bool) where {F}
    s = typeof(Z)(im * (2 * π * state.f))
    for (; r_in, r_ex, material) in tubes
        ŷ, ẑ = admittivity(state, material), s * (μ₀ * material.mu_r)
        if material isa CONDUCTOR
            (; inner, outer, transfer) = conductor(n, r_in, r_ex, ŷ, ẑ)
            near, far = outward ? (inner, outer) : (outer, inner)
            Z = far - transfer^2 / (near + Z)
        else
            Z = dielectric(n, r_in, r_ex, dielectric(n, ŷ, ẑ, s), Z)
        end
    end
    return Z
end

"""
$(TYPEDSIGNATURES)

Compute the image matrix of the filler of `cable` for one field. Each body reflects the field of
the order ``n`` by

```math
R_n = \\frac{Z_n - z_n}{Z_n + z_n},
```

where ``z_n`` is the constant of the filler at that order and ``Z_n`` what the body presents to
it, from [`across`](@ref). For the magnetic field, ``z_n = \\hat{z}_f / (2 \\pi n)`` with the
impedivity ``\\hat{z}_f`` of the filler \\[Ω/m\\]. For the electric field,
``z_n = s / (2 \\pi n \\hat{y}_f)`` with its admittivity ``\\hat{y}_f`` \\[S/m\\]. A member is
crossed from the medium on its axis outward, and the bore from the medium around the cable
inward.

# Arguments

- `proximity`: proximity effect in the filler of the cable.
- `conductor`: formula of the surface terms of a conductor.
- `dielectric`: formula of a dielectric layer, the insulation impedance or the shunt.
- `cable`: the cable.
- `around`: impedivity of the medium around the cable \\[Ω/m\\].
- `state`: computation at the frequency.

# Returns

- The image matrix `A` \\[dimensionless\\].

# Notes

The medium beyond a cable is free space. A member with members of its own presents its tubes,
with its filler inside them.
"""
function evaluate!(proximity::Proximity, conductor::F, dielectric, cable::CableData,
        around::Complex, state) where {F}
    (; R) = proximity
    (; tubes, members) = cable
    filler = first(tubes).material
    s = typeof(around)(im * (2 * π * state.f))
    for n in axes(R, 2)
        z_n = dielectric(n, admittivity(state, filler), s * (μ₀ * filler.mu_r), s)
        # The bore, crossed inward from the medium around the cable.
        bore = Iterators.reverse(view(tubes, 2:length(tubes)))
        Z = across(n, conductor, dielectric, state, bore, around / (2π * n), false)
        R[:, n, end] .= (Z - z_n) / (Z + z_n)
        for (β, member) in enumerate(members)
            # The medium on the axis of a member is its first tube, or free space inside a
            # conductor.
            (; material) = first(member.tubes)
            hollow = material isa CONDUCTOR
            ẑ = s * μ₀ * (hollow ? one(material.mu_r) : material.mu_r)
            Z = across(n, conductor, dielectric, state,
                view(member.tubes, (hollow ? 1 : 2):length(member.tubes)), ẑ / (2π * n), true)
            R[:, n, β] .= (Z - z_n) / (Z + z_n)
        end
    end
    return evaluate!(proximity)
end

"""
$(TYPEDSIGNATURES)

Check the interiors of the cables for the recipes of the formulation at the frequencies of
the problem, before the loop. Whether the circles overlap or touch within `tolerance` is
tested on the `nominal` positions and radii, by the predicates `isdisjoint`, `⊆` and
`istangent` of the data model.

The body of a member is its tubes out to the last one that is a conductor or whose medium
differs from the filler's. A medium differs by its relative permeability, or by
its admittivity at a frequency of the problem. The body of the bore begins at the innermost
tube outside the filler that is a conductor or whose medium differs.
Above order 0, the expansions about the members' axes converge outside these bodies. They
do not converge where the conductor of a member touches that of another member or of the
bore. Above order 0, the method warns once for each member with members of its own. It
computes the interior of such a member as shielded by the conductor of that member.

# Arguments

- `system`: the [`CableData`](@ref) of the system.
- `formulation`: coaxial formulation, with its formulas and their orders.
- `problem`: line-parameters problem, with its frequencies and temperature.

# Returns

- `system`, unchanged.

# Errors

- Throws `ArgumentError` above order 0 when the bodies of two members overlap, or a member's
  body overlaps the bore's.
- Throws `ArgumentError` above order 0 when the outermost conductor of a member touches that
  of another member or the bore's conductor.
"""
function validate(system::CableData, formulation::CoaxialFormulation,
        problem::LineParametersProblem)
    # The impedances take the order of the insulation-impedance formula, the potentials that of
    # the shunt.
    orders = (
        formulation.insulation_impedance.options.order, formulation.shunt.options.order)
    all(iszero, orders) && return system
    labels = [row.label for row in problem.system.terminals]
    k = 0
    for cable in system.members
        validate(cable, labels[(k + 1):(k += length(cable))], orders,
            material -> nominal.([material.mu_r;
                                  [admittivity(formulation, material, f,
                                       problem.temperature) for f in problem.frequencies]]))
    end
    return system
end

# The interior of one cable, whose conductors have the `labels`. `medium` returns the constants
# of a material at the frequencies of the problem. A body excludes each tube whose constants
# are the filler's.
function validate(cable::CableData, labels::AbstractVector{String}, orders, medium)
    (; tubes, members) = cable
    isempty(members) && return cable
    ends = cumsum(Int[length(member) for member in members])
    filler, around = Iterators.peel(tubes)
    body(tube) = tube.material isa CONDUCTOR ||
                 medium(tube.material) != medium(filler.material)
    metal(tube) = tube.material isa CONDUCTOR
    # The circle of the outermost tube of each member that satisfies a condition, and that of
    # the innermost tube of the bore.
    circle(member,
        kind) = Circular(
        nominal(maximum(tube.r_ex for tube in member.tubes if kind(tube))),
        Placement(nominal.(centroid(member) .- centroid(cable))...))
    wall(kind) = Circular(nominal(minimum(tube.r_in for tube in around if kind(tube))))
    names = labels[ends]
    bore = labels[last(ends) + 1]
    remedy = "the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them"
    distance(a, b) = hypot(a.at.x - b.at.x, a.at.y - b.at.y)
    for (j, member) in enumerate(members)
        own, core = circle(member, body), circle(member, metal)
        for i in 1:(j - 1)
            other, its = circle(members[i], body), circle(members[i], metal)
            isdisjoint(other, own) || throw(ArgumentError(
                "the body of the member $(names[i]), of radius $(other.r) m, reaches the body of the member $(names[j]), of radius $(own.r) m, at $(distance(other, own)) m between their axes in the interior of $bore: $remedy"))
            istangent(its, core) && throw(ArgumentError(
                "the conductor $(names[i]), of radius $(its.r) m, touches the conductor $(names[j]), of radius $(core.r) m, at $(distance(its, core)) m between their axes in the interior of $bore: $remedy"))
        end
        own ⊆ wall(body) || throw(ArgumentError(
            "the body of the member $(names[j]), of radius $(own.r) m at $(distance(own, wall(body))) m from the axis, reaches the body of its bore $bore, of inner radius $(wall(body).r) m: $remedy"))
        istangent(core, wall(metal)) && throw(ArgumentError(
            "the conductor $(names[j]), of radius $(core.r) m at $(distance(core, wall(metal))) m from the axis, touches its bore $bore, of inner radius $(wall(metal).r) m: $remedy"))
        isempty(member.members) ||
            @warn("the coaxial formulation computes the $(join(("impedances", "potentials")[collect(orders .> 0)], " and ")) above order 0 of the interior of $(labels[ends[j] - count(metal, member.tubes) + 1]) as shielded by that conductor from the interior around it: the field that crosses that conductor is left out")
        validate(member, labels[(ends[j] - length(member) + 1):ends[j]], orders, medium)
    end
    return cable
end
