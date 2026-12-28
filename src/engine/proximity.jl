"""
$(TYPEDEF)

The proximity effect inside a cable, for the magnetic or the electric field. The faces are the
outer surface of each member and the bore, in the filler of the cable. The faces inside a member
without metal are among them, because the field passes its tubes. Each face reflects the harmonic
orders 1 to ``N`` of the field onto the others of its filler. The currents or the charges of the
conductors are the sources of the field, and the field that the faces return to the axes of the
members is the image matrix ``\\mathbf A`` of [`evaluate!`](@ref evaluate!(::Proximity)).

`Proximity{T}(data, N)` computes the geometric terms of the cable `data` and allocates the rest.
At ``N = 0``, the image matrix is zero. The arrays of a cable without members are empty, but for
its image matrix.

Each order of a face has two rows, the amplitudes of its cosine and of its sine. The rows run
over the amplitudes, then over the orders, then over the faces. The faces inside a member come
before its outer surface, and the bore of the cable is the last. The matrices ``\\mathbf t``,
``\\mathbf o`` and ``\\mathbf x`` have one column per conductor.

$(TYPEDFIELDS)
"""
struct Proximity{T <: Real}
    """
    Radius of the gap term of each pair of members \\[m\\]: the distance between their axes,
    or the outer radius of one member.
    """
    d::Matrix{T}
    "Translation ``\\mathbf K`` of the field that leaves each face onto the others."
    K::Matrix{T}
    "Field ``\\mathbf t`` of the source of each conductor on the faces of its filler."
    t::Matrix{T}
    "Value ``\\mathbf o`` of the field that leaves each face at the axis of each member."
    o::Matrix{T}
    """
    Response ``\\mathbf R_n`` of the faces. `R[n, κ, β]` is the field of order `n` that leaves the
    face `κ` for a unit field incident on the face `β`. On the diagonal it is the reflection of a
    face, and beside the diagonal the transmission between the bore of a member without metal and
    its outer surface.
    """
    R::Array{Complex{T}, 3}
    "Fields ``\\mathbf x`` incident on the faces, in the unit of the quantity."
    x::Matrix{Complex{T}}
    "Image matrix ``\\mathbf A``, one row and one column per conductor, in that unit."
    A::Matrix{Complex{T}}
    "The matrix ``\\mathbf I - \\mathbf K \\mathbf R``, overwritten by its LU decomposition."
    matrix::Matrix{Complex{T}}
    "Row interchanges of the LU decomposition."
    pivots::Vector{BlasInt}
    "Proximity effect inside each member."
    members::Vector{Proximity{T}}
end

function Proximity{T}(data::CableData{T}, N::Int) where {T <: Real}
    (; tubes) = data
    n = length(data)
    inside = Proximity{T}[Proximity{T}(member, N) for member in data.members]
    # The cables of a system are in the media of the problem, outside any filler.
    members = isempty(tubes) ? CableData{T}[] : data.members
    P = length(members)
    # The outer surface of each member and then the bore, among the faces, and the conductors of
    # each member.
    faces = cumsum(Int[(hasconductor(members[β]) ? 0 : size(inside[β].R, 2)) + 1
                       for β in 1:P])
    P == 0 || push!(faces, last(faces) + 1)
    B = P == 0 ? 0 : last(faces)
    ends = cumsum(Int[length(member) for member in members])
    rows = [(ends[β] - length(members[β]) + 1):ends[β] for β in 1:P]
    # The axis of each member from that of the bore, and its outer radius.
    q = Complex{T}[centroid(member) - centroid(data) for member in members]
    b = T[last(member.tubes).r_ex for member in members]
    d = T[β == κ ? b[β] : abs(q[β] - q[κ]) for β in 1:P, κ in 1:P]
    K, t, o = zeros(T, 2, N, B, 2, N, B), zeros(T, 2, N, B, n), zeros(T, 2, N, B, n)
    for β in eachindex(faces), ν in 1:N
        # The outer radius of the filler. A binomial coefficient has the type of its nominal
        # value.
        c = first(tubes).r_ex
        choose(n, k) = binomial(oftype(nominal(c), n), k)
        for κ in eachindex(faces), μ in 1:N

            if β == κ
                continue
            elseif β <= P && κ <= P
                δ = q[β] - q[κ]
                z = choose(ν + μ - 1, μ) * (b[β] / -δ)^ν * (b[κ] / δ)^μ
                K[:, μ, faces[κ], :, ν, faces[β]] .= [real(z) -imag(z); -imag(z) -real(z)]
            elseif β <= P && μ >= ν
                z = choose(μ - 1, ν - 1) * (b[β] / c)^ν * (q[β] / c)^(μ - ν)
                K[:, μ, faces[κ], :, ν, faces[β]] .= [real(z) -imag(z); imag(z) real(z)]
            elseif β > P && μ <= ν
                z = choose(ν, μ) * (q[κ] / c)^(ν - μ) * (b[κ] / c)^μ
                K[:, μ, faces[κ], :, ν, faces[β]] .= [real(z) imag(z); -imag(z) real(z)]
            end
        end
        for j in 1:P
            j == β && continue
            ζ = β <= P ? conj((b[β] / (q[j] - q[β]))^ν) : (q[j] / c)^ν
            o[:, ν, faces[β], rows[j]] .= (real(ζ), imag(ζ))
            t[:, ν, faces[β], rows[j]] .= (real(ζ) / ν, imag(ζ) / ν)
        end
    end
    U = 2N * B
    K, t, o = reshape(K, U, U), reshape(t, U, n), reshape(o, U, n)
    for β in findall(!hasconductor, members)
        k = 2N * (faces[β] - 1) - size(inside[β].K, 1) .+ axes(inside[β].K, 1)
        K[k, k], o[k, rows[β]] = inside[β].K, inside[β].o
    end
    return Proximity{T}(d, K, t, o,
        zeros(Complex{T}, N, B, B), zeros(Complex{T}, U, n), zeros(Complex{T}, n, n),
        Matrix{Complex{T}}(undef, U, U), Vector{BlasInt}(undef, U), inside)
end

"""
$(TYPEDSIGNATURES)

Compute the image matrix from the response of the faces. The fields ``\\mathbf x`` that reach
the faces are the solution of

```math
(\\mathbf I - \\mathbf K \\mathbf R) \\mathbf x = \\mathbf Z \\mathbf t, \\qquad
\\mathbf A = \\mathbf o^\\mathsf{T} \\mathbf R \\mathbf x,
```

where ``\\mathbf R`` is the response of the faces, ``\\mathbf K`` translates the field that
leaves each face onto the others, ``\\mathbf Z \\mathbf t`` is the field of the sources of the
conductors, with the constant of each filler in ``\\mathbf Z``, and ``\\mathbf o`` gives the
fields at the axes of the members [Hoidalen2025](@cite).

# Arguments

- `proximity`: proximity effect with the responses `R` of the faces and the fields `x` of the
  sources on them.

# Returns

- The image matrix `A`, in \\[Ω/m\\] for the impedances and in \\[m/F\\] for the potential
  coefficients.
"""
function evaluate!(proximity::Proximity)
    (; K, o, R, x, A, matrix, pivots) = proximity
    isempty(R) && return A
    N, B = size(R)
    at = LinearIndices((2, N, B))
    fill!(matrix, zero(eltype(matrix)))
    for β in 1:B, n in 1:N, a in 1:2
        l = at[a, n, β]
        # The bore of a member and its outer surface have successive numbers.
        for κ in max(1, β - 1):min(B, β + 1)
            @views matrix[:, l] .-= K[:, at[a, n, κ]] .* R[n, κ, β]
        end
        matrix[l, l] += 1
    end
    ldiv!(factorize!(matrix, pivots), x)
    fill!(A, zero(eltype(A)))
    for j in axes(x, 2), β in 1:B, κ in max(1, β - 1):min(B, β + 1), n in 1:N, a in 1:2
        @views A[:, j] .+= o[at[a, n, κ], :] .* (R[n, κ, β] * x[at[a, n, β], j])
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

Return the reflection of the `tubes` of a cable at the harmonic order ``n`` and their
transmission to the far side,

```math
R_n = \\frac{Z_n - z / n}{Z_n + z / n}, \\qquad
T_n = \\frac{2 z_\\mathrm{far} / n}{Z_n + z / n} \\, J_n,
```

where ``z`` is the constant of the medium on the near side at order 1 and ``z_\\mathrm{far}``
that of the medium on the far side, in \\[Ω/m\\]. The tubes are crossed in their order, from
the far side to the near one: ``Z_n`` is their input impedance with the load
``z_\\mathrm{far} / n``, and ``J_n`` the current in the load for a unit current at the near side.
With the shunt as `dielectric`, the constants are potential coefficients \\[m/F\\] and the
currents are charges. A dielectric transforms the load as a line, and a conductor by its surface
terms.
"""
function across(
        n::Int, conductor::F, dielectric, state, tubes, z::Complex{T}, far::Complex,
        outward::Bool) where {F, T}
    s = Complex{T}(im * (2T(π) * state.f))
    Z, J = far / n, one(z)
    for (; r_in, r_ex, material) in tubes
        ŷ, ẑ = admittivity(state, material), s * (μ₀ * material.electric.μᵣ)
        if material isa CONDUCTOR
            (; inner, outer, transfer) = conductor(n, r_in, r_ex, ŷ, ẑ)
            loaded, open = outward ? (inner, outer) : (outer, inner)
            J *= transfer / (loaded + Z)
            Z = open - transfer^2 / (loaded + Z)
        else
            layer = dielectric(n, ŷ, ẑ, s)
            θ = n * log1p((r_ex - r_in) / r_in)
            J *= layer * sech(θ) / (layer + Z * tanh(θ))
            Z = dielectric(n, r_in, r_ex, layer, Z)
        end
    end
    return (Z - z / n) / (Z + z / n), 2 * (far / n) * J / (Z + z / n)
end

"""
$(TYPEDSIGNATURES)

Write the response of the faces of `proximity` for one field, and the field of the sources on
them. The reflection of each face and the transmission through the tubes of a member without
metal are those of [`across`](@ref). The constant of a medium at the order ``n`` is
``z_n = \\hat{z} / (2 \\pi n)`` for the magnetic field, with its impedivity ``\\hat{z}``
\\[Ω/m\\], and ``z_n = s / (2 \\pi n \\hat{y})`` for the electric field, with its admittivity
``\\hat{y}`` \\[S/m\\]. A member is crossed from the medium on its axis outward, and the bore from
the medium around the cable inward.

# Arguments

- `proximity`: proximity effect inside the cable.
- `conductor`: formula of the surface terms of a conductor.
- `dielectric`: formula of a dielectric layer, the insulation impedance or the shunt.
- `cable`: the cable.
- `around`: constant of the medium around the cable at the order 1, \\[Ω/m\\] or \\[m/F\\].
- `state`: computation at the frequency.

# Returns

- `proximity`, with its responses `R` and the fields `x` of its sources.

# Notes

The medium around a cable of the system is the air or the equivalent earth. The field reflected
by the ground surface and by the other cables is left out above order 0. The field that crosses a
member with metal is left out too, and the interior of that member is computed by itself.
"""
function assemble!(proximity::Proximity, conductor::F, dielectric, cable::CableData,
        around::Complex{S}, state) where {F, S}
    (; R, t, x) = proximity
    isempty(R) && return proximity
    (; tubes, members) = cable
    s = Complex{S}(im * (2S(π) * state.f))
    filler = first(tubes).material
    z = dielectric(1, admittivity(state, filler), s * (μ₀ * filler.electric.μᵣ), s)
    x .= z .* t
    for n in axes(R, 1)
        # The bore, crossed inward from the medium around the cable.
        R[n, end, end],
        _ = across(n, conductor, dielectric, state,
            Iterators.reverse(view(tubes, 2:length(tubes))), z, around, false)
    end
    β = k = 0
    for (member, inside) in zip(members, proximity.members)
        passed = !hasconductor(member)
        if passed
            assemble!(inside, conductor, dielectric, member, z, state)
            faces, rows = β .+ axes(inside.R, 2), 2 * size(R, 1) * β .+ axes(inside.x, 1)
            R[:, faces, faces] .= inside.R
            x[rows, k .+ axes(inside.x, 2)] .= inside.x
            β += length(faces)
        end
        β += 1
        k += length(member)
        # The medium on the axis of a member is its first tube, or free space inside a
        # conductor.
        (; material) = first(member.tubes)
        hollow = material isa CONDUCTOR
        axis = hollow ? dielectric(1, s * ε₀, s * μ₀, s) :
               dielectric(1, admittivity(state, material), s * (μ₀ * material.electric.μᵣ), s)
        for n in axes(R, 1)
            R[n, β, β],
            T = across(n, conductor, dielectric, state,
                view(member.tubes, (hollow ? 1 : 2):length(member.tubes)), z, axis, true)
            # The bore of the member and its outer surface are the two faces of its tubes.
            passed && ((R[n, β - 1, β], R[n, β, β - 1]) = (T, T * z / axis))
        end
    end
    return proximity
end

"""
$(TYPEDSIGNATURES)

Check the interiors of the cables for the recipes of the formulation at the frequencies of
the problem, before the loop. Whether the circles overlap or touch within `tolerance` is
tested on the `nominal` positions and radii, by the predicates `isdisjoint`, `⊆` and
`istangent` of the data model.

The method checks each field whose order is above 0: the magnetic field in the data `magnetic`
of `input`, and the electric field in its `data`. The body of a member is its tubes out to the
last one that is a conductor or whose medium differs from the filler's. It contains the first
tube, where the members of that member are. A medium differs by its relative permeability for
the magnetic field, and by its admittivity at a frequency of the problem for the electric one.
The body of the bore begins at the innermost tube outside the filler that is a conductor or whose
medium differs, or at the outer surface of the cable.
Above order 0, the expansions about the members' axes converge outside these bodies. They
do not converge where the conductor of a member touches that of another member or of the
bore. The method warns once for each member with members of its own inside a conductor, where
the order of the impedances is above 0. It computes the interior of such a member as shielded by
that conductor.

# Arguments

- `input`: numerical input of [`init`](@ref).
- `formulation`: coaxial formulation, with its formulas and their orders.
- `problem`: line-parameters problem, with its frequencies and temperature.

# Returns

- `input`, unchanged.

# Errors

- Throws `ArgumentError` above order 0 when the bodies of two members overlap, or a member's
  body overlaps the bore's.
- Throws `ArgumentError` above order 0 when the outermost conductor of a member touches that
  of another member or the bore's conductor.
"""
function validate(input::NamedTuple, formulation::CoaxialFormulation,
        problem::LineParametersProblem)
    (; frequencies, temperature) = problem
    labels = [row.label for row in problem.system.terminals]
    permeability(material) = [nominal(material.electric.μᵣ)]
    dielectric(material) = [nominal(admittivity(formulation, material, f, temperature))
                            for f in frequencies]
    for (quantity, formula, system, medium) in (
        (:Z, formulation.insulation_impedance, input.magnetic, permeability),
        (:P, formulation.shunt, input.data, dielectric))
        iszero(formula.options.order) && continue
        k = 0
        for cable in system.members
            validate(cable, labels[(k + 1):(k += length(cable))], quantity, medium)
        end
    end
    return input
end

# The interior of one cable, whose conductors have the `labels`, for the field of the `quantity`,
# `:Z` or `:P`. `medium` returns the constants of a material for that field at the frequencies of
# the problem. A body excludes each tube whose constants are the filler's.
function validate(cable::CableData, labels::AbstractVector{String}, quantity::Symbol, medium)
    (; tubes, members) = cable
    isempty(members) && return cable
    ends = cumsum(Int[length(member) for member in members])
    filler, around = Iterators.peel(tubes)
    body(tube) = tube.material isa CONDUCTOR ||
                 medium(tube.material) != medium(filler.material)
    metal(tube) = tube.material isa CONDUCTOR
    # The circle of the outermost tube of each member that satisfies a condition, or of its
    # first tube, and that of the innermost tube of the bore, or of the outer surface of the cable.
    circle(member,
        kind) = Circular(
        nominal(maximum((tube.r_ex for tube in member.tubes if kind(tube));
            init = first(member.tubes).r_ex)),
        Placement(nominal(centroid(member) - centroid(cable))))
    wall(kind) = Circular(nominal(minimum((tube.r_in for tube in around if kind(tube));
        init = last(tubes).r_ex)))
    names = labels[ends]
    bore = get(labels, last(ends) + 1, cable.id)
    formula = (Z = "insulation-impedance", P = "shunt")[quantity]
    remedy = "the expansions about their axes diverge above order 0; `order = 0` in the $formula formula computes them"
    distance(a, b) = abs(a.at(0) - b.at(0))
    for (j, member) in enumerate(members)
        own, core = circle(member, body), circle(member, metal)
        # Refused because metal reflects the whole incident field, and the series diverge where
        # two metals touch. A dielectric reflects less.
        shield = hasconductor(member)
        for i in 1:(j - 1)
            other, its = circle(members[i], body), circle(members[i], metal)
            isdisjoint(other, own) || throw(ArgumentError(
                "the body of the member $(names[i]), of radius $(other.r) m, reaches the body of the member $(names[j]), of radius $(own.r) m, at $(distance(other, own)) m between their axes in the interior of $bore: $remedy"))
            shield && hasconductor(members[i]) && istangent(its, core) &&
                throw(ArgumentError(
                    "the conductor $(names[i]), of radius $(its.r) m, touches the conductor $(names[j]), of radius $(core.r) m, at $(distance(its, core)) m between their axes in the interior of $bore: $remedy"))
        end
        own ⊆ wall(body) || throw(ArgumentError(
            "the body of the member $(names[j]), of radius $(own.r) m at $(distance(own, wall(body))) m from the axis, reaches the body of its bore $bore, of inner radius $(wall(body).r) m: $remedy"))
        shield && istangent(core, wall(metal)) &&
            throw(ArgumentError(
                "the conductor $(names[j]), of radius $(core.r) m at $(distance(core, wall(metal))) m from the axis, touches its bore $bore, of inner radius $(wall(metal).r) m: $remedy"))
        # The electric field does not cross metal.
        quantity === :Z && shield && !isempty(member.members) &&
            @warn("the coaxial formulation computes the impedances above order 0 of the interior of $(labels[ends[j] - count(metal, member.tubes) + 1]) as shielded by that conductor from the interior around it: the field that crosses that conductor is left out")
        validate(member, labels[(ends[j] - length(member) + 1):ends[j]], quantity, medium)
    end
    return cable
end
