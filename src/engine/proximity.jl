"""
$(TYPEDEF)

The proximity effect in the bore of a stack, for the magnetic or the electric field. The bodies
are the members of the stack and then its bore. Each body reflects the harmonic orders 1 to
``N`` of the field onto the others. The currents or the charges of the members are the sources
of the field, and the reflected field at the axes of the members is the image matrix ``\\mathbf A`` of [`evaluate!`](@ref evaluate!(::Proximity)).

`Proximity{T}(data, stack, N)` computes the geometric terms of the interior of the `stack`
and allocates the rest. At ``N = 0``, the image matrix is zero. The interior of a stack without members
is empty.

Each order of a body has two rows, the amplitudes of its cosine and of its sine. The rows run
over the amplitudes, then over the orders, then over the bodies. The matrices ``\\mathbf t``,
``\\mathbf o`` and ``\\mathbf x`` have one column per member.

$(TYPEDFIELDS)
"""
struct Proximity{T <: Real}
    "Stack in whose bore the members lie."
    stack::Int
    "Layers around that stack: the interior of the stack around it, empty for a cable."
    around::UnitRange{Int}
    """
    Radius of the gap term of each pair of members \\[m\\]: the distance between their axes,
    or the outer radius of the interval of one member.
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
end

function Proximity{T}(data::CableData{T}, stack::Int, N::Int) where {T <: Real}
    (; conductors, layers, stacks) = data
    # The system is a stack without a conductor, and its members are the cables.
    members = isempty(stacks[stack].conductors) ? Int[] : stacks[stack].members
    holder = findfirst(row -> stack in row.members, stacks)
    around = holder === nothing ? (1:0) : stacks[holder].interior
    P = length(members)
    B = P == 0 ? 0 : P + 1
    # The axis of each member from that of the bore, and its outer radius.
    q = [complex(stacks[m].axis...) for m in members]
    b = [conductors[last(stacks[m].conductors)].r_ins_ex for m in members]
    d = zeros(T, P, P)
    for (κ, n) in enumerate(members), (β, m) in enumerate(members)

        d[β, κ] = m == n ? b[β] : hypot((stacks[m].axis .- stacks[n].axis)...)
    end
    K, t, o = zeros(T, 2, N, B, 2, N, B), zeros(T, 2, N, B, P), zeros(T, 2, N, B, P)
    for β in 1:B, ν in 1:N
        # The outer radius of the filler. A binomial coefficient has the type of its nominal
        # value.
        c = layers[first(stacks[stack].interior)].r_ex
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
        stack, around, d, reshape(K, U, U), reshape(t, U, P), reshape(o, U, P),
        zeros(Complex{T}, 2, N, B), zeros(Complex{T}, U, P), zeros(Complex{T}, P, P),
        Matrix{Complex{T}}(undef, U, U), Vector{BlasInt}(undef, U))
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

"""
$(TYPEDSIGNATURES)

Compute the image matrix for the magnetic field. Each body reflects the field
of the order ``n`` by

```math
R_n = \\frac{Z_n - z_n}{Z_n + z_n}, \\qquad z_n = \\frac{\\hat{z}_f}{2 \\pi n},
```

where ``\\hat{z}_f`` is the impedivity of the filler \\[Ω/m\\] and ``Z_n`` the impedance that
the body presents to the filler. For a member, the recursion of ``Z_n`` starts at the medium on
its axis and runs outward through its conductors and layers. For the bore, it starts at the
medium around the stack and runs inward. A layer transforms ``Z_n`` as a line, and a conductor
transforms it by its surface impedances.

# Arguments

- `proximity`: proximity effect in a stack, at the order of the formulas.
- `formulas`: the internal impedance and the insulation impedance.
- `buffers`: computation arrays, with the admittivity and the impedivity of the cable regions.
- `data`: [`CableData`](@ref) of the system.
- `s`: complex frequency, `j 2π f` \\[1/s\\].

# Returns

- The image matrix `A` \\[dimensionless\\].

# Notes

The medium beyond a cable is free space. A member with members of its own presents its
conductors and layers, with its filler inside them.
"""
function evaluate!(proximity::Proximity{T},
        formulas::Tuple{InternalImpedance.Formula, InsulationImpedance.Formula}, buffers,
        data::CableData{T}, s::Complex{T}) where {T <: Real}
    internal, insulation = formulas
    (; conductor, dielectric) = buffers
    (; stack, around, R) = proximity
    (; conductors, layers, stacks) = data
    inner_layers = stacks[stack].interior
    for n in axes(R, 2)
        through(Z,
            l) = insulation(n, layers[l].r_in, layers[l].r_ex,
            dielectric.ẑ[l] / (2π * n), Z)
        across(i) = internal(
            n, conductors[i].r_in, conductors[i].r_ex, conductor.ŷ[i], conductor.ẑ[i])
        z_n = dielectric.ẑ[first(inner_layers)] / (2π * n)
        for (β, m) in enumerate(stacks[stack].members)
            core = stacks[m].interior
            Z = (isempty(core) ? s * μ₀ : dielectric.ẑ[first(core)]) / (2π * n)
            Z = foldl(through, core[2:end]; init = Z)
            for i in stacks[m].conductors
                (; inner, outer, transfer) = across(i)
                Z = foldl(through, conductors[i].layers;
                    init = outer - transfer^2 / (inner + Z))
            end
            R[:, n, β] .= (Z - z_n) / (Z + z_n)
        end
        Z = (isempty(around) ? s * μ₀ : dielectric.ẑ[first(around)]) / (2π * n)
        for i in reverse(stacks[stack].conductors)
            Z = foldl(through, reverse(conductors[i].layers); init = Z)
            (; inner, outer, transfer) = across(i)
            Z = inner - transfer^2 / (outer + Z)
        end
        Z = foldl(through, reverse(inner_layers[2:end]); init = Z)
        R[:, n, end] .= (Z - z_n) / (Z + z_n)
    end
    return evaluate!(proximity)
end

"""
$(TYPEDSIGNATURES)

Compute the image matrix for the electric field. Each body reflects the field
of the order ``n`` by

```math
R_n = \\frac{P_n - p_n}{P_n + p_n}, \\qquad p_n = \\frac{s}{2 \\pi n \\hat{y}_f},
```

where ``\\hat{y}_f`` is the admittivity of the filler \\[S/m\\] and ``P_n`` the potential
coefficient that the body presents to the filler. It is zero at a conductor. The layers
between that conductor and the filler transform it: the outer layers of a member outward, and
the interior layers of the bore inward.

# Arguments

- `proximity`: proximity effect in a stack, at the order of the formula.
- `shunt`: formula of the potential coefficients.
- `buffers`: computation arrays, with the admittivity of each dielectric layer.
- `data`: [`CableData`](@ref) of the system.
- `s`: complex frequency, `j 2π f` \\[1/s\\].

# Returns

- The image matrix `A` \\[dimensionless\\].
"""
function evaluate!(proximity::Proximity{T}, shunt::Shunt.Formula, buffers,
        data::CableData{T}, s::Complex{T}) where {T <: Real}
    (; ŷ) = buffers.dielectric
    (; stack, R) = proximity
    (; conductors, layers, stacks) = data
    inner_layers = stacks[stack].interior
    for n in axes(R, 2)
        through(P, l) = shunt(n, layers[l].r_in, layers[l].r_ex,
            s / (2π * n * ŷ[l]), P)
        p_n = s / (2π * n * ŷ[first(inner_layers)])
        for (β, m) in enumerate(stacks[stack].members)
            P = foldl(through, conductors[last(stacks[m].conductors)].layers;
                init = zero(s))
            R[:, n, β] .= (P - p_n) / (P + p_n)
        end
        P = foldl(through, reverse(inner_layers[2:end]); init = zero(s))
        R[:, n, end] .= (P - p_n) / (P + p_n)
    end
    return evaluate!(proximity)
end
