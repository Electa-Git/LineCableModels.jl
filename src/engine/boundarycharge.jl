"""
$(TYPEDEF)

The charge on the outlines of the conductors of a cable: its redistribution under the electric field of the
others. Each conductor is at one potential. It is a term of the potential coefficients.

Each conductor has its charge spread evenly over its outline, which is the term of its equivalent tube, and the
charge that the other conductors move from one place of the outline to another. The sum of the moved charge is
zero. This type contains the moved charge of the members of a cable:

- On a circle it follows the cosine and the sine of each harmonic order.
- On another outline it lies on parts of the outline, each with the charge that it has in excess of its share.

`BoundaryCharge(cable, order, N)` allocates it for the data of a cable. `order` is the option of the shunt formula, and `N` the
number of orders of the field around the cable. A cable without members has no moved charge inside it.

`R` and `S` are the whole effect of the cable on the field around it. The electric field ends on metal, so a cable under a screen shows only the
screen.

$(TYPEDFIELDS)
"""
struct BoundaryCharge{T <: Real}
    """
    Green's function [`Λ`](@ref) between the members, and between them and the bore, for a unit constant of the filler. The
    first rows are the evenly spread charge of each member. The next are the moved charge of each, and then the
    orders of the bore. The entries within one member are zero, except that of its evenly spread charge.
    """
    Λ::Matrix{T}
    "Rows of the moved charge of each member, and then those of the orders of the bore, in `charges`."
    rows::Vector{UnitRange{Int}}
    """
    Moved charge, one column for a unit charge of each conductor of the members, and one for a unit source of each
    order at the bore, from the field around the cable.
    """
    charges::Matrix{Complex{T}}
    """
    Length of the part of the outline on which each charge lies, over the circumference of the equivalent tubes of the layers
    around it. It is empty for a circle.
    """
    w::Vector{T}
    "Green's function between the evenly spread charge of the outline and those moved on it. It is empty for a circle."
    own::Matrix{T}
    "Moved charge on the outline of the cable for a unit field that reaches it, over the constant of the medium around it."
    R::Matrix{Complex{T}}
    "Moved charge on the outline of the cable for a unit charge of each conductor."
    S::Matrix{Complex{T}}
    "The same for each member."
    members::Vector{BoundaryCharge{T}}
end

function BoundaryCharge(cable::CableData{T}, order, N::Int = 0) where {T <: Real}
    isempty(cable.members) &&
        return BoundaryCharge(zeros(T, 0, 0), UnitRange{Int}[], BoundaryCharge{T}[], cable, N)
    return BoundaryCharge(outlines(BoundaryCharge, cable), cable, order, N)::BoundaryCharge{T}
end

# The charge of a cable with a circle, or without members.
function BoundaryCharge(Λ::Matrix{T}, rows, charges, R, S, members) where {T <: Real}
    return BoundaryCharge{T}(Λ, rows, charges, T[], zeros(T, 0, 0), R, S, members)
end

# The charge of a `cable` on parts of its outline of the given `lengths`, in the `places` of the matrix `Λ` of the `filler`.
function BoundaryCharge(Λ::Matrix{T}, places::Vector{Int}, lengths::Vector{T},
        cable::CableData{T}, filler::Material, order) where {T <: Real}
    k = electrode(BoundaryCharge, cable)
    inner, outer = r_ex(cable.tubes[k].shape), r_ex(last(cable.tubes).shape)
    t, L = outer - inner, log(outer / inner)
    bare = iszero(nominal(t))
    w = lengths ./ (2T(π) * (bare ? inner : t / L))
    # The layers outside the charge are no filler, and `series!` has their terms.
    if !bare
        rest = L * (1 - displacement(cable, filler) / t)
        for (place, part) in zip(places, w)
            Λ[place, place] -= rest / part
        end
    end
    inside, n = BoundaryCharge(cable, order, 0), length(w) - 1
    return BoundaryCharge{T}(inside.Λ, inside.rows, inside.charges, w, outline!(Λ, places, w),
        zeros(Complex{T}, n, n), zeros(Complex{T}, n, length(cable)), inside.members)
end
function BoundaryCharge(Λ::Matrix{T}, places::Vector{Int}, outline::Vector{Segment{T}},
        cable::CableData{T}, filler::Material, order, ::IdDict) where {T <: Real}
    return BoundaryCharge(Λ, places, T[perimeter(segment) for segment in outline], cable, filler, order)
end

"""
$(TYPEDSIGNATURES)

Return the distance \\[m\\] from the [`electrode`](@ref) of a `member` to its charge, in the material `filler`: the sum of
``t (1 - \\varepsilon_f / \\varepsilon)`` over the layers of the thickness ``t`` whose permittivity ``\\varepsilon`` is above that of the filler, ``\\varepsilon_f``.
"""
function displacement(member::CableData{T}, filler::Material) where {T <: Real}
    (; tubes) = member
    layers = view(tubes, (electrode(BoundaryCharge, member) + 1):length(tubes))
    return sum(layers; init = zero(T)) do (; shape, material)
        return (r_ex(shape) - r_in(shape)) *
               max(zero(T), 1 - filler.electric.εᵣ / material.electric.εᵣ)
    end
end

function primitive(::Type{BoundaryCharge}, outline::AbstractShape{T}, member::CableData{T},
        filler::Material) where {T <: Real}
    round = outline isa Circular || electrode(BoundaryCharge, member) === nothing
    round && return invoke(primitive,
        Tuple{Type, AbstractShape{T}, CableData{T}, Material}, BoundaryCharge, outline, member, filler)
    δ = displacement(member, filler)
    return segments(iszero(nominal(δ)) ? outline : parallel(outline, δ))
end

sources((; charges)::BoundaryCharge) = charges

function series!(D::AbstractMatrix, M::AbstractMatrix, charge::BoundaryCharge, (shunt,)::Tuple,
        cable::CableData, ::Complex, state)
    (; regions, tubes) = cable
    k = electrode(BoundaryCharge, cable)
    assemble!(M, (shunt,), cable, 1:k, state)
    P = zero(eltype(D))
    for l in (k + 1):length(tubes)
        P += shunt(regions[l], tubes[l], state)
    end
    fill!(D, zero(P))
    for (i, w) in pairs(charge.w)
        D[i, i] = P / w
    end
    return D
end

ends(::Type{BoundaryCharge}, ::Material) = true
ends(::Type{BoundaryCharge}, ::Material{<:Real, :insulator}) = false
computed(::Type{BoundaryCharge}) = "potential coefficients", :shunt
function reflection(::Type{BoundaryCharge}, inside::Material, outside::Material)
    ε, ε′ = nominal(inside.electric.εᵣ), nominal(outside.electric.εᵣ)
    return ends(BoundaryCharge, inside) || ends(BoundaryCharge, outside) ? one(ε) : abs(ε - ε′) / (ε + ε′)
end
function screened(::Type{BoundaryCharge}, (; tubes)::CableData)
    return length(tubes) > 1 && ends(BoundaryCharge, tubes[2].material)
end
