"""
$(TYPEDEF)

The charge on the outlines of the conductors of a cable: its redistribution under the electric field of the
others. Each conductor is at one potential. It is a term of the potential coefficients.

Each conductor has its charge spread evenly over its outline, which is the term of its equivalent tube, and the
charge that the other conductors move from one place of the outline to another. The sum of the moved charge is
zero. This type contains the moved charge of the members of a cable:

- On a circle it follows the cosine and the sine of each harmonic order.
- On another outline it lies on the parts `w` of the outline, each with the charge that it has in excess of its share.

`BoundaryCharge(cable, order, N)` allocates it for the data of a cable. `order` is the option of the shunt formula, and `N` the
number of orders of the field around the cable. The shapes of the outlines from [`outlines`](@ref) select the method that
computes `Λ`. A cable without members has no moved charge inside it.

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
    outline::Matrix{T}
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

function BoundaryCharge(filler::PerforatedShape{T}, cable::CableData{T}, order, N::Int) where {T <:
                                                                                               Real}
    circles = equivalent_tubular(BoundaryCharge, filler, cable)
    counts = orders(BoundaryCharge, filler, circles, cable, order, N)
    matrix, rows = Λ(circles.holes, circles.outer, counts)
    members = [BoundaryCharge(member, order, k) for (member, k) in zip(cable.members, counts)]
    return BoundaryCharge(matrix, rows, members, cable, N)
end

sources((; charges)::BoundaryCharge) = charges

"""
$(TYPEDSIGNATURES)

Write into `D` the potential coefficients of the layers in series with the charges on an outline, in \\[m/F\\]. A layer has the potential
``P / w_i`` under a unit charge on the part ``i``, with the term ``P`` of its equivalent tube and the length ``w_i`` of the part over the
circumference of that tube. The first row and column are those of the evenly spread charge, in excess of the term ``P``, which
`assemble!` adds. The layers do not couple it to the moved charges. Between two of these they have

```math
D_{00} = P \\left( \\frac{1}{W} - 1 \\right), \\qquad
D_{ij} = P \\left( \\frac{\\delta_{ij}}{w_i} - \\frac{1}{W} \\right), \\qquad W = \\sum_i w_i .
```
"""
function series!(D::AbstractMatrix, charge::BoundaryCharge, (shunt,)::Tuple,
        cable::CableData, state)
    (; regions, tubes) = cable
    P = zero(eltype(D))
    for l in (electrode(BoundaryCharge, cable) + 1):length(tubes)
        P += shunt(regions[l], tubes[l], state)
    end
    (; w) = charge
    even = P / sum(w)
    fill!(D, zero(P))
    D[1, 1] = even - P
    moved = 2:size(D, 1)
    for j in moved, i in moved

        D[i, j] = i == j ? P / w[i - 1] - even : -even
    end
    return D
end

ends(::Type{BoundaryCharge}, ::Material) = true
ends(::Type{BoundaryCharge}, ::Material{<:Real, :insulator}) = false
constant(::Type{BoundaryCharge}, material::Material) = material.electric.εᵣ
computed(::Type{BoundaryCharge}) = "potential coefficients", :shunt

function equivalent_tubular(::Type{BoundaryCharge}, outline::Circular{T}, k::Int,
        filler::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    return equivalent_tubular(SurfaceCurrent, outline, k, filler, cable)
end

"""
$(TYPEDSIGNATURES)

For the charges, the circle of a member that is not round is smaller than that of the proximity effect where the
metal in it would cross other metal or the bore. It is smaller by the factor at which they touch. The potential of
a charge at the distance of another conductor is then below that on its own conductor, as it is between
the outlines.

# Errors

- Throws `ArgumentError` when the axis of the member lies in another conductor, as that of a half shell around a core.
"""
function equivalent_tubular(::Type{BoundaryCharge}, outline::AbstractShape{T}, k::Int,
        filler::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    (; id, tubes, members) = cable
    circle = equivalent_tubular(SurfaceCurrent, outline, k, filler, cable)
    # The radii are those of the metal. With those of a semicon around it, the circles would be smaller, and the
    # capacitances of screened sector cores farther below those of their outlines.
    bore, axis, a = first(tubes).shape, circle.at(0), reach(SurfaceCurrent, members[k])
    room = filler.outer isa Circular ? nominal(r_ex(bore) - abs(axis - bore.at(0))) / a :
           one(a)
    for (j, member) in enumerate(members)
        j == k && continue
        δ, b = nominal(abs(centroid(member) - axis)), reach(SurfaceCurrent, member)
        beside = filler.holes[j] isa Circular ? (δ - b) / a : δ / (a + b)
        if beside <= 0
            shell, core = (join(outermost([members[l]]), ", ") for l in (k, j))
            throw(ArgumentError("the conductor $shell of the cable $id lies around $core, and the coaxial formulation has no circle for it; declare the metal around $core as one terminal with a round outline, or compute the cable with the formulation FEM"))
        end
        room = min(room, beside)
    end
    return Circular{T}(min(room, one(room)) * circle.r, circle.at)
end
