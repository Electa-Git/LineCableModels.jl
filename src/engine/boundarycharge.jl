"""
$(TYPEDEF)

The charge on the outlines of the conductors of a cable: its redistribution under the electric field of the
others. Each conductor is at one potential. It is a term of the potential coefficients.

The charges are computed in the filler of the cable, the space between its members. The outlines of its conductors and
of the bore select the `solution`, by [`outlines`](@ref):

- Round conductors in a round bore: [`Harmonics`](@ref).
- Sector cores side by side in a round bore: the closed form of [`Sectors`](@ref).
- Any other: [`Harmonics`](@ref), with the [`equivalent_tubular`](@ref) of each conductor and bore that is no circle,
  its charge on the axis, and a warning.

A cable without members has no filler and no solution.

Around the cable, `R` and `S` are the whole effect of what is inside it. The electric field ends on metal, so a
cable under a screen shows only the screen.

`BoundaryCharge(cable, order, N)` allocates it for the data of a cable. `order` is the option of the shunt formula, and
`N` the number of orders of the external field at the cable.

$(TYPEDFIELDS)
"""
struct BoundaryCharge{T <: Real}
    "Geometry of the filler for the method that solves it, or `nothing` in a cable without members."
    solution::Union{Nothing, Harmonics{T}, Sectors{T}}
    """
    Redistributed charges: the amplitude of each order that leaves each circle \\[m/F\\], one column for a unit charge
    on each conductor, and one for a unit field of each order that enters through the bore.
    """
    charges::Matrix{Complex{T}}
    "Field that the cable returns at its outer surface for a unit field that reaches it, by order."
    R::Matrix{Complex{T}}
    "Field that leaves the outer surface for a unit charge on each conductor \\[m/F\\], by order."
    S::Matrix{Complex{T}}
    "Charge on the outlines inside each member."
    members::Vector{BoundaryCharge{T}}
end

function BoundaryCharge(cable::CableData{T}, order, N::Int = 0) where {T <: Real}
    isempty(cable.members) && return BoundaryCharge(nothing, Int[], cable, order, N)
    return BoundaryCharge(outlines(BoundaryCharge, cable), cable, order, N)::BoundaryCharge{T}
end

function BoundaryCharge(filler::PerforatedShape{T}, cable::CableData{T}, order, N::Int) where {T <:
                                                                                               Real}
    circles = equivalent_tubular(BoundaryCharge, filler, cable)
    counts = orders(BoundaryCharge, filler, circles, cable, order, N)
    return BoundaryCharge(
        Harmonics(circles, counts, length.(cable.members)), counts, cable, order, N)
end

# The farthest back determines the number of orders at the bore, as the image of its charge.
function BoundaryCharge(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}},
        cable::CableData{T}, order, N::Int) where {T <: Real}
    sides = gaps(filler, cable)
    sides === nothing && return invoke(
        BoundaryCharge, Tuple{PerforatedShape{T}, CableData{T}, Any, Int}, filler, cable, order, N)
    images = ceil(Int, log(1.0e6) / 2log(nominal(filler.outer.r / sides.back)))
    bore = max(N, order === () ? images : order)
    return BoundaryCharge(Sectors(filler, sides, cable, bore),
        [zero.(eachindex(cable.members)); bore], cable, order, N)
end

# `counts` are the orders of each member and of the bore, and `N` those of the field from outside.
function BoundaryCharge(
        solution, counts::Vector{Int}, cable::CableData{T}, order, N::Int) where {T <: Real}
    (; members) = cable
    n = length(cable)
    entering = isempty(members) ? 0 : 2min(N, last(counts))
    return BoundaryCharge{T}(solution,
        zeros(Complex{T}, 2sum(counts), sum(length, members; init = 0) + entering),
        zeros(Complex{T}, 2N, 2N), zeros(Complex{T}, 2N, n),
        BoundaryCharge{T}[BoundaryCharge(member, order, k)
                          for (member, k) in zip(members, counts)])
end

function ends(::Type{BoundaryCharge}, material::Material)
    !(material isa Material{<:Real, :insulator})
end
constant(::Type{BoundaryCharge}, material::Material) = material.electric.εᵣ
computed(::Type{BoundaryCharge}) = "potential coefficients", :shunt

function equivalent_tubular(::Type{BoundaryCharge}, outline::Circular{T}, k::Int,
        filler::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    return equivalent_tubular(Proximity, outline, k, filler, cable)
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
    circle = equivalent_tubular(Proximity, outline, k, filler, cable)
    # The radii are those of the metal. With those of a semicon around it, the circles would be smaller, and the
    # capacitances of screened sector cores farther below those of their outlines.
    bore, axis, a = first(tubes).shape, circle.at(0), reach(Proximity, members[k])
    room = filler.outer isa Circular ? nominal(r_ex(bore) - abs(axis - bore.at(0))) / a :
           one(a)
    for (j, member) in enumerate(members)
        j == k && continue
        δ, b = nominal(abs(centroid(member) - axis)), reach(Proximity, member)
        beside = filler.holes[j] isa Circular ? (δ - b) / a : δ / (a + b)
        if beside <= 0
            shell, core = (join(outermost([members[l]]), ", ") for l in (k, j))
            throw(ArgumentError("the conductor $shell of the cable $id lies around $core, and the coaxial formulation has no circle for it; declare the metal around $core as one terminal with a round outline, or compute the cable with the formulation FEM"))
        end
        room = min(room, beside)
    end
    return Circular{T}(min(room, one(room)) * circle.r, circle.at)
end

# The rows and the columns of the matrix in which each filler of the cables is solved.
function unknowns((; solution, members)::Union{Proximity, BoundaryCharge})
    return max.(unknowns(solution), unknowns(members))
end
function unknowns(cables::Vector{<:Union{Proximity, BoundaryCharge}})
    return mapfoldl(unknowns, (a, b) -> max.(a, b), cables; init = (0, 0))
end
