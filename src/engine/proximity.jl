"""
$(TYPEDEF)

The proximity effect in a cable: the redistribution of the currents of its conductors under the magnetic field of
the others. It is a term of the series impedance.

The currents are computed in the filler of the cable, the space between its members. The outlines of its conductors and
of the bore select the `solution`, by [`outlines`](@ref):

- Round conductors in a round bore: [`Harmonics`](@ref).
- Any other: [`Harmonics`](@ref), with the [`equivalent_tubular`](@ref) of each conductor and bore that is no circle,
  its current on the axis, and a warning.

A cable without members has no filler and no solution.

Around the cable, `R` and `S` are the whole effect of what is inside it. The magnetic field passes metal by
its transfer impedance. Outside a thin screen it has a part from the currents under the screen.

`Proximity(cable, order, N)` allocates it for the data of a cable for the magnetic field. `order` is the option of
the internal-impedance formula, and `N` the number of orders of the external field at the cable.

$(TYPEDFIELDS)
"""
struct Proximity{T <: Real}
    "Geometry of the filler for the method that solves it, or `nothing` in a cable without members."
    solution::Union{Nothing, Harmonics{T}}
    """
    Redistributed currents: the amplitude of each order that leaves each circle \\[Ω/m\\], one column for a unit current
    in each conductor, and one for a unit field of each order that enters through the bore.
    """
    currents::Matrix{Complex{T}}
    "Field that the cable returns at its outer surface for a unit field that reaches it, by order."
    R::Matrix{Complex{T}}
    "Field that leaves the outer surface for a unit current in each conductor \\[Ω/m\\], by order."
    S::Matrix{Complex{T}}
    "Proximity effect inside each member."
    members::Vector{Proximity{T}}
end

function Proximity(cable::CableData{T}, order, N::Int = 0) where {T <: Real}
    isempty(cable.members) && return Proximity(nothing, Int[], cable, order, N)
    return Proximity(outlines(Proximity, cable), cable, order, N)::Proximity{T}
end

function Proximity(filler::PerforatedShape{T}, cable::CableData{T}, order, N::Int) where {T <:
                                                                                          Real}
    circles = equivalent_tubular(Proximity, filler, cable)
    counts = orders(Proximity, filler, circles, cable, order, N)
    return Proximity(
        Harmonics(circles, counts, length.(cable.members)), counts, cable, order, N)
end

# `counts` are the orders of each member and of the bore, and `N` those of the field from outside.
function Proximity(
        solution, counts::Vector{Int}, cable::CableData{T}, order, N::Int) where {T <: Real}
    (; members) = cable
    n = length(cable)
    entering = isempty(members) ? 0 : 2min(N, last(counts))
    return Proximity{T}(solution,
        zeros(Complex{T}, 2sum(counts), sum(length, members; init = 0) + entering),
        zeros(Complex{T}, 2N, 2N), zeros(Complex{T}, 2N, n),
        Proximity{T}[Proximity(member, order, k) for (member, k) in zip(members, counts)])
end

"""
    ends(quantity, material)

Return `true` for a `material` at which the field of the `quantity` ends. For the [`Proximity`](@ref) it is a metal. For
the [`BoundaryCharge`](@ref) it is a metal or a semicon, because the charge moves along a semicon as along metal.
"""
ends(::Type{Proximity}, material::Material) = material isa CONDUCTOR

"""
    constant(quantity, material)

Return the constant of a `material` in the field of the `quantity`: the relative permeability for the
[`Proximity`](@ref), and the relative permittivity for the [`BoundaryCharge`](@ref).
"""
constant(::Type{Proximity}, material::Material) = material.electric.μᵣ

# The terms of the matrices that the quantity is part of, and the formula with its option `order`, for a message.
computed(::Type{Proximity}) = "impedances", :internal_impedance

"""
$(TYPEDSIGNATURES)

Return the number of the outermost layer of a cable that [`ends`](@ref) the field of the `quantity`, or `nothing` in a
cable without one.
"""
function electrode(quantity::Type, cable::CableData)
    return findlast(tube -> ends(quantity, tube.material), cable.tubes)
end

"""
    equivalent_tubular(quantity, filler, cable)
    equivalent_tubular(quantity, outline, k, filler, cable)

Return the `filler` of a `cable` with a circle in the place of its outline and of each hole, for the `quantity`
[`Proximity`](@ref) or [`BoundaryCharge`](@ref). The circle of the outline is the first tube of the cable. The method warns
where a conductor or the bore is no circle, because its current or its charge is then on its axis.

With the `outline` of the member `k`, return the circle of that member. This is the adapter for the shape of the outline, and
each quantity can have its own. The circle is that of the outermost tube of the member, about its axis. It is
Ametani's cylinder where the member is not round. The cylinder has the resistance and the geometric mean radius of the
conductor.
"""
function equivalent_tubular(
        quantity::Type, filler::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    (; id, regions, tubes, members) = cable
    circles = Circular{T}[equivalent_tubular(quantity, outline, k, filler, cable)
                          for (k, outline) in enumerate(filler.holes)]
    replaced = outermost(members[Bool[!(outline isa Circular) for outline in filler.holes]])
    filler.outer isa Circular || push!(replaced, ":$(first(regions).tag)")
    terms, _ = computed(quantity)
    isempty(replaced) ||
        @warn "the coaxial formulation computes the $terms of the cable $id with circles in the place of $(join(replaced, ", "))"
    return PerforatedShape{T}(
        first(tubes).shape, circles)::PerforatedShape{T, Circular{T}, Circular{T}}
end
function equivalent_tubular(::Type{Proximity}, ::AbstractShape{T}, k::Int,
        ::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    member = cable.members[k]
    at = Placement{T}(reim(centroid(member))..., zero(T))
    return Circular{T}(r_ex(last(member.tubes).shape), at)
end
