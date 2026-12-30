"""
$(TYPEDEF)

The current on the surface of the conductors of a cable: the proximity effect. The field around a conductor is that of a
current on its surface, at every frequency. The depth of the current in the metal determines the
internal impedance. It is a term of the series impedance.

Each conductor has its current spread evenly over its outline, which is the term of its equivalent tube, and the
current that the other conductors move from one place of the outline to another. The sum of the moved current is
zero. This type contains the moved current of the members of a cable:

- On a circle it follows the cosine and the sine of each harmonic order.
- On another outline it lies on the parts `w` of the outline, each with the current that it has in excess of its share.

`SurfaceCurrent(cable, order, N)` allocates it for the data of a cable. `order` is the option of the internal-impedance
formula, and `N` the
number of orders of the field around the cable. The shapes of the outlines from [`outlines`](@ref) select the method that
computes `Λ`. A cable without members has no moved current inside it.

`R` and `S` are the whole effect of the cable on the field around it. The magnetic field passes metal by its transfer impedance. Outside a
thin screen it has a part from the currents under the screen.

$(TYPEDFIELDS)
"""
struct SurfaceCurrent{T <: Real}
    """
    Green's function [`Λ`](@ref) between the members, and between them and the bore, for a unit constant of the filler. The
    first rows are the evenly spread current of each member. The next are the moved current of each, and then the
    orders of the bore. The entries within one member are zero, except that of its evenly spread current.
    """
    Λ::Matrix{T}
    "Rows of the moved current of each member, and then those of the orders of the bore, in `currents`."
    rows::Vector{UnitRange{Int}}
    """
    Moved current, one column for a unit current of each conductor of the members, and one for a unit source of each
    order at the bore, from the field around the cable.
    """
    currents::Matrix{Complex{T}}
    "Part of the outline of the cable on which each current lies, with the sum 1. It is empty for a circle."
    w::Vector{T}
    "Green's function between the evenly spread current of the outline and those moved on it. It is empty for a circle."
    outline::Matrix{T}
    "Moved current on the outline of the cable for a unit field that reaches it, over the constant of the medium around it."
    R::Matrix{Complex{T}}
    "Moved current on the outline of the cable for a unit current of each conductor."
    S::Matrix{Complex{T}}
    "The same for each member."
    members::Vector{SurfaceCurrent{T}}
end

function SurfaceCurrent(cable::CableData{T}, order, N::Int = 0) where {T <: Real}
    isempty(cable.members) &&
        return SurfaceCurrent(zeros(T, 0, 0), UnitRange{Int}[], SurfaceCurrent{T}[], cable, N)
    return SurfaceCurrent(outlines(SurfaceCurrent, cable), cable, order, N)::SurfaceCurrent{T}
end

function SurfaceCurrent(filler::PerforatedShape{T}, cable::CableData{T}, order, N::Int) where {T <:
                                                                                               Real}
    circles = equivalent_tubular(SurfaceCurrent, filler, cable)
    counts = orders(SurfaceCurrent, filler, circles, cable, order, N)
    matrix, rows = Λ(circles.holes, circles.outer, counts)
    members = [SurfaceCurrent(member, order, k) for (member, k) in zip(cable.members, counts)]
    return SurfaceCurrent(matrix, rows, members, cable, N)
end

sources((; currents)::SurfaceCurrent) = currents

"""
    ends(quantity, material)

Return `true` for a `material` at which the field of the `quantity` ends. For the [`SurfaceCurrent`](@ref) it is a metal. For
the [`BoundaryCharge`](@ref) it is a metal or a semicon, because the charge moves along a semicon as along metal.
"""
ends(::Type{SurfaceCurrent}, material::Material) = material isa CONDUCTOR

"""
    constant(quantity, material)

Return the constant of a `material` in the field of the `quantity`: the relative permeability for the
[`SurfaceCurrent`](@ref), and the relative permittivity for the [`BoundaryCharge`](@ref).
"""
constant(::Type{SurfaceCurrent}, material::Material) = material.electric.μᵣ

# The terms of the matrices that the quantity is part of, and the formula with its option `order`, for a message.
computed(::Type{SurfaceCurrent}) = "impedances", :internal_impedance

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
[`SurfaceCurrent`](@ref) or [`BoundaryCharge`](@ref). The circle of the outline is the first tube of the cable. The method warns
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
function equivalent_tubular(::Type{SurfaceCurrent}, ::AbstractShape{T}, k::Int,
        ::PerforatedShape{T}, cable::CableData{T}) where {T <: Real}
    member = cable.members[k]
    at = Placement{T}(reim(centroid(member))..., zero(T))
    return Circular{T}(r_ex(last(member.tubes).shape), at)
end
