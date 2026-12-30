"""
$(TYPEDEF)

The surface current of the conductors of a cable: the proximity effect. The field around a conductor is that of
such a current, at every frequency. The depth of the current in the metal determines the
internal impedance. It is a term of the series impedance.

Each conductor has its current spread evenly over its outline, which is the term of its equivalent tube, and the
current that the other conductors move from one place of the outline to another. The sum of the moved current is
zero. This type contains the moved current of the members of a cable:

- On a circle it follows the cosine and the sine of each harmonic order.
- On another outline it lies on the segments of the outline, each with the current that it has in excess of its share.

`SurfaceCurrent(cable, order, N)` allocates it for the data of a cable. `order` is the option of the internal-impedance
formula, and `N` the
number of orders of the field around the cable. A cable without members has no moved current inside it.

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
    """
    Segments of the outline of the cable, of which the first stands for the evenly spread current. It is empty for a cable with a
    circle, whose field around it is that of its harmonic orders.
    """
    outline::Vector{Segment{T}}
    """
    Impedance of the metal between the segments at the present frequency \\[Ω/m\\]. The conductors of one metal with equal outlines in
    a filler have one matrix.
    """
    D::Matrix{Complex{T}}
    "Material of the metal, with which this conductor computes `D`. It is empty where a conductor before it does."
    metal::Vector{Material{T, :conductor}}
    "Length of each segment \\[m\\]."
    w::Vector{T}
    "Green's function between the evenly spread current of the outline and those moved on it, for the segments."
    own::Matrix{T}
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

# The current of a cable with a circle, or without members.
function SurfaceCurrent(Λ::Matrix{T}, rows, currents, R, S, members) where {T <: Real}
    return SurfaceCurrent{T}(
        Λ, rows, currents, Segment{T}[], zeros(Complex{T}, 0, 0), Material{T, :conductor}[],
        T[], zeros(T, 0, 0), R, S, members)
end

# The current of one solid conductor on the segments of its `outline`, in the `places` of the matrix `Λ` of the filler. It has no current
# `inside`. `metals` has the impedances of the metal of the conductors before it.
function SurfaceCurrent(inside::SurfaceCurrent{T}, Λ::Matrix{T}, places::Vector{Int}, outline::Vector{Segment{T}},
        cable::CableData{T}, ::Material, metals::IdDict) where {T <: Real}
    # The equivalent tube has another permeability, with which it gets the inductance of the outline.
    (; shape, material) = first(cable.regions)
    dimensions = [getfield(shape, name) for name in fieldnames(typeof(shape)) if name !== :at]
    section = (material, typeof(shape), dimensions...)
    metal = haskey(metals, section) ? Material{T, :conductor}[] : Material{T, :conductor}[material]
    w = T[perimeter(segment) for segment in outline]
    n = length(w)
    D = get!(() -> zeros(Complex{T}, n, n), metals, section)::Matrix{Complex{T}}
    return SurfaceCurrent{T}(inside.Λ, inside.rows, inside.currents, outline, D, metal, w,
        outline!(Λ, places, w), zeros(Complex{T}, n - 1, n - 1), zeros(Complex{T}, n - 1, 1), inside.members)
end

function primitive(::Type{SurfaceCurrent}, outline::AbstractShape{T}, member::CableData{T}, filler::Material) where {T <:
                                                                                                                       Real}
    (; shape, material) = first(member.regions)
    solid = length(member) == 1 && material isa CONDUCTOR && !(shape isa PerforatedShape)
    return solid && !(outline isa Circular) ? segments(outline) :
           invoke(primitive, Tuple{Type, AbstractShape{T}, CableData{T}, Material}, SurfaceCurrent, outline, member, filler)
end

sources((; currents)::SurfaceCurrent) = currents

"""
    ends(quantity, material)

Return `true` for a `material` at which the field of the `quantity` ends. For the [`SurfaceCurrent`](@ref) it is a metal. For
the [`BoundaryCharge`](@ref) it is a metal or a semicon, because the charge moves along a semicon as along metal.
"""
ends(::Type{SurfaceCurrent}, material::Material) = material isa CONDUCTOR

"""
$(TYPEDSIGNATURES)

Return the part of the field that is reflected where the material `inside` meets the material `outside`,

```math
\\rho = \\frac{\\left| \\mu_r - \\mu_r' \\right|}{\\mu_r + \\mu_r'}, \\qquad
\\rho = \\frac{\\left| \\varepsilon_r - \\varepsilon_r' \\right|}{\\varepsilon_r + \\varepsilon_r'},
```

for the [`SurfaceCurrent`](@ref) and for the [`BoundaryCharge`](@ref). It is 1 where one of them [`ends`](@ref) the field.
"""
function reflection(::Type{SurfaceCurrent}, inside::Material, outside::Material)
    μ, μ′ = nominal(inside.electric.μᵣ), nominal(outside.electric.μᵣ)
    return ends(SurfaceCurrent, inside) || ends(SurfaceCurrent, outside) ? one(μ) : abs(μ - μ′) / (μ + μ′)
end

"""
    screened(quantity, cable)

Return `true` where the layer around the filler of a `cable` has one potential for the `quantity`. The image in the bore is then
the whole field of the [`BoundaryCharge`](@ref) there. No layer is that for the [`SurfaceCurrent`](@ref), because its field enters metal.
"""
screened(::Type{SurfaceCurrent}, ::CableData) = false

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
    series!(D, M, source, formulas, cable, around, state)

Write into `D` the terms in series with the current or the charge on each part of the outline of a cable, in the unit of `M`, and add to `M` the terms of the layers
inside the outline.

For the [`SurfaceCurrent`](@ref) it is the impedance of the metal between the segments, from the formula `internal`. For the [`BoundaryCharge`](@ref)
they are the potential coefficients of the layers around the [`electrode`](@ref). A layer has the potential ``P / w_i`` under a unit charge on the part ``i``,
with the term ``P`` of its equivalent tube and the share ``w_i`` of the part in the length of the outline.
"""
function series!(D::AbstractMatrix, M::AbstractMatrix, current::SurfaceCurrent,
        (internal, _)::Tuple, ::CableData{T}, around::Complex, state) where {T <: Real}
    (; matrix, returned, pivots) = state.buffers.filler
    n = size(D, 1)
    for metal in current.metal
        ŷ, ẑ, _ = medium(state, metal)
        V, H = view(matrix, 1:n, (n + 1):2n), view(matrix, 1:n, (2n + 1):3n)
        internal(current.D, V, H, returned, pivots, current.outline, ŷ, ẑ, 2T(π) * around)
    end
    return copyto!(D, current.D)
end
