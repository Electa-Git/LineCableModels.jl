# A strand of a conductor is one conductive region, with its overlength `ℓ`, its `helices` and
# its geometric mean radius `g`.
const Strand{T} = @NamedTuple{
    S::AbstractShape{T}, material::Material{T, :conductor}, ℓ::T,
    helices::Vector{Pair{Complex{T}, T}}, g::T}

# The annulus from the outline `inner` of the part inside a conductor to its own outline `O`.
Tubular(inner::Circular, O::Circular) = Tubular(inner.r, O.r, O.at)
function Tubular(inner::AbstractShape, O::AbstractShape)
    throw(ArgumentError(
        "CableData merges the conductive regions of a terminal around a part into an " *
        "annulus about a circle; here a $(nameof(typeof(O))) lies around a " *
        "$(nameof(typeof(inner))). Declare such a conductor as one region"))
end

"""
$(TYPEDSIGNATURES)

Return the circle or the annulus that represents the cross-section `S` of a conductor in the
coaxial formulations. A circle or an annulus represents itself. Any other cross-section has
Ametani's cylinder, of the same area ``A`` and the same perimeter ``l``:

```math
r_e = \\frac{l}{2\\pi}, \\qquad r_i = \\sqrt{r_e^2 - \\frac{A}{\\pi}}.
```

An inner radius within `tolerance(r_e)` of zero, decided on `nominal`, is zero.
"""
equivalent_tubular(S::Union{Circular, Tubular}) = S
function equivalent_tubular(S::AbstractShape{T}) where {T}
    r_e = perimeter(boundary(S)) / 2T(π)
    r_i = nominal(r_e^2 - area(S) / π) <= tolerance(r_e)^2 ? zero(r_e) :
          sqrt(r_e^2 - area(S) / π)
    at = Placement{T}(zero(T), zero(T), zero(T))
    return iszero(nominal(r_i)) ? Circular{T}(r_e, at) : Tubular{T}(r_i, r_e, at)
end

# The cross-section of the part of a terminal around `regions`: that of its one region, or its
# outline from the region inside it.
cross_section(placed::CablePart, ::Vector) = placed.shape
function cross_section(part::AbstractCablePart, regions::Vector)
    return isempty(regions) ? boundary(part) :
           Tubular(boundary(last(regions)), boundary(part))
end

"""
$(TYPEDSIGNATURES)

Return the lumped circuit quantities, at direct current, of the conductors of one terminal
in parallel. Each of the `strands` has its cross-section `S`, its `material`, its overlength
`ℓ`, the `helices` that it follows and its geometric mean radius `g`. `tube` is the
cross-section of the one conductor that represents them.

A conductor ``i`` of resistivity ``\\rho_i`` has the conductance
``G_i = A(S_i) / (\\rho_i \\ell_i)`` per unit length. Its share of the current is
``w_i = G_i / \\sum_j G_j``. The conductors in parallel have the resistance
``R = 1 / \\sum_i G_i`` and the temperature coefficient ``\\alpha = \\sum_i w_i \\alpha_i``.
Their inductance is determined by their geometric mean radius ``g``, which follows from

```math
\\log g = \\sum_i w_i^2 \\log g_i + 2 \\sum_{i < j} w_i w_j \\log \\operatorname{gmd}(S_i,S_j).
```

The method sums the differences ``\\log \\operatorname{gmr}(S, 0) - \\log g_i`` and
``\\log \\operatorname{gmr}(S, 0) - \\log \\operatorname{gmd}(S_i,S_j)`` for the
cross-section ``S`` of `tube`, because ``g`` lies close to ``\\operatorname{gmr}(S, 0)``
for a thin tube.

The path of their current has ``N = \\sum_i w_i N_i`` turns per unit length. ``N_i`` is the
sum of the inverse pitches of the helices that conductor ``i`` follows about the axis of
`tube`, its centroid, signed by their direction. On a helix about another axis, the conductor
is only lengthened. The strand lay of a rope member off the axis of the rope is such a helix,
and so is the lay of a core about the axis of its cable.

# Returns

- The resistance `R` \\[Ω/m\\], the geometric mean radius `g` \\[m\\], the temperature
  coefficient `alpha` \\[1/°C\\], and the `turns`, `flux` and `linkage` of
  [`solenoid_correction`](@ref), as a named tuple.
"""
function equivalent_circuit(
        tube::AbstractShape, strands::Vector{Strand{T}}) where {T <: Real}
    S = AbstractShape{T}[strand.S for strand in strands]
    G = T[area(strand.S)::T / (strand.material.rho * strand.ℓ) for strand in strands]
    w = G ./ sum(G)
    # The sums take the differences from a radius near `g`, the strand's where there is one,
    # else the tube's.
    b = log(length(S) == 1 ? only(strands).g : gmr(tube, 0)::T)
    gap = sum(w[i]^2 * (b - log(strands[i].g)) for i in eachindex(S))
    if length(S) > 1
        # Each strand is prepared once for all its pairs.
        section = defaults(LogEnergyIntegral)
        P = [initialize_buffers(LogEnergyIntegral, s, section) for s in S]
        # Julia compiles the sum over the pairs for the union of the types in `S`. With the
        # element type `AbstractShape`, it would dispatch at each pair.
        A = convert(Vector{Union{map(typeof, S)...}}, S)
        gap += 2integrate(LogEnergyIntegral(A, A), section, (P, w, b))::T
    end
    axis = centroid(tube)::Complex{T}
    N = T[sum(N for (o, N) in strand.helices if abs(nominal(o - axis)) <= tolerance(1.0);
              init = zero(T)) for strand in strands]
    return (R = 1 / sum(G), g = exp(b - gap),
        alpha = sum(w[i] * strands[i].material.alpha for i in eachindex(w)),
        solenoid_correction(tube, w, N, S)...)
end

"""
$(TYPEDSIGNATURES)

Return the material with which the cross-section `S` has the lumped quantities of a
conductor: the resistance `R` per unit length and the geometric mean radius `g`. The
material has the resistivity ``R A(S)``, where ``A(S)`` is the area of `S`, and the relative
permeability with which ``S`` has the radius ``g``:

```math
\\mu = \\frac{\\log \\operatorname{gmr}(S, 0) - \\log g}{δ(S)},
```

where ``\\operatorname{gmr}(S, \\mu)`` is the [`gmr`](@ref) of `S` at the relative
permeability ``\\mu``, and ``δ(S) = \\log \\operatorname{gmr}(S, 0) -
\\log \\operatorname{gmr}(S, 1)`` its internal term.

# Arguments

- `S`: cross-section of the conductor.
- `R`: resistance of the conductor at `T0` \\[Ω/m\\].
- `g`: geometric mean radius of the conductor \\[m\\].
- `T0`: reference temperature of the resistance \\[°C\\].
- `alpha`: temperature coefficient of the resistance \\[1/°C\\].
"""
function equivalent_material(S::AbstractShape{T}, R::Real, g::Real, T0::Real,
        alpha::Real) where {T <: Real}
    b = log(gmr(S, 0)::T)
    return Material(Val(:conductor), R * area(S)::T, 1, (b - log(g)) / δ(S)::T, T0, alpha,
        0, 90, 0, 0)
end

"""
$(TYPEDSIGNATURES)

Return the material of one layer in which the dielectrics `media` lie side by side, each with
its fraction `f` of the area \\[dimensionless\\]. Under a radial field they are in parallel:

```math
\\frac{1}{\\rho} = \\sum_k \\frac{f_k}{\\rho_k}, \\qquad
\\varepsilon_r = \\sum_k f_k \\varepsilon_k, \\qquad
\\varepsilon_r \\tan\\delta = \\sum_k f_k \\varepsilon_k \\tan\\delta_k.
```

The other properties are those of the last material. The result is an insulator when each
material is one, and a semicon otherwise. Regions of one material have that material as
their equivalent, whatever their fractions. Materials of equal but independent uncertain
properties are not one material.
"""
function equivalent_material(media::AbstractVector{<:Material}, f::AbstractVector{<:Real})
    all(medium -> medium === first(media), media) && return first(media)
    eps_r = sum(f .* [medium.eps_r for medium in media])
    base = last(media)
    values = (
        inv(sum(f ./ [medium.rho for medium in media])), eps_r, base.mu_r, base.T0,
        base.alpha, base.rho_thermal, base.theta_max,
        sum(f .* [medium.eps_r * medium.tan_delta for medium in media]) / eps_r,
        base.sigma_solar)
    return foldl((merged, medium) -> Material(merged, medium, values...), media)
end

"""
$(TYPEDSIGNATURES)

Return the axial field of a conductor of cross-section `tube`, whose strands follow helices
about the centroid of `tube`. Strand `i` has the cross-section `S[i]`, the part `w[i]` of the
current and `N[i]` signed turns per unit length \\[1/m\\]. Its radius ``r_i`` \\[m\\] is the
distance of its centroid from that of `tube`, or the outer radius of a tube around it. Its
axial field is ``H_z = N_i w_i I`` inside its helix and zero outside
[Gudmundsdottir2010, Gudmundsdottir2011](@cite). Per unit current and over ``\\mu_0 \\pi``,
the flux of the conductor and its linkage with its own turns are

```math
\\Phi = \\sum_i w_i N_i r_i^2, \\qquad
\\Lambda = \\sum_{i, j} w_i w_j N_i N_j \\min(r_i, r_j)^2.
```

# Returns

- The `turns` ``\\sum_i w_i N_i`` \\[1/m\\], the `flux` ``\\Phi`` \\[m\\] and the `linkage`
  ``\\Lambda``, dimensionless, as a named tuple.
"""
function solenoid_correction(tube::AbstractShape, w::Vector{T}, N::Vector{T},
        S::Vector{<:AbstractShape}) where {T <: Real}
    axis = centroid(tube)::Complex{T}
    r = map(S) do s
        offset = abs((centroid(s)::Complex{T}) - axis)
        iszero(nominal(offset)) || return offset
        return r_ex(Ref{Any}(equivalent_tubular)[](s)::Union{Circular{T}, Tubular{T}})
    end
    return (turns = sum(w .* N), flux = sum(w .* N .* r .^ 2),
        linkage = sum(w[i] * w[j] * N[i] * N[j] * min(r[i], r[j])^2
        for i in eachindex(w), j in eachindex(w)))
end

# The composite of the dielectric `regions`, each with its fraction of their area.
function equivalent_material(regions::AbstractVector{CablePart{T}}) where {T <: Real}
    A = T[area(placed.shape) for placed in regions]
    return equivalent_material(
        Union{Material{T, :insulator}, Material{T, :semicon}}[placed.material
                                                              for placed in regions],
        A ./ sum(A))
end

# The tube `tube` stands for the conductor `placed`. Its material gives it the resistance and
# the geometric mean radius of that conductor. A conductor that is its own tube keeps its
# material.
function equivalent_material(::Union{Circular, Tubular},
        placed::CablePart{T, <:Union{Circular{T}, Tubular{T}}}, g::Real) where {T <: Real}
    return placed.material
end
function equivalent_material(tube::Union{Circular, Tubular}, placed::CablePart, g::Real)
    S, medium = placed.shape, placed.material
    return equivalent_material(
        tube, medium.rho / area(S), g, medium.T0, medium.alpha)
end

# The strands of a part: its conductive regions, each in the frame of the part, with its
# overlength `ℓ`, its `helices` and its geometric mean radius `g`.
function strands(part::CablePart{
        T, <:AbstractShape{T}, <:Material{T, :conductor}}) where {T <: Real}
    return Strand{T}[(S = part.shape, material = part.material, ℓ = part.ℓ,
        helices = part.helices, g = gmr(part.shape, part.material.mu_r))]
end

strands(::CablePart{T}) where {T <: Real} = Strand{T}[]
# Inference does not know which method a part of a stack or a group calls, so its return type
# is stated.
#
# The parts of a stack lie around one axis, its centroid. The centroid of a sector is not that
# of the sector with a layer around it, so a helix about the centroid of a part is given the
# axis of the stack.
function strands(stack::Stack{T}) where {T <: Real}
    axis = centroid(stack)::Complex{T}
    return mapreduce(append!, stack.items; init = Strand{T}[]) do part
        own = centroid(part)::Complex{T}
        table = strands(part)::Vector{Strand{T}}
        own == axis && return table
        return Strand{T}[(; strand...,
                             helices = [(abs(nominal(o - own)) <= tolerance(1.0) ? axis :
                                         o) => N
                                        for (o, N) in strand.helices]) for strand in table]
    end
end

# The parts of a group that follow one another are often one wire at the places of a
# course. The geometric mean radius of a cross-section does not depend on where it lies: a
# wire that is the primitive of the strand before it in `table`, at another place, has its
# radius. Its numbers are then those of that strand, with their derivatives and correlations,
# and not only equal to them.
function strands(group::Group{T}) where {T <: Real}
    table = Strand{T}[]
    for part in group.parts
        append!(table, strands(part, table)::Vector{Strand{T}})
    end
    return table
end
strands(part::AbstractCablePart{T}, ::Vector{Strand{T}}) where {T <: Real} = strands(part)
function strands(part::CablePart{T, P, <:Material{T, :conductor}},
        table::Vector{Strand{T}}) where {
        T <: Real, P <: Union{Rectangular{T}, SectorShaped{T}, Elliptic{T}, Polygonal{T}}}
    isempty(table) && return strands(part)
    (; shape, material) = part
    wire = last(table)
    S = wire.S
    S isa P && wire.material.mu_r === material.mu_r &&
    all(k -> getfield(S, k) === getfield(shape, k), 1:(fieldcount(P) - 1)) ||
        return strands(part)
    return Strand{T}[(S = shape, material, ℓ = part.ℓ, helices = part.helices, g = wire.g)]
end

# A wire that `pack` pressed into a container is, among the strands of a conductor, the wire
# before it was pressed, at the centroid of its pressed outline. The sums of
# `equivalent_circuit` over the pairs of pressed outlines take minutes for the hundreds of
# wires of one conductor.
function strands(part::CablePart{
        T, <:PackedShape{T}, <:Material{T, :conductor}}) where {T <: Real}
    S = part.shape.primary
    return Strand{T}[(S, material = part.material, ℓ = part.ℓ, helices = part.helices,
        g = gmr(S, part.material.mu_r))]
end
strands(terminal::Terminal) = strands(terminal.part)
