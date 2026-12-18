# A strand of a conductor is one conductive region, with its overlength `ℓ`, its turns per unit
# length `N` and its geometric mean radius `g`.
const Strand{T} = @NamedTuple{
    S::AbstractShape{T}, material::Material{T, :conductor}, ℓ::T, N::T, g::T}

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
    return iszero(nominal(r_i)) ? Circular(r_e) : Tubular(r_i, r_e)
end

# The tube of a part whose cross-section is `S`, around `before`, the outside of the last tube.
# An offset around an outline other than a circle is the annulus of its thickness around
# `before`.
equivalent_tubular(::AbstractCablePart, S::AbstractShape, ::Any) = equivalent_tubular(S)
function equivalent_tubular(
        placed::CablePart{T, <:Region{T, <:Offset{T}}, <:PerforatedShape{T}},
        ::AbstractShape, before::Circular) where {T <: Real}
    return resolve(before, placed.source.primitive)
end
function equivalent_tubular(
        lay::Lay{T, <:CablePart{T}}, S::AbstractShape, before) where {T <: Real}
    return equivalent_tubular(lay.part, S, before)
end

# The cross-section of the part of a terminal around `regions`: that of its one region, or its
# outline from the region inside it.
cross_section(placed::CablePart, ::Vector) = placed.shape
cross_section(lay::Lay{T, <:CablePart{T}}, ::Vector) where {T <: Real} = lay.part.shape
function cross_section(part::AbstractCablePart, regions::Vector)
    return isempty(regions) ? boundary(part) :
           Tubular(boundary(last(regions)), boundary(part))
end

"""
$(TYPEDSIGNATURES)

Return the lumped circuit quantities, at direct current, of the conductors of one terminal
in parallel. Each of the `strands` has its cross-section `S`, its `material`, its overlength `ℓ`
along its helix, its turns per unit length `N` and its geometric mean radius `g`. `tube` is the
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
`tube`, signed by their direction. On a helix about another axis, the conductor is only
lengthened. The strand lay of a rope member off the axis of the rope is such a helix.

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
    # Each strand is prepared once for all its pairs.
    section = defaults(LogEnergyIntegral)
    P = Any[initialize_buffers(LogEnergyIntegral, s, section) for s in S]
    gap = sum(w[i]^2 * (b - log(strands[i].g)) for i in eachindex(S)) +
          2sum(
        (w[i] * w[j] *
         (b + integrate(LogEnergyIntegral(S[i], S[j]), section,
             (P[i], P[j]))::T)
        for i in eachindex(S) for j in (i + 1):length(S));
        init = zero(T))
    return (R = 1 / sum(G), g = exp(b - gap),
        alpha = sum(w[i] * strands[i].material.alpha for i in eachindex(w)),
        solenoid_correction(tube, w, T[strand.N for strand in strands], S)...)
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

Declare the region of the cross-section `S` that represents a conductor of the resistance
`R` per unit length and the geometric mean radius `g`. Its material is the
[`equivalent_material`](@ref) of `S` for `R` and `g`.

# Arguments

- `tag`: name of the region within the cable.
- `S`: cross-section of the region.
- `R`: resistance of the conductor at `T0` \\[Ω/m\\].
- `g`: geometric mean radius of the conductor \\[m\\].
- `T0`: reference temperature of the resistance \\[°C\\].
- `alpha`: temperature coefficient of the resistance \\[1/°C\\].
"""
function Region(tag::Symbol, S::AbstractPrimitive, R::Real, g::Real, T0::Real, alpha::Real)
    return Region(tag, S, equivalent_material(S, R, g, T0, alpha))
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
their equivalent, whatever their fractions.
"""
function equivalent_material(media::AbstractVector{<:Material}, f::AbstractVector{<:Real})
    allequal(media) && return first(media)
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
        Union{Material{T, :insulator}, Material{T, :semicon}}[placed.source.material
                                                              for placed in regions],
        A ./ sum(A))
end

# The tube `tube` stands for the conductor `placed`. Its material gives it the resistance and
# the geometric mean radius of that conductor. A conductor that is its own tube keeps its
# material.
function equivalent_material(
        ::Union{Circular, Tubular}, placed::CablePart{T, <:Region{T},
            <:Union{Circular{T}, Tubular{T}}},
        g::Real) where {T <: Real}
    return placed.source.material
end
function equivalent_material(tube::Union{Circular, Tubular}, placed::CablePart, g::Real)
    S, medium = placed.shape, placed.source.material
    return equivalent_material(
        tube, medium.rho / area(S), g, medium.T0, medium.alpha)
end

# A region of the data of a cable is its cross-section: it declares that cross-section, or its
# outline where the parts inside it perforate it.
function CablePart(tag::Symbol, S::AbstractPrimitive, medium::Material)
    return CablePart(Region(tag, S, medium), S)
end
function CablePart(tag::Symbol, S::PerforatedShape, medium::Material)
    return CablePart(Region(tag, boundary(S), medium), S)
end

# The one region that represents a dielectric part of a cable. The regions of a group tile its
# container, a circle or an annulus, and are one region of their equivalent material.
function CablePart(placed::CablePart)
    return CablePart(placed.source.tag, placed.shape, placed.source.material)
end
function CablePart(group::Group{T,
        <:CablePart{T,
            <:Region{T}, <:PerforatedShape{T, <:Union{Circular{T}, Tubular{T}}}}}) where {T <:
                                                                                          Real}
    pieces = CablePart{T}[]
    foreach(placed -> push!(pieces, placed), group)
    return CablePart(group.fill.source.tag, group.fill.shape.outer,
        equivalent_material(pieces))
end
function CablePart(part::AbstractCablePart)
    throw(ArgumentError(
        "CableData forms a dielectric tube from a region or from a group in a circle or " *
        "an annulus; a $(nameof(typeof(part))) is neither"))
end

# The strands of a resolved part: its conductive regions, each in the frame of the part,
# with its overlength `ℓ`, its turns per unit length `N` and its geometric mean radius `g`.
function strands(placed::CablePart{T,
        <:Region{T, <:Union{AbstractPrimitive{T}, Offset{T}},
            <:Material{T, :conductor}}}) where {T <: Real}
    (; source, shape) = placed
    return Strand{T}[(S = shape, material = source.material, ℓ = T(1), N = zero(T),
        g = gmr(shape, source.material.mu_r))]
end
strands(::CablePart{T}) where {T <: Real} = Strand{T}[]
function strands(stack::Stack{T}) where {T <: Real}
    return mapreduce(strands, append!, stack.items; init = Strand{T}[])
end
strands(terminal::Terminal) = strands(terminal.part)
strands(group::Group) = strands(group.contents)

# The sub-cables of an enclosure or an assembly are no strands of one conductor.
function strands(part::Union{Enclosure, Assembly})
    throw(ArgumentError(
        "CableData reduces the conductive regions of one conductor; " *
        "a terminal around the sub-cables of a $(nameof(typeof(part))) is no such conductor"))
end

# The part of a repeat lists its strands once, in its own frame, and each copy places them.
# The turns of the part are turns about its own axis. They count for a copy on the axis of
# the repeat, and a helix about another axis only lengthens its strands.
function strands(repeat::Repeat{T, <:AbstractVector{Placement{T}}}) where {T <: Real}
    own = strands(repeat.part)
    return Strand{T}[(S = resolve(at, S), material, ℓ,
                         N = iszero(nominal(distance(at))) ? N : zero(T), g)
                     for at in repeat.pattern for (; S, material, ℓ, N, g) in own]
end

# A lay over one region declares a laid conductor by that region. The resistance of the
# region includes the overlength of its metal, and its helix adds the turns of its current at the
# outer radius of its tube.
function strands(lay::Lay{T, <:CablePart{T}}) where {T <: Real}
    N = convert(T, inv(lay.helix.dir *
                       pitch(lay.helix, r_ex(equivalent_tubular(lay.part.shape)))))
    return Strand{T}[(; S, material, ℓ, N, g)
                     for (; S, material, ℓ, g) in strands(lay.part)]
end

# A laid member follows the helix at the lay radius `r` of the centroid of its outline, and
# so does each of its strands. The overlengths of nested lays multiply, and the turns of the
# lay add to those of the member on its axis.
function strands(lay::Lay{
        T, <:Repeat{T, <:AbstractVector{Placement{T}}}}) where {T <: Real}
    (; helix, part) = lay
    c = centroid(boundary(part.part))
    table = strands(part)
    own = length(table) ÷ length(part.pattern)
    for (k, at) in enumerate(part.pattern), i in ((k - 1) * own + 1):(k * own)

        r = distance(at(c))
        (; S, material, ℓ, N, g) = table[i]
        table[i] = (; S, material, ℓ = overlength(helix, r) * ℓ,
            N = inv(helix.dir * pitch(helix, r)) + N, g)
    end
    return table
end
