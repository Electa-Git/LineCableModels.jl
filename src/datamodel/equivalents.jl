# A strand of a conductor is one conductive region, with its overlength `ℓ` and its `helices`.
const Strand{T} = @NamedTuple{
    S::AbstractShape{T}, material::Material{T, :conductor}, ℓ::T,
    helices::Vector{Pair{Circular{T}, T}}}

"""
$(TYPEDSIGNATURES)

Return the circle or the annulus that represents the cross-section `S` of a conductor in the
coaxial formulations. A circle or an annulus represents itself, and an annulus without a bore is a
circle. Any other cross-section has Ametani's cylinder about the centroid of its outline, of the same
area ``A`` and the same perimeter ``l``:

```math
r_e = \\frac{l}{2\\pi}, \\qquad r_i = \\sqrt{r_e^2 - \\frac{A}{\\pi}}.
```

An inner radius within `tolerance(r_e)` of zero, decided on `nominal`, is zero.
"""
equivalent_tubular(S::Circular) = S
function equivalent_tubular(S::Tubular{T}) where {T}
    return iszero(nominal(S.ri)) ? Circular{T}(S.ro, S.at) : S
end
function equivalent_tubular(S::AbstractShape{T}) where {T}
    outline = boundary(S)
    r_e = perimeter(outline) / 2T(π)
    r_i = nominal(r_e^2 - area(S) / π) <= tolerance(r_e)^2 ? zero(r_e) :
          sqrt(r_e^2 - area(S) / π)
    at = Placement{T}(reim(centroid(outline))..., zero(T))
    return iszero(nominal(r_i)) ? Circular{T}(r_e, at) : Tubular{T}(r_i, r_e, at)
end

"""
$(TYPEDSIGNATURES)

Return the `outline` of a cross-section as about `n` straight segments, counterclockwise. The coaxial formulation computes
the current and the charge on them for a conductor that is no circle.

Each curve of the outline has a number of segments in proportion to its length, and at least two. They are shorter toward the ends of
the curve, because the current and the charge are densest at a corner. A chord of an arc moves outward by 2/3 of its height, and
then encloses the area of the arc. Two neighbors meet halfway between their ends, so that the outline is closed.
"""
function segments(outline::AbstractShape{T}, n::Int = 32) where {T <: Real}
    corners, moves, l = Complex{T}[], Complex{T}[], perimeter(outline)
    for curve in first(Contour(outline).paths)
        m = max(2, round(Int, nominal(n * perimeter(curve) / l)))
        t = T[(1 - cospi(T(j) / m)) / 2 for j in 0:m]
        for j in 1:m
            p, q = curve(t[j]), curve(t[j + 1])
            push!(corners, p)
            # The mean height of an arc over its chord is 2/3 of the largest.
            push!(moves, 2 * (curve((t[j] + t[j + 1]) / 2) - (p + q) / 2) / 3)
        end
    end
    corners .+= (moves .+ circshift(moves, 1)) ./ 2
    return Segment{T}[Segment{T}(p, q) for (p, q) in zip(corners, circshift(corners, -1))]
end

# The cross-section of the part of a terminal around the regions `inside`: that of its one
# region, or its outline without that of the region inside it. Between two circles about one
# center it is an annulus.
cross_section(region::Solid, ::Vector) = region.shape
function cross_section(part::AbstractCablePart{T}, inside::Vector) where {T}
    outline = boundary(part)
    isempty(inside) && return outline
    hole = boundary(last(inside))
    return hole isa Circular && outline isa Circular &&
           nominal(abs(hole.at(0) - outline.at(0))) <= tolerance(outline.r) ?
           Tubular{T}(hole.r, outline.r, outline.at) :
           PerforatedShape{T}(outline, AbstractShape{T}[hole])
end

"""
$(TYPEDSIGNATURES)

Return the lumped circuit quantities, at direct current, of the conductors of one terminal
in parallel. Each of the `strands` has its cross-section `S`, its `material`, its overlength
`ℓ` and the `helices` that it follows. `tube` is the cross-section of the one conductor that
represents them.

A conductor ``i`` of resistivity ``\\rho_i`` has the conductance
``G_i = A(S_i) / (\\rho_i \\ell_i)`` per unit length. Its share of the current is
``w_i = G_i / \\sum_j G_j``. The conductors in parallel have the resistance
``R = 1 / \\sum_i G_i`` and the temperature coefficient ``\\alpha = \\sum_i w_i \\alpha_i``.
Their inductance is determined by their geometric mean radius ``g``, which follows from

```math
\\log g = \\sum_i w_i^2 \\log g_i + 2 \\sum_{i < j} w_i w_j \\log \\operatorname{gmd}(S_i,S_j).
```

The geometric mean radius ``g_i`` of conductor ``i`` is the [`gmr`](@ref) of ``S_i`` at its
relative permeability. It does not depend on the place of ``S_i``.

The method sums the differences ``\\log \\operatorname{gmr}(S, 0) - \\log g_i`` and
``\\log \\operatorname{gmr}(S, 0) - \\log \\operatorname{gmd}(S_i,S_j)`` for the
cross-section ``S`` of `tube`, because ``g`` lies close to ``\\operatorname{gmr}(S, 0)``
for a thin tube.

The current of the terminal follows the helices of its conductors. The conductors of one
course wind on one circle, and their shares of the current give it ``\\sum_i w_i N_i`` turns
per unit length.

# Returns

- The resistance `R` \\[Ω/m\\], the geometric mean radius `g` \\[m\\], the temperature
  coefficient `alpha` \\[1/°C\\], and the `helices` of the current, each circle with its
  turns, as a named tuple.
"""
function equivalent_circuit(
        tube::AbstractShape, strands::Vector{Strand{T}}) where {T <: Real}
    S = AbstractShape{T}[strand.S for strand in strands]
    G = T[area(strand.S)::T / (strand.material.electric.ρ * strand.ℓ) for strand in strands]
    w = G ./ sum(G)
    g = T[gmr(strand.S, strand.material.electric.μᵣ) for strand in strands]
    # The sums take the differences from a radius near `g`, the strand's where there is one,
    # else the tube's.
    b = log(length(S) == 1 ? only(g) : gmr(tube, 0)::T)
    gap = sum(w[i]^2 * (b - log(g[i])) for i in eachindex(S))
    if length(S) > 1
        # Each strand is prepared once for all its pairs.
        section = defaults(LogEnergyIntegral)
        P = [initialize_buffers(LogEnergyIntegral, s, section) for s in S]
        # Julia compiles the sum over the pairs for the union of the types in `S`. With the
        # element type `AbstractShape`, it would dispatch at each pair.
        A = convert(Vector{Union{map(typeof, S)...}}, S)
        gap += 2integrate(LogEnergyIntegral(A, A), section, (P, w, b))::T
    end
    # The strands of a course wind on one circle. Their turns are summed on it.
    helices = Pair{Circular{T}, T}[]
    for (i, strand) in enumerate(strands), (circle, N) in strand.helices

        k = findfirst(helix -> first(helix) === circle, helices)
        if k === nothing
            push!(helices, circle => w[i] * N)
        else
            helices[k] = circle => last(helices[k]) + w[i] * N
        end
    end
    return (; R = 1 / sum(G), g = exp(b - gap),
        alpha = sum(w[i] * strands[i].material.electric.α for i in eachindex(w)), helices)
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
\\log \\operatorname{gmr}(S, 1)`` its internal term. The thermal properties of the material are
not given.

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
    return Material(Val(:conductor);
        electric = (; rho = R * area(S)::T, mu_r = (b - log(g)) / δ(S)::T, T0, alpha))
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

The other electrical properties are those of the last material, and the thermal properties are
not given. The result is an insulator when each
material is one, and a semicon otherwise. Regions of one material have that material as
their equivalent, whatever their fractions. Materials of equal but independent uncertain
properties are not one material.
"""
function equivalent_material(media::AbstractVector{<:Material}, f::AbstractVector{<:Real})
    all(medium -> medium === first(media), media) && return first(media)
    eps_r = sum(f .* [medium.electric.εᵣ for medium in media])
    base = last(media).electric
    electric = (;
        rho = inv(sum(f ./ [medium.electric.ρ for medium in media])), eps_r,
        mu_r = base.μᵣ, T0 = base.T₀, alpha = base.α,
        tan_delta = sum(f .* [medium.electric.εᵣ * medium.electric.tanδ
                         for medium in media]) / eps_r)
    return foldl((merged, medium) -> Material(merged, medium; electric), media)
end

"""
$(TYPEDSIGNATURES)

Return the linkage of the axial fields of two conductors, or of one with itself, per unit
currents and over ``\\mu_0 \\pi``, dimensionless. Their currents follow the helices `p` and `q`,
each a circle ``D`` with its turns ``N`` per unit length \\[1/m\\]. The axial field of a helix is
``H_z = N I`` inside its circle and zero outside
[Gudmundsdottir2010, Gudmundsdottir2011](@cite). Two helices are linked over the area that
their circles share:

```math
L = \\frac{1}{\\pi} \\sum_{i \\in p} \\sum_{j \\in q} N_i N_j \\, |D_i \\cap D_j|.
```

For two helices about one axis, ``|D_i \\cap D_j| = \\pi \\min(r_i, r_j)^2``.
"""
function solenoid_correction(
        p::Vector{Pair{Circular{T}, T}}, q::Vector{Pair{Circular{T}, T}}) where {T <: Real}
    L = zero(T)
    for (D, N) in p, (E, M) in q

        r, R = minmax(D.r, E.r)
        d = abs(D.at(0) - E.at(0))
        if nominal(d) <= nominal(R - r)
            L += N * M * r^2
        elseif nominal(d) < nominal(R + r)
            # The common chord has the half length `h` and lies `x` from the center of `r`.
            x = (d^2 + r^2 - R^2) / 2d
            h = sqrt((d - (R - r)) * (R + r - d) * (d + (R - r)) * (d + (R + r))) / 2d
            L += N * M * (r^2 * atan(h, x) + R^2 * atan(h, d - x) - d * h) / π
        end
    end
    return L
end

# The composite of the dielectric `regions`, each with its fraction of their area.
function equivalent_material(regions::AbstractVector{Solid{T}}) where {T <: Real}
    A = T[area(placed.shape) for placed in regions]
    return equivalent_material(
        Union{Material{T, :insulator}, Material{T, :semicon}}[placed.material
                                                              for placed in regions],
        A ./ sum(A))
end

# The material of the one region `S` of a conductor of the `strands` of the lumped quantities
# `circuit`. One strand that fills `S` is the conductor itself, with its own material at the
# resistivity of its overlength.
function equivalent_material(S::AbstractShape, strands::Vector{<:Strand}, circuit::NamedTuple)
    (; material, ℓ) = first(strands)
    length(strands) == 1 && only(strands).S == S || return equivalent_material(
        S, circuit.R, circuit.g, material.electric.T₀, circuit.alpha)
    isone(nominal(ℓ)) && return material
    (; ρ, εᵣ, μᵣ, T₀, α, tanδ) = material.electric
    return Material(Val(:conductor);
        electric = (;
            rho = ℓ * ρ, eps_r = εᵣ, mu_r = μᵣ, T0 = T₀, alpha = α, tan_delta = tanδ),
        material.thermal)
end

# Return the material with which `tube` has the resistance and the geometric mean radius of
# the conductor `placed`. A circular or a tubular conductor is its own tube and keeps its
# material.
function equivalent_material(::Union{Circular, Tubular},
        placed::Solid{T, <:Union{Circular{T}, Tubular{T}}}, g::Real) where {T <: Real}
    return placed.material
end
function equivalent_material(tube::Union{Circular, Tubular}, placed::Solid, g::Real)
    (; ρ, T₀, α) = placed.material.electric
    return equivalent_material(tube, ρ / area(placed.shape), g, T₀, α)
end

# The strands of a part: its conductive regions, each in the frame of the part, with its
# overlength `ℓ` and its `helices`.
function strands(part::Solid{
        T, <:AbstractShape{T}, <:Material{T, :conductor}}) where {T <: Real}
    return Strand{T}[(S = part.shape, material = part.material, ℓ = overlength(part),
        helices = [circle => inv(pitch(lay, circle.r)) for (circle, lay) in part.helices])]
end

strands(::Solid{T}) where {T <: Real} = Strand{T}[]
# Inference does not know which method a part of a collection calls, so its return type is
# stated.
function strands(part::Union{Group{T}, Stranded{T}}) where {T <: Real}
    return mapreduce(part -> strands(part)::Vector{Strand{T}}, append!, part.parts;
        init = Strand{T}[])
end

# A wire that `pack` pressed into a container is, among the strands of a conductor, the wire
# before it was pressed, at the centroid of its pressed outline. The sums of
# `equivalent_circuit` over the pairs of pressed outlines take minutes for the hundreds of
# wires of one conductor.
function strands(part::Solid{
        T, <:PackedShape{T}, <:Material{T, :conductor}}) where {T <: Real}
    return strands(Solid{T}(part.tag, part.shape.primary, part.material, part.helices))
end
strands(terminal::Terminal) = strands(terminal.part)
