"""
$(TYPEDSIGNATURES)

Return the cross-section of the one region that represents a conductor. It is the outline
`O` declared for the conductor, such as the container of the fill of a stranded conductor.
`inner` is the part inside the conductor in its stack, or the outline of that part.

Inside a circle, the cross-section is the circle `O`. Around a part, it is the annulus
about the center of `O` that begins where that part ends. Any other outline is the
cross-section itself.

The cross-section does not follow the metal inside the outline. The fill between the wires
and the fill between the wires and the outline both lie inside it.

# Errors

- Throws `ArgumentError` when `O` lies around a part and one of the two outlines is not a
  circle.
"""
make_blueprint(O::Circular, ::EmptyBoundary) = O
make_blueprint(O::Circular, inner::Circular) = Tubular(inner.r, O.r, O.at)
make_blueprint(O::AbstractPrimitive, ::EmptyBoundary) = O
function make_blueprint(O::AbstractShape, inner::AbstractCablePart)
    make_blueprint(O, boundary(inner))
end
function make_blueprint(O::AbstractShape, inner::AbstractShape)
    throw(ArgumentError(
        "make_blueprint merges the conductive regions of a terminal around a part into an " *
        "annulus about a circle; here a $(nameof(typeof(O))) lies around a " *
        "$(nameof(typeof(inner))). Declare such a conductor as one region"))
end

"""
$(TYPEDSIGNATURES)

Return the lumped circuit quantities, at direct current, of the conductors of one terminal
in parallel. Their cross-sections are `S` and their materials `media`. Their overlengths
along their helices are `ℓ`, their geometric mean radii `g` and their turns per unit length
`N`. `tube` is the cross-section of the one conductor that represents them.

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
  coefficient `alpha` \\[1/°C\\] and the turns `N` \\[1/m\\], as a named tuple.
"""
function equivalent_rlcg(tube::AbstractPrimitive, S::Vector{<:AbstractShape},
        media::Vector{<:Material}, ℓ::Vector{T}, g::Vector{T},
        N::Vector{T}) where {T <: Real}
    G = [area(S[i])::T / (media[i].rho * ℓ[i]) for i in eachindex(S)]
    w = G ./ sum(G)
    b = log(gmr(tube, 0))
    gap = sum(w[i]^2 * (b - log(g[i])) for i in eachindex(S)) +
          2sum(
        (w[i] * w[j] * (b - log(gmd(S[i], S[j])::T))
        for i in eachindex(S) for j in (i + 1):length(S));
        init = zero(eltype(w)))
    return (R = 1 / sum(G), g = exp(b - gap),
        alpha = sum(w .* [medium.alpha for medium in media]), N = sum(w .* N))
end

"""
$(TYPEDSIGNATURES)

Return the material with which the cross-section `S` has the lumped quantities of a
conductor: the resistance `R` per unit length and the geometric mean radius `g`. The
material has the resistivity ``R A(S)``, where ``A(S)`` is the area of `S`, and the relative
permeability with which ``S`` has the radius ``g``:

```math
\\mu = \\frac{\\log \\operatorname{gmr}(S, 0) - \\log g}
    {\\log \\operatorname{gmr}(S, 0) - \\log \\operatorname{gmr}(S, 1)},
```

where ``\\operatorname{gmr}(S, \\mu)`` is the [`gmr`](@ref) of `S` at the relative
permeability ``\\mu``.

# Arguments

- `S`: cross-section of the conductor.
- `R`: resistance of the conductor at `T0` \\[Ω/m\\].
- `g`: geometric mean radius of the conductor \\[m\\].
- `T0`: reference temperature of the resistance \\[°C\\].
- `alpha`: temperature coefficient of the resistance \\[1/°C\\].
"""
function equivalent_material(
        S::AbstractPrimitive, R::Real, g::Real, T0::Real, alpha::Real)
    b = log(gmr(S, 0))
    return Material(Val(:conductor), R * area(S), 1,
        (b - log(g)) / (b - log(gmr(S, 1))), T0, alpha, 0, 90, 0, 0)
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

# The strands of a resolved part are its conductive regions. Each lies in the frame `at`, with
# the overlength `ℓ` and the turns per unit length `N` of the lays above it, and carries its
# geometric mean radius `g`.
function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real,
        placed::CablePart{T,
            <:Region{T, <:Union{AbstractPrimitive{T}, Offset{T}},
                <:Material{T, :conductor}}}) where {T <: Real}
    push!(strands,
        (S = resolve(at, placed.shape), material = placed.source.material, ℓ = ℓ, N = N,
            g = gmr(placed.shape, placed.source.material.mu_r)))
    return strands
end
make_blueprint(strands::Vector, ::Placement, ::Real, ::Real, ::CablePart) = strands

function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real, stack::Stack)
    foreach(item -> make_blueprint(strands, at, ℓ, N, item), stack.items)
    return strands
end
function make_blueprint(
        strands::Vector, at::Placement, ℓ::Real, N::Real, terminal::Terminal)
    return make_blueprint(strands, at, ℓ, N, terminal.part)
end
function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real, group::Group)
    return make_blueprint(strands, at, ℓ, N, group.contents)
end

# The sub-cables of an enclosure or an assembly are no strands of one conductor.
function make_blueprint(
        ::Vector, ::Placement, ::Real, ::Real, part::Union{Enclosure, Assembly})
    throw(ArgumentError(
        "make_blueprint reduces the conductive regions of one conductor; " *
        "a terminal around the sub-cables of a $(nameof(typeof(part))) is no such conductor"))
end

# The part of a repeat lists its conductive regions once, in its own frame, and each copy
# places them. The turns of the part are turns about its own axis. They count for a copy on
# the axis of the repeat, and a helix about another axis only lengthens its regions.
function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real,
        repeat::Repeat{T, <:AbstractVector{Placement{T}}}) where {T <: Real}
    own = make_blueprint(empty(strands), Placement(0, 0), one(ℓ), zero(N), repeat.part)
    for copy in repeat.pattern, strand in own

        push!(strands,
            (S = resolve(at * copy, strand.S), material = strand.material,
                ℓ = ℓ * strand.ℓ,
                N = N + (iszero(nominal(distance(copy))) ? strand.N : zero(strand.N)),
                g = strand.g))
    end
    return strands
end

# A lay over one region declares a laid conductor by that region. The resistance of the
# region includes the overlength of its metal, and its helix adds the turns of its current.
function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real,
        lay::Lay{T, <:CablePart{T}}) where {T <: Real}
    return make_blueprint(strands, at, ℓ,
        N + inv(lay.helix.dir * pitch(lay.helix, support(lay.part.shape))), lay.part)
end

# A laid member follows the helix at the lay radius `r` of the centroid of its outline, and
# so does each of its regions. The overlengths of nested lays multiply. The turns of the lay
# add to the turns of the member for a copy on the axis of the lay. Elsewhere the turns of
# the member are turns about another axis and do not count.
function make_blueprint(strands::Vector, at::Placement, ℓ::Real, N::Real,
        lay::Lay{T, <:Repeat{T, <:AbstractVector{Placement{T}}}}) where {T <: Real}
    own = make_blueprint(empty(strands), Placement(0, 0), one(ℓ), zero(N), lay.part.part)
    c = centroid(boundary(lay.part.part))
    for copy in lay.part.pattern, strand in own

        r = distance(copy(c))
        push!(strands,
            (S = resolve(at * copy, strand.S), material = strand.material,
                ℓ = ℓ * overlength(lay.helix, r) * strand.ℓ,
                N = N + inv(lay.helix.dir * pitch(lay.helix, r)) +
                    (iszero(nominal(distance(copy))) ? strand.N : zero(strand.N)),
                g = strand.g))
    end
    return strands
end
