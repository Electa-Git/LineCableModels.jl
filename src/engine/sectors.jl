"""
$(TYPEDEF)

The closed form for the charge of sector cores that lie side by side around the axis of a round filler, for a
[`BoundaryCharge`](@ref). It is the geometry alone, computed once.

A core has two flat sides, each along the side of its neighbor, and a back. The closed form is a capacitance for each
back and one for each gap between two neighbors, and the harmonics of the field between the backs and the bore. The
charge of a core lies on its electrode, the outline of its outermost metal or semicon. The layers around the
electrode are those of the closed form.

`Sectors(filler, sides, cable, N)` computes it for the outlines of a `filler`, their `sides` from [`gaps`](@ref) and `N` harmonic orders at the bore. The matrices with two
rows have one for the clockwise side of each core and one for the other.

$(TYPEDFIELDS)
"""
struct Sectors{T <: Real}
    "Columns of the conductors of each core."
    columns::Vector{UnitRange{Int}}
    "Number of the electrode among the layers of each core."
    electrode::Vector{Int}
    "Number of the counterclockwise neighbor of each core."
    next::Vector{Int}
    "Thickness of each layer around the electrode of each core \\[m\\], from the inside out."
    t::Vector{Vector{T}}
    "Radius ``r`` of each back \\[m\\], the mean of its distance to the axis of the bore."
    r::Vector{T}
    "Term ``H = \\ln(c / r)`` of each back, with the radius ``c`` of the bore."
    H::Vector{T}
    "Distance ``p`` of a side to the middle of the gap beside it \\[m\\], the mean over the side."
    p::Matrix{T}
    "Angle ``\\alpha`` from the direction of each core to the middle of the gap beside it \\[rad\\]."
    α::Matrix{T}
    "Half the coefficient of the slot between two backs, ``\\gamma(w / h) / 2``."
    slot::Matrix{T}
    "Term ``L / p + \\lambda`` of the side and of the angle of the core at the axis."
    plate::Matrix{T}
    "Term ``\\kappa(p, h)`` of the right angle between a side and the back."
    corner::Matrix{T}
    "Term ``(\\alpha - \\theta) / \\ln(c / r') `` of the back beside a corner."
    edge::Matrix{T}
    "Harmonics ``\\sigma`` of the potential of the backs, one column per core for its unit potential."
    σ::Matrix{T}
end

"""
    gaps(filler, cable)

Return the flat sides of the sectors in the `filler` of a `cable` and the gaps between them, or `nothing` where the closed
form of [`Sectors`](@ref) is not valid.

It is valid where each member is one core without a bore, all its outlines from the electrode outward are sectors, and
each flat side has that of a neighbor beside it, within 30° of parallel. The closed form takes the field between two sides
as that between two planes. Each electrode lies apart from the bore and from those of its neighbors, because the
capacitance between metals in contact has no limit. The sides have no rounded corners.

# Returns

- `next`: number of the counterclockwise neighbor of each sector.
- `ℓ`, `ends`, `p`: length of each side, its outer end from the axis of the bore, and its distance to the middle of its
  gap \\[m\\]. The first row of `ends` and `p` is that of the clockwise side.
- `gap`: direction of the gap after each sector.
- `back`: largest distance of a sector to the axis of the bore \\[m\\].
"""
function gaps(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}},
        cable::CableData{T}) where {T <: Real}
    all(cable.members) do core
        isempty(core.members) &&
            all(view(core.regions,
                electrode(BoundaryCharge, core):length(core.regions))) do region
                outline = boundary(region.shape)
                outline isa SectorShaped && iszero(nominal(outline.ri))
            end
    end || return nothing
    metals, axis, c = filler.holes, filler.outer.at(0), filler.outer.r
    P, back = length(metals), maximum(metal -> far(metal, axis), metals)
    φ = T[metal.at.φ for metal in metals]
    # The counterclockwise neighbor of each sector.
    turn = sortperm(φ; by = angle -> mod2pi(nominal(angle)))
    next = similar(turn)
    next[turn] = circshift(turn, -1)
    # The directions of the sides, their lengths and their outer ends.
    side = Complex{T}[cis(metal.at.φ + sign * metal.span / 2)
                      for sign in (-1, 1), metal in metals]
    tip = Complex{T}[metal.at(0) - axis + metal.apex * cis(metal.at.φ) for metal in metals]
    ℓ = map(metals) do (; ro, span, apex)
        sqrt(ro^2 - (apex * sin(span / 2))^2) - apex * cos(span / 2)
    end
    ends = Complex{T}[tip[k] + ℓ[k] * side[i, k] for i in 1:2, k in 1:P]
    # The direction of the gap after each sector, and the distance of each side to the middle of its gap.
    gap, p = zeros(Complex{T}, P), zeros(T, 2, P)
    for (k, j) in enumerate(next)
        gap[k] = side[2, k] + side[1, j]
        p[2, k] = p[1, j] = imag((tip[j] - tip[k] + ends[1, j] - ends[2, k]) / gap[k]) *
                            abs(gap[k]) / 4
    end
    valid = nominal(c - back) > tolerance(c) &&
            all(eachindex(next)) do k
        abs(angle(nominal(side[1, next[k]] / side[2, k]))) <= π / 6 &&
        nominal(p[2, k]) > tolerance(c)
    end
    return valid ? (; next, ℓ, ends, gap, p, back) : nothing
end

function Sectors(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}},
        (; next, ℓ, ends, gap, p)::NamedTuple, cable::CableData{T}, N::Int) where {T <:
                                                                                   Real}
    (; members) = cable
    metals, c, P = filler.holes, filler.outer.r, length(members)
    electrodes = Int[electrode(BoundaryCharge, core) for core in members]
    φ = T[metal.at.φ for metal in metals]
    z = Complex{T}[metal.at(0) - filler.outer.at(0) for metal in metals]
    α = zeros(T, 2, P)
    for (k, j) in enumerate(next)
        middle = ends[2, k] + ends[1, j]
        α[2, k], α[1, j] = angle(middle * cis(-φ[k])), -angle(middle * cis(-φ[j]))
    end
    λ, unit = zeros(T, P), one(T)
    for (k, j) in enumerate(next)
        β = angle(gap[j] / gap[k])
        nominal(β) <= 0 && (β += 2T(π))
        λ[j] = (digamma(unit - β / 2T(π)) - digamma(unit) + 2log(2unit)) / T(π)
    end
    # Half of the arc of a rounded corner is taken as a part of either face that it joins.
    setback(k, turn) = metals[k].fillet * (tan(turn / 2) - turn / 2)
    # The mean over the back is that of Simpson's rule.
    r = T[(abs(ends[1, k]) + 4abs(z[k] + metals[k].ro * cis(φ[k])) + abs(ends[2, k])) / 6
          for k in 1:P]
    H = T[log(c / rₖ) for rₖ in r]
    slot, plate, corner, edge = ntuple(_ -> zeros(T, 2, P), 4)
    σ = zeros(T, 2N, P)
    for k in 1:P
        back = setback(k, T(π) / 2)
        L = ℓ[k] - back - setback(k, T(π) - metals[k].span)
        charge = zeros(T, 2)
        for i in 1:2
            r′ = abs(ends[i, k])
            h = r′ * log(c / r′)
            θ = (2i - 3) * angle(ends[i, k] * cis(-φ[k])) - back / r′
            x = (p[i, k] + back) / h
            slot[i, k] = 2 / T(π) * (x * atan(x) - log1p(x^2) / 2)
            x = p[i, k] / h
            corner[i, k] = 2 / T(π) *
                           (log((x^2 + 1) / 4x) + atan(x) / x + x * atan(inv(x)))
            plate[i, k] = L / p[i, k] + λ[k]
            edge[i, k] = (α[i, k] - θ) / log(c / r′)
            # The angle of the charge at one potential.
            charge[i] = α[i, k] - H[k] * slot[i, k]
        end
        for n in 1:N
            # The integral of the potential times `cis(n * angle)`, by the two ends of the charge.
            a, b = ntuple(2) do i
                x = 4 / T(π) * p[i, k] / r[k]
                cis(n * (φ[k] + (2i - 3) * charge[i])) * sin(n * x) / x
            end
            σ[2n - 1, k], σ[2n, k] = reim((b - a) / (im * T(π) * n^2))
        end
    end
    n = length.(members)
    return Sectors{T}(
        [(stop - n + 1):stop for (stop, n) in zip(cumsum(n), n)], electrodes, next,
        Vector{T}[diff(T[boundary(region.shape).ro for region in core.regions[k:end]])
                  for (core, k) in zip(members, electrodes)],
        r, H, p, α, slot, plate, corner, edge, σ)
end

unknowns((; r, σ)::Sectors) = (length(r) + size(σ, 1) + 2, 2length(r))

"""
$(TYPEDSIGNATURES)

Add to `M` the potential coefficients of sector cores in their filler, by the closed form of [`Sectors`](@ref).

# Capacitances

Take two neighbors at one potential, with the bore at zero. Only their backs have a charge. Take them at
opposite potentials: the middle of the gap between them is at zero potential, and the flat sides and
the corners have a charge too. The part of a core on one side of its direction has, per unit length and
unit potential, the charge ``C_\\mathrm{same}`` in the first case and
``C_\\mathrm{same} + \\Delta C`` in the second:

```math
\\begin{aligned}
C_\\mathrm{same} &= b\\, \\alpha - \\frac{\\varepsilon_b}{2}\\; \\gamma\\!\\left(\\frac{w}{h}\\right), \\\\
\\Delta C &= L\\, a + \\varepsilon_a \\lambda + \\sqrt{\\varepsilon_a \\varepsilon_b}\\; \\kappa(p, h)
    - b' (\\alpha - \\theta) + \\frac{\\varepsilon_b}{2}\\; \\gamma\\!\\left(\\frac{w}{h}\\right).
\\end{aligned}
```

The capacitance of a core to the bore of the radius ``c`` is the sum of ``C_\\mathrm{same}`` over its two
sides. That between two neighbors is the mean of ``\\Delta C / 2`` over the two sides of their gap. The
back has the mean radius ``r`` and extends over the angle ``\\theta``. The middle of the gap lies at the
angle ``\\alpha``, and at the distance ``p`` from the side of the length ``L``.

The capacitance from the back to the bore is ``b``, per radian. That from a side to the middle of its gap
is ``a``, per unit of length of the side. The layers around the electrodes and the filler are in series:

```math
\\frac{1}{b} = \\frac{\\ln(c / r)}{\\hat\\varepsilon_f}
    + \\sum_l \\ln\\frac{r_{l + 1}}{r_l} \\left(\\frac{1}{\\hat\\varepsilon_l} - \\frac{1}{\\hat\\varepsilon_f}\\right), \\qquad
\\frac{2}{a} = \\frac{2 p}{\\hat\\varepsilon_f}
    + \\sum_l t_l \\left(\\frac{1}{\\hat\\varepsilon_l} - \\frac{1}{\\hat\\varepsilon_f}\\right),
```

with ``\\hat\\varepsilon = \\hat y / s`` of each layer and of the filler ``f``. The first sum runs over the
layers of the core, and the second over those of both cores. The uniform media of the same capacitances
are ``\\varepsilon_a = p\\, a`` and ``\\varepsilon_b = b \\ln(c / r)``. The other terms are those of the field
at the ends of the gaps, by conformal mapping. The end of the back lies at the distance ``r'`` from the
axis and at ``h = r' \\ln(c / r')`` from the bore, with ``b' = \\varepsilon_b / \\ln(c / r')``:

```math
\\begin{aligned}
\\gamma(x) &= \\frac{4}{\\pi} \\left( x \\arctan x - \\tfrac{1}{2} \\ln(1 + x^2) \\right), \\\\
\\kappa(p, h) &= \\frac{2}{\\pi} \\left( \\ln \\frac{p^2 + h^2}{4 p h} + \\frac{h}{p} \\arctan \\frac{p}{h}
    + \\frac{p}{h} \\arctan \\frac{h}{p} \\right), \\\\
\\lambda &= \\frac{1}{\\pi} \\left( \\psi(1 - \\beta / 2\\pi) + \\gamma_\\mathrm{E} + 2 \\ln 2 \\right).
\\end{aligned}
```

``\\gamma`` is Carter's coefficient of the slot of the half width ``w`` between two backs. ``\\kappa``
is the term of the right angle between a side and the back. ``\\lambda`` is the term of the angle
``\\beta`` of the core at the axis, with the digamma function ``\\psi`` and Euler's constant
``\\gamma_\\mathrm{E}``. For ``r' = r``, the terms ``L a`` and ``\\theta b`` of the sum alone are the parallel plates and
the share of the coaxial cylinder of [Dickinson1997](@cite), who give them for three cores in one dielectric.

# Field at the bore

The potential on the bore follows that of the backs under it. With the potential ``v_k`` of each core
and ``H_k = \\ln(c / r_k)``, the charge at the bore at the order ``n`` and its potential ``u_n`` satisfy

```math
D_n = \\sum_k g_{nk} \\sigma_{nk} v_k - e_n u_n, \\qquad
g_{nk} = \\frac{n \\varepsilon_{b, k}}{\\sinh n H_k}, \\qquad
e_n = \\sum_k \\frac{\\alpha_k^- + \\alpha_k^+}{2 \\pi}\\, n \\varepsilon_{b, k} \\coth n H_k,
```

where ``\\alpha_k^\\pm`` are the angles ``\\alpha`` on the two sides, and ``\\sigma_{nk}`` is the Fourier
coefficient of the potential that the back ``k`` has for ``v_k = 1``. It is 1 over the angle of the charge
``C_\\mathrm{same}`` and 0 beyond it, and changes linearly over the half angle ``4 p / \\pi r`` at each end.
The charge of two backs at opposite potentials beside a narrow gap is then that of ``\\kappa``.

All permittivities are relative to that of the filler. The cores reflect a field by ``R_n``. The layers around the
filler reflect it by ``R_{\\mathrm{in}, n}`` ([`across`](@ref)). The field ``S`` that leaves the cores for a unit potential of each
and their capacitances ``C'`` are

```math
R_n = \\frac{n - e_n}{n + e_n}, \\qquad
S_{nk} = \\frac{g_{nk} \\sigma_{nk}}{(n + e_n)(1 - R_n R_{\\mathrm{in}, n})}, \\qquad
C'_{kl} = C_{kl} - \\pi \\sum_n (1 + R_{\\mathrm{in}, n})\\, g_{nk} \\sigma_{nk} S_{nl}.
```

The potential coefficients are ``2 \\pi z\\, C'^{-1}``, with the constant ``z`` of the filler. Inside the electrode of a
core, those of its layers are added.

# Arguments

- `M`: matrix of the conductors of the cable \\[m/F\\].
- `sectors`: geometry of the cores.
- `y`: field that leaves the cores at the bore, the `charges` of `charge`.
- `charge`: `BoundaryCharge` of the cable. The method writes what the cores show at the bore into its `R` and `S`.
- `formulas`: the shunt formula.
- `cable`: data of the cable.
- `z`, `around`: constants of the filler and of the medium around the cable at the order 1.
- `state`: computation at the frequency.

# Notes

The field at a corner is that in one uniform medium. The direct charge between two cores that are
not neighbors is left out.
"""
function evaluate!(M::AbstractMatrix, sectors::Sectors{T}, y::Matrix, charge,
        formulas::Tuple{Shunt.Formula}, cable::CableData, z::Complex, around::Complex,
        state) where {T <: Real}
    (; columns, electrode, next, t, r, H, p, α, slot, plate, corner, edge, σ) = sectors
    (; matrix, pivots) = state.buffers.filler
    shunt, = formulas
    U, P = size(σ)
    A, V = view(matrix, 1:P, 1:P), view(matrix, 1:P, (P + 1):2P)
    S, e = view(matrix, P .+ (1:U), 1:P), view(matrix, P .+ (1:U), P + 1)
    # The layers beside a side, in excess of the filler, and the permittivity of a back.
    side, ε = view(matrix, P + U + 1, 1:P), view(matrix, P + U + 2, 1:P)
    for (k, core) in enumerate(cable.members)
        (; tubes) = core
        assemble!(view(M, columns[k], columns[k]), formulas, core, 1:electrode[k], state)
        side[k], back, inner = zero(z), zero(z), r[k]
        for (tₗ, layer) in zip(t[k], view(tubes, (electrode[k] + 1):length(tubes)))
            excess = shunt(1, medium(state, layer.material)...) / z - 1
            side[k] += tₗ * excess
            back += log1p(tₗ / inner) * excess
            inner += tₗ
        end
        ε[k] = H[k] / (H[k] + back)
    end
    fill!(A, zero(z))
    for (k, j) in enumerate(next), (i, a, b) in ((2, k, j), (1, j, k))
        # The core `a` on the side of its gap to the core `b`.
        ε_a = p[i, a] / (p[i, a] + (side[a] + side[b]) / 2)
        same = ε[a] * (α[i, a] / H[a] - slot[i, a])
        mutual = (ε_a * plate[i, a] + sqrt(ε_a) * sqrt(ε[a]) * corner[i, a] -
                  ε[a] * (edge[i, a] - slot[i, a])) / 4
        A[a, a] += same + mutual
        A[b, b] += mutual
        A[a, b] -= mutual
        A[b, a] -= mutual
    end
    # The charge at the bore for a unit potential of each back, and that for a unit potential of the bore.
    fill!(e, zero(z))
    for k in 1:P, n in 1:(U ÷ 2)

        g, b = n * ε[k] / sinh(n * H[k]), n * ε[k] * coth(n * H[k])
        for l in (2n - 1, 2n)
            S[l, k] = g * σ[l, k]
            e[l] += (α[1, k] + α[2, k]) / 2T(π) * b
        end
    end
    conductors, entering = 1:last(last(columns)), (last(last(columns)) + 1):size(y, 2)
    layers = length(cable.tubes):-1:2
    fill!(y, zero(z))
    for n in 1:(U ÷ 2)
        returned, _ = across(n, formulas, cable, layers, z, around, false, state)
        for l in (2n - 1, 2n)
            reflected = (n - e[l]) / (n + e[l])
            both = 1 - reflected * returned
            for j in 1:P, k in 1:P

                A[j, k] -= T(π) * (1 + returned) / ((n + e[l]) * both) * S[l, j] * S[l, k]
            end
            @views S[l, :] ./= (n + e[l]) * both
            l <= length(entering) && (y[l, entering[l]] = reflected / both)
        end
    end
    fill!(V, zero(z))
    for k in 1:P
        V[k, k] = 2T(π) * z
    end
    ldiv!(factorize!(A, pivots), V)
    for k in 1:P, j in 1:P

        @views M[columns[j], columns[k]] .+= V[j, k]
        for l in 1:U
            @views y[l, columns[k]] .+= S[l, j] * V[j, k]
        end
    end
    # By reciprocity, the cores receive a field that enters as they send theirs.
    for (m, column) in enumerate(entering), k in 1:P, l in 1:U
        y[l, column] += y[l, first(columns[k])] * S[m, k] * ((m + 1) ÷ 2) / z
    end
    inside = eachindex(entering)
    @views charge.S[:, conductors] .= y[inside, conductors]
    @views charge.R .= y[inside, entering]
    return M
end
