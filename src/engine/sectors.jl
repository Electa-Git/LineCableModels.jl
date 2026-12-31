"""
    gaps(filler, cable)

Return the flat sides of the sectors in the `filler` of a `cable` and the gaps between them, or `nothing` where the closed
form for their charge is not valid.

It is valid where each member is one core without a bore, all its outlines from the electrode outward are sectors, and
each flat side has that of a neighbor beside it, within 30° of parallel. The closed form takes the field between two sides
as that between two planes. The inner ends of the two sides are level, within a quarter of the gap between them. A core of 45° beside cores of
105° ends farther from the axis, where these two have a field between them, and its capacitance would be 7 to 25 % too large. Each electrode lies apart from the bore and from those of its neighbors, because the
capacitance between metals in contact has no limit. The sides have no rounded corners.

No layer around an electrode has a higher permittivity than the filler. The layers are in series with each side and each back as a whole.
With the higher permittivity, the field at the corners starts from the outline of the insulation, and the capacitances of cores in PVC with air
between them would be 8 % too large.

# Returns

- `next`: number of the counterclockwise neighbor of each sector.
- `ℓ`, `rims`, `p`: length of each side, its outer end from the axis of the bore, and its distance to the middle of its
  gap \\[m\\]. The first row of `rims` and `p` is that of the clockwise side.
- `gap`: direction of the gap after each sector.
- `back`: largest distance of a sector to the axis of the bore \\[m\\].
"""
function gaps(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}},
        cable::CableData{T}) where {T <: Real}
    all(cable.members) do core
        isempty(core.members) &&
            iszero(nominal(displacement(core, first(cable.tubes).material))) &&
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
    rims = Complex{T}[tip[k] + ℓ[k] * side[i, k] for i in 1:2, k in 1:P]
    # The direction of the gap after each sector, and the distance of each side to the middle of its gap.
    gap, p = zeros(Complex{T}, P), zeros(T, 2, P)
    for (k, j) in enumerate(next)
        gap[k] = side[2, k] + side[1, j]
        p[2, k] = p[1, j] = imag((tip[j] - tip[k] + rims[1, j] - rims[2, k]) / gap[k]) *
                            abs(gap[k]) / 4
    end
    valid = nominal(c - back) > tolerance(c) && all(enumerate(next)) do (k, j)
        abs(angle(nominal(side[1, j] / side[2, k]))) <= π / 6 &&
        nominal(p[2, k]) > tolerance(c) &&
        abs(nominal(real((tip[j] - tip[k]) / gap[k]) * abs(gap[k]))) <= nominal(p[2, k]) / 2
    end
    return valid ? (; next, ℓ, rims, gap, p, back) : nothing
end

"""
$(TYPEDSIGNATURES)

Return the charges of sector cores that lie side by side around the axis of a round filler, by a closed form. Any other
sectors have the general method.

# Parts of a sector

The charge of a core lies on its electrode, the outline of its outermost metal or semicon. Its parts are the two flat
sides, each along the side of a neighbor, and the back. With the bore at zero potential, the closed form gives the partial
capacitances between the parts, for a unit permittivity:

| From | To | Capacitance |
|---|---|---|
| a side | the side beside it | ``(L / p + \\lambda) / 4`` |
| a side | the back beside it | ``\\kappa(p, h) / 8`` |
| a side | a side of a core that is no neighbor | ``g / 4`` |
| the back | the bore | ``\\alpha / H - \\gamma(w / h) / 2``, on each side of the core |
| the back | the back beside it | ``-\\left( (\\alpha - \\theta) / \\ln(c / r') - \\gamma(w / h) / 2 \\right) / 4`` |

The back has the mean radius ``r`` and extends over the angle ``\\theta``, and ``H = \\ln(c / r)`` with the radius ``c`` of the
bore. The middle of the gap lies at the angle ``\\alpha``, and at the distance ``p`` from the side of the length ``L``. The end of the
back lies at the distance ``r'`` from the axis and at ``h = r' \\ln(c / r')`` from the bore. The other terms are those of the field at the ends of the
gaps, by conformal mapping:

```math
\\begin{aligned}
\\gamma(x) &= \\frac{4}{\\pi} \\left( x \\arctan x - \\tfrac{1}{2} \\ln(1 + x^2) \\right), \\\\
\\kappa(p, h) &= \\frac{2}{\\pi} \\left( \\ln \\frac{p^2 + h^2}{4 p h} + \\frac{h}{p} \\arctan \\frac{p}{h}
    + \\frac{p}{h} \\arctan \\frac{h}{p} \\right), \\\\
\\lambda &= \\frac{1}{\\pi} \\left( \\psi(1 - \\beta / 2\\pi) + \\gamma_\\mathrm{E} + 2 \\ln 2 \\right), \\\\
g &= \\frac{1}{\\pi} \\ln \\left| \\frac{(q_1 - q_1')(q_2 - q_2')}{(q_1 - q_2')(q_2 - q_1')} \\right|.
\\end{aligned}
```

``\\gamma`` is Carter's coefficient of the slot of the half width ``w`` between two backs. ``\\kappa`` is the term of the right
angle between a side and the back. ``\\lambda`` is the term of the angle ``\\beta`` of the core at the axis, with the digamma
function ``\\psi`` and Euler's constant ``\\gamma_\\mathrm{E}``. ``g`` is the capacitance between two arcs of a circle, for the field that crosses the
middle of the cable. The arc of a core extends between the directions ``q_1`` and ``q_2`` of the gaps on its two sides, and that of the other core
between ``q_1'`` and ``q_2'``. For ``r' = r``, the terms ``L / p`` and ``\\theta / H`` alone are the parallel
plates and the share of the coaxial cylinder of [Dickinson1997](@cite), who give them for three cores in one dielectric.

# Field at the bore

With the capacitances ``\\mathbf C``, the Green's function between the parts is ``\\boldsymbol\\Lambda = 2 \\pi \\mathbf C^{-1}``. The potential ``u_n`` that the
layers around the filler leave on the bore at the order ``n`` and the charge ``D_n`` there satisfy

```math
D_n = \\sum_k \\frac{n\\, \\sigma_{nk}}{\\sinh n H_k} v_k - e_n u_n, \\qquad
e_n = \\sum_k \\frac{\\alpha_k^- + \\alpha_k^+}{2 \\pi}\\, n \\coth n H_k,
```

where ``v_k`` is the potential of the back ``k`` and ``\\sigma_{nk}`` the Fourier coefficient of the potential that this back has for ``v_k = 1``. It is 1 over the
angle of the charge of the back at one potential of all cores and 0 beyond it, and changes linearly over the half angle
``4 p / \\pi r`` at each end. The Green's function from the parts to the orders of the bore, and between these, is

```math
\\boldsymbol\\Lambda_b = \\mathbf s \\boldsymbol\\Lambda, \\qquad
\\boldsymbol\\Lambda_{bb} = \\frac{n - e_n}{2 n^2} + \\mathbf s \\boldsymbol\\Lambda_b^\\mathsf{T}, \\qquad
s_{nk} = \\frac{\\sigma_{nk}}{2 \\sinh n H_k} .
```

# Notes

The layers around an electrode have the thickness ``t`` and are in series with each part. A side has the length ``L + \\lambda p``. The back has the
radius ``r + t / 2`` and the angle over which it has its capacitance to the bore.
"""
function BoundaryCharge(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}},
        cable::CableData{T}, order, N::Int) where {T <: Real}
    sides = gaps(filler, cable)
    sides === nothing && return invoke(
        BoundaryCharge, Tuple{PerforatedShape{T}, CableData{T}, Any, Int}, filler, cable, order, N)
    (; next, ℓ, rims, gap, p) = sides
    (; members) = cable
    # A screen around the filler is at one potential, and the bore has no orders. Elsewhere their number depends on the filler
    # alone, because a cable in a duct has the same capacitances as a member of the duct and as its innermost layers.
    images = min(LAST_ORDER, ceil(Int, orders(nominal(filler.outer.r), nominal(sides.back), 1.0)))
    Nb = screened(BoundaryCharge, cable) ? 0 : max(N, order === () ? images : order)
    metals, c, P = filler.holes, filler.outer.r, length(members)
    φ = T[metal.at.φ for metal in metals]
    z = Complex{T}[metal.at(0) - filler.outer.at(0) for metal in metals]
    α = zeros(T, 2, P)
    for (k, j) in enumerate(next)
        middle = rims[2, k] + rims[1, j]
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
    r = T[(abs(rims[1, k]) + 4abs(z[k] + metals[k].ro * cis(φ[k])) + abs(rims[2, k])) / 6
          for k in 1:P]
    H = T[log(c / rₖ) for rₖ in r]
    # The backs are the first P sources, and then come the two sides of each core.
    side(i, k) = P + 2(k - 1) + i
    C, s, e, plate = zeros(T, 3P, 3P), zeros(T, 2Nb, 3P), zeros(T, 2Nb), zeros(T, 2, P)
    join!(a, b, x) = (C[a, a] += x; C[b, b] += x; C[a, b] -= x; C[b, a] -= x)
    for (k, j) in enumerate(next), (i, a, b) in ((2, k, j), (1, j, k))
        # The core `a` on the side of its gap to the core `b`.
        back = setback(a, T(π) / 2)
        L = ℓ[a] - back - setback(a, T(π) - metals[a].span)
        r′ = abs(rims[i, a])
        h = r′ * log(c / r′)
        θ = (2i - 3) * angle(rims[i, a] * cis(-φ[a])) - back / r′
        x = (p[i, a] + back) / h
        slot = 2 / T(π) * (x * atan(x) - log1p(x^2) / 2)
        x = p[i, a] / h
        corner = 2 / T(π) * (log((x^2 + 1) / 4x) + atan(x) / x + x * atan(inv(x)))
        plate[i, a] = L + λ[a] * p[i, a]
        C[a, a] += α[i, a] / H[a] - slot
        join!(side(i, a), side(3 - i, b), plate[i, a] / 4p[i, a])
        join!(side(i, a), b, corner / 8)
        join!(a, side(3 - i, b), corner / 8)
        join!(a, b, -((α[i, a] - θ) / log(c / r′) - slot) / 4)
        # The angle of the charge at one potential, and the orders of the back at the bore.
        charge = α[i, a] - H[a] * slot
        for n in 1:Nb
            x = 4 / T(π) * p[i, a] / r[a]
            σ = (2i - 3) * cis(n * (φ[a] + (2i - 3) * charge)) * sin(n * x) / x /
                (im * T(π) * n^2)
            s[(2n - 1):(2n), a] .+= n / sinh(n * H[a]) .* reim(σ)
            e[(2n - 1):(2n)] .+= α[i, a] / 2T(π) * n * coth(n * H[a])
        end
    end
    # The field between two cores that are not neighbors crosses the middle, between the gaps on both sides of each.
    q = gap ./ abs.(gap)
    for (i, k) in enumerate(next), (j, l) in enumerate(next)

        (k >= l || k == j || i == l) && continue
        g = log(abs((q[i] - q[j]) * (q[k] - q[l]) / ((q[i] - q[l]) * (q[k] - q[j])))) / T(π)
        for a in 1:2, b in 1:2

            join!(side(a, k), side(b, l), g / 4)
        end
    end
    n = T[(l + 1) ÷ 2 for l in 1:2Nb]
    s ./= 2n
    parts, bore = 1:3P, (3P + 1):(3P + 2Nb)
    matrix = zeros(T, 3P + 2Nb, 3P + 2Nb)
    matrix[parts, parts] = 2T(π) * inv(C)
    matrix[bore, parts] = s * matrix[parts, parts]
    matrix[parts, bore] = transpose(matrix[bore, parts])
    matrix[bore, bore] = s * matrix[parts, bore] + Diagonal((n .- e) ./ 2n .^ 2)
    rows = UnitRange{Int}[(2k - 1):2k for k in 1:P]
    push!(rows, (2P + 1):(2P + 2Nb))
    sources = BoundaryCharge{T}[]
    for (k, core) in enumerate(members)
        # The angle of the back is that of its charge to the bore, at the middle of the layers around the electrode.
        t = r_ex(last(core.tubes).shape) -
            r_ex(core.tubes[electrode(BoundaryCharge, core)].shape)
        lengths = [H[k] * sum(view(C, k, parts)) * (r[k] + t / 2), plate[1, k], plate[2, k]]
        push!(sources,
            BoundaryCharge(BoundaryCharge(core, order), matrix,
                [k, side(1, k), side(2, k)], lengths, core,
                first(cable.tubes).material))
    end
    return BoundaryCharge(matrix, rows, sources, cable, N)
end
