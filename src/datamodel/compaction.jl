# Compaction: the round wires of a strand pressed into a container. `pack` presses them by
# the layout `PowerDiagram`. This file has the layout and the rule that presses.

"""
$(TYPEDEF)

Lay out the pressed wires of a strand as the cells of a power diagram of their places in the
round strand. The area of each wire is preserved, and its outline extends into its share of
the voids of the round strand. A wire is flat beside another wire or a straight side of the
container, and round elsewhere. The rule is that of `compact`.
"""
struct PowerDiagram
    PowerDiagram() = new()
end

"""
$(TYPEDSIGNATURES)

Press the round `wires` of a strand into `container` by the power diagram of their packing,
and return them, each with a [`PackedShape`](@ref): its pressed outline and the round wire
at the centroid of that outline. The area of each wire is preserved, with its material, its
overlength and its turns. The wires have the number type to which the
container and the wires promote.

# Errors

- Throws `DomainError` when the wires have the area of the container within the tolerance,
  or more. The error message contains both areas and the radii that fit.
- Throws `DomainError` with the tags of the wires when the method does not find the pressed
  outlines.
- Throws `ArgumentError` for wires that are not round, and for a container with a bore.
"""
function pack(::PowerDiagram,
        container::Union{
            Circular, SectorShaped, Elliptic, Rectangular, Polygonal, ArcPolygon},
        wires::AbstractVector{<:CablePart{<:Real, <:Circular}})
    T = mapreduce(eltype, promote_type, wires; init = eltype(container))
    outline = Contour(map(Base.Fix1(convert, T), container))
    wires = [map(Base.Fix1(convert, T), wire) for wire in wires]
    discs = [wire.shape for wire in wires]
    tags = unique(wire.tag for wire in wires)
    Ω, metal = area(outline), sum(area, discs)
    nominal(1 - metal / Ω) > tolerance(one(T)) || throw(DomainError(metal,
        "the $(length(wires)) wires $tags have the area $metal m², and " *
        "their container has $Ω m². Pressed wires keep their area. They fit with radii " *
        "below $(sqrt(Ω / metal)) times theirs, or in a container of more area than theirs"))
    try
        pressed = compact(PowerDiagram(), outline, discs)
        axis = centroid(outline)
        return [CablePart{T}(wire.tag,
                    PackedShape{T}(shape.outer,
                        Circular(wire.shape.r, Placement(centroid(shape)::Complex{T}))),
                    wire.material, wire.ℓ, [axis => N for (_, N) in wire.helices])
                for (wire, shape) in zip(wires, pressed)]
    catch failure
        failure isa DomainError || rethrow()
        throw(DomainError(tags, "the wires $tags take no pressed outlines in their container"))
    end
end

function pack(::PowerDiagram, container::AbstractShape, wires::AbstractVector{<:CablePart})
    throw(ArgumentError(
        "a compaction presses round wires into a circle, a sector, an ellipse, a rectangle, " *
        "a polygon or an arc polygon; it has $(length(wires)) regions of the types " *
        "$(unique(nameof(typeof(wire.shape)) for wire in wires)) in a container of the " *
        "type $(nameof(typeof(container)))"))
end

"""
$(TYPEDSIGNATURES)

Return the outlines of the round `wires` of a strand pressed into the region that `outline`
bounds, each of the area of its wire.

The method divides the region into one cell for each wire. The cells are those of the
`power_diagram` of the places ``y_i`` of the wires in the round strand, with weights
``w_i``. With the weights, cell ``i`` has the area

```math
T_i = a_i + (Ω - \\textstyle\\sum_j a_j)\\,\\frac{c_i - a_i}{π R^2 - \\sum_j a_j}.
```

Here ``a_i`` is the area of wire ``i`` and ``Ω`` the area of the region. ``R`` is the radius
of the circle about the center around the round strand. ``c_i`` is the area of the cell of
wire ``i`` in that circle, at the weights ``r_i^2`` of its radius. Each wire so has its area
and its share of the voids of the round strand. In that circle the cells are those of the
round strand.

Newton's method finds the weights. The derivative of the area of cell ``i`` by the weight
of site ``j`` is ``-f_{ij}/(2\\lvert y_i-y_j\\rvert)``, with ``f_{ij}`` the length of the face
of the two cells. The first weights are those of the round strand at the area of the
region, about its centroid. A wire can have no cell at these weights. The first weights
are then those of the strand at the size that lies within the region about its centroid.
There each wire lies in its own cell.

The method scales a step by the part ``α``, the first of 1, 1/2, 1/4, … that meets two
conditions. The least area of a cell is above 0.3 of the smaller of two areas: the least
before the step and the least ``T_i``. The largest relative distance of an area from its
``T_i`` falls to ``1-α/2`` of its value or below. The method stops when each area lies
within ``√eps`` of its ``T_i``.

The method then presses each wire into its cell. Its initial position is its place ``y_i``
where that place lies in the cell, and the centroid of the cell elsewhere. A wire that is
round in its cell is so the wire of the round strand. In a circle of little less than the
radius ``R``, the pressed wires lie near those of the round strand.

# Errors

- Throws `DomainError` when the centroid of the region lies outside it and a wire has no
  first cell.
- Throws `DomainError` when the areas of the cells are not attained.
"""
function compact(::PowerDiagram, outline::Contour{T}, wires::Vector{Circular{T}}) where {T}
    Ω = area(outline)
    metal = [area(wire) for wire in wires]
    radii = [wire.r for wire in wires]
    R = maximum(far, wires)
    sites = [wire.at(0) for wire in wires]
    strand = power_diagram(Contour(Circular(R)), sites, radii .^ 2)
    areas = metal .+
            (Ω - sum(metal)) .* ([area(cell) for cell in strand] .- metal) ./
            (π * R^2 - sum(metal))
    # The cells that the weights give depend on the form of the round strand alone. The
    # sites take the area and the place of the region.
    o = centroid(outline)
    s = sqrt(Ω / (π * R^2))
    y = o .+ s .* sites
    w = (s .* radii) .^ 2
    cells = power_diagram(outline, y, w)
    if any(cell -> isempty(cell.paths), cells)
        o in outline || throw(DomainError(o,
            "the centroid of the container lies outside it, and a wire has no first cell"))
        # The strand within the region about its centroid, at the part `k` of its size.
        # Sites at `o + k (y - o)` with the weights `(k s r)^2` have the cells of the sites
        # `y` with the weights below.
        k = minimum(curve -> distance(curve, o), first(outline.paths)) /
            (s * R)
        w = [abs2(site) -
             (abs2(o + k * (site - o)) - (k * s * r)^2) / k
             for (site, r) in zip(y, radii)]
        cells = power_diagram(outline, y, w)
    end
    A = [isempty(cell.paths) ? zero(Ω) : area(cell) for cell in cells]
    while maximum(abs, nominal.((areas .- A) ./ areas)) > tolerance(one(T))
        J = zeros(T, length(y), length(y))
        for i in eachindex(y), path in cells[i].paths,
            face in path,
            j in eachindex(y)
            j == i && continue
            n = y[j] - y[i]
            d = abs(n)
            c = (abs2(y[j]) - abs2(y[i]) - w[j] + w[i]) / 2d
            all(
                t -> abs(nominal(real(conj(n) * face(t)) / d - c)) <=
                     tolerance(R),
                (0, 1 / 2, 1)) || continue
            J[i, i] += perimeter(face) / 2d
            J[i, j] -= perimeter(face) / 2d
        end
        # A constant added to every weight leaves the cells. The first weight keeps its
        # value.
        δ = [zero(Ω); J[2:end, 2:end] \ (areas .- A)[2:end]]
        spread = maximum(abs, nominal.((areas .- A) ./ areas))
        α = 1.0
        while true
            trial = power_diagram(outline, y, w .+ α .* δ)
            B = [isempty(cell.paths) ? zero(Ω) : area(cell) for cell in trial]
            if nominal(minimum(B)) > 0.3 * nominal(min(minimum(A), minimum(areas))) &&
               maximum(abs, nominal.((areas .- B) ./ areas)) <= (1 - α / 2) * spread
                cells, A, w = trial, B, w .+ α .* δ
                break
            end
            α /= 2
            α > eps() || throw(DomainError(spread,
                "the cells of the wires do not reach their areas"))
        end
    end
    # A wire starts at its place in the round strand where that place lies in its cell, and
    # at the centroid of its cell elsewhere.
    return [compact(cell, Circular(r, Placement(site in cell ? site : centroid(cell))))
            for (cell, site, r) in zip(cells, y, radii)]
end

"""
$(TYPEDSIGNATURES)

Press the round `wire` into the region that `cell` bounds, from the place where it lies,
and return its outline. A cell of no more area than the wire is the outline.

The outline is the cell cut by the circle of radius ``ρ`` about a point ``c``. The cut has
the area ``a`` of the wire and its centroid at ``c``. It is flat along the cell and round
elsewhere. Newton's method finds ``c`` and ``ρ`` from the center and the radius of
the wire. Let ``S`` be the area of the cut and ``m = ∫(x-c)\\,dS`` its first moment about
``c``. The arcs of the circle in the outline of the cut span the angles ``θ``, with
``n = (\\cos θ, \\sin θ)``. Then

```math
\\frac{∂S}{∂ρ} = ρ∫dθ = ρΘ,\\qquad \\frac{∂S}{∂c} = ρ∫n\\,dθ = ρN,\\qquad
\\frac{∂m}{∂ρ} = ρ^2 N,\\qquad \\frac{∂m}{∂c} = ρ^2∫n n^T dθ - S I = ρ^2 Q - S I.
```

In each step, the method solves ``H\\,δc = m - ρN(S-a)/Θ`` with
``H = S I - ρ^2(Q - N N^T/Θ)``, and then ``δρ = -((S-a)/ρ + N·δc)/Θ``. ``H`` vanishes for a
circle that lies whole in the cell, and the method adds ``√eps\\,S`` to its diagonal. In a
step, ``c`` and ``ρ`` change by ``ρ`` at most. Where the centroid lies within its tolerance
of ``c``, ``c`` is not changed in the step, and the area is restored by the radius alone.

The method measures the distance of the centroid from ``c`` over the tolerance of the
radius, and the distance of ``S`` from ``a`` over ``√eps\\,a``. It scales a step by the part
``α``, the first of 1, 1/2, 1/4, …. At that part the larger of the two falls to ``1-α/2`` of
its value. It stops when both are at most one.

# Errors

- Throws `DomainError` when the area of the wire is not attained about its centroid.
"""
function compact(cell::Contour{T}, wire::Circular{T}) where {T}
    a = area(wire)
    nominal(area(cell)) <= nominal(a) && return ArcPolygon(only(cell.paths))
    c, ρ = wire.at(0), wire.r
    δc, δρ = zero(Complex{T}), zero(T)
    α, rest = 1.0, Inf
    while true
        p, r = c + α * δc, ρ + α * δρ
        circle = Contour([Curve{T}[Arc(Placement(p), r, 2T(π))]])
        trial = cell ∩ circle
        Θ, N, M = zero(T), zero(Complex{T}), zero(Complex{T})
        for (s, t, place) in clip(only(only(circle.paths)), cell,
            tolerance(max(far(cell), far(circle))))
            place === :inside || continue
            α₁, α₂ = 2T(π) * s, 2T(π) * t
            Θ += α₂ - α₁
            N -= im * (cis(α₂) - cis(α₁))
            M -= im * (cis(2α₂) - cis(2α₁)) / 2
        end
        # A circle around the whole cell, or beside it, has no arc in the cut.
        if nominal(Θ) > 0
            S = area(trial)
            m = S * (centroid(trial) - p)
            ratio = max(nominal(abs(m) / S) / tolerance(nominal(wire.r)),
                abs(nominal(S - a)) / (tolerance(1.0) * nominal(a)))
            if ratio <= (1 - α / 2) * rest
                ratio <= 1 && return ArcPolygon(only(trial.paths))
                c, ρ, rest = p, r, ratio
                # The matrix of the centroid is h I + g (x ↦ conj(x)) on complex numbers.
                h = S * (1 + tolerance(1.0)) - ρ^2 * (Θ - abs2(N) / Θ) / 2
                g = -ρ^2 * (M - N^2 / Θ) / 2
                v = m - ρ * (S - a) / Θ * N
                δc = nominal(abs(m) / S) <= tolerance(nominal(wire.r)) ? zero(v) :
                     (h * v - g * conj(v)) / (h^2 - abs2(g))
                δρ = -((S - a) / ρ + real(conj(N) * δc)) / Θ
                α = min(1.0, nominal(ρ) / nominal(max(abs(δc), abs(δρ))))
                continue
            end
        end
        α /= 2
        α > eps() || throw(DomainError(rest,
            "a wire does not reach its area about its centroid in its cell"))
    end
end
