"""
$(TYPEDEF)

Hold the equivalent of a cable design that [`flatten`](@ref) computes. A terminal of the
design gives one conductor, an equivalent tube. The material of the tube reproduces the
resistance and the geometric mean radius of the conductive regions of the terminal. The
dielectric layers between a conductor and the next one are the layers of its interval. The
conductors lie in concentric assemblies, and each assembly has its axis. The interior of an
assembly with an enclosure contains the assemblies of its members.

The blueprint contains radii, materials and the permeability of each interval. It contains
no `Lay`, `Repeat`, `Offset` or `Packing` of the design.

$(TYPEDFIELDS)
"""
struct CableBlueprint{T <: Real, L <: AbstractVector{<:Material{T}}}
    "Name of the cable."
    id::String
    "Inner radius of the tube of each conductor \\[m\\]."
    r_in::Vector{T}
    "Outer radius of the tube of each conductor \\[m\\]."
    r_ex::Vector{T}
    "Material of the tube of each conductor."
    material::Vector{Material{T, :conductor}}
    """
    Relative permeability of the dielectric interval of each conductor, corrected for the
    helical path of its current \\[dimensionless\\].
    """
    mu_r_ins::Vector{T}
    "Range of the dielectric layers in the interval of each conductor."
    dielectric_ranges::Vector{UnitRange{Int}}
    "Inner radius of each dielectric layer \\[m\\]."
    dielectric_r_in::Vector{T}
    "Outer radius of each dielectric layer \\[m\\]."
    dielectric_r_ex::Vector{T}
    "Material of each dielectric layer."
    dielectric_material::L
    "Range of the conductors of each concentric assembly, the cable first."
    assemblies::Vector{UnitRange{Int}}
    "Assemblies in the interior of each assembly."
    members::Vector{Vector{Int}}
    "Axis of each assembly in the frame of the cable \\[m\\]."
    positions::Vector{Tuple{T, T}}
    "Range of the interior layers of each assembly, from its filler around its members."
    interior_ranges::Vector{UnitRange{Int}}
    function CableBlueprint(id::String, r_in::Vector{T}, r_ex::Vector{T},
            material::Vector{Material{T, :conductor}}, mu_r_ins::Vector{T},
            dielectric_ranges::Vector{UnitRange{Int}}, dielectric_r_in::Vector{T},
            dielectric_r_ex::Vector{T}, dielectric_material::L,
            assemblies::Vector{UnitRange{Int}}, members::Vector{Vector{Int}},
            positions::Vector{Tuple{T, T}}, interior_ranges::Vector{UnitRange{Int}}
    ) where {T <: Real, L <: AbstractVector{<:Material{T}}}
        return new{T, L}(id, r_in, r_ex, material, mu_r_ins, dielectric_ranges,
            dielectric_r_in, dielectric_r_ex, dielectric_material, assemblies, members,
            positions, interior_ranges)
    end
end

# A blueprint equals another when their fields are equal, and equal blueprints have one hash.
function Base.:(==)(a::CableBlueprint, b::CableBlueprint)
    return all(field -> getfield(a, field) == getfield(b, field),
        fieldnames(CableBlueprint))
end
function Base.hash(blueprint::CableBlueprint, h::UInt)
    return foldl((seed, field) -> hash(getfield(blueprint, field), seed),
        fieldnames(CableBlueprint); init = hash(:CableBlueprint, h))
end

"""
$(TYPEDSIGNATURES)

Reduce a cable design to its [`CableBlueprint`](@ref). The stack of the design is one
assembly of conductors about one axis, and the cable lies about its origin. A member of an
assembly or of a repeat lies about the centroid of its first conductor. A member without a
conductor lies at its placement, and it gives its members and its regions to the assembly
around it. The copies of a laid repeat follow its helix at the distance of their axes from
its center. The overlength of the helix multiplies the resistivity of their conductors.

Each terminal becomes one region, as [`flatten`](@ref) of a stack gives it. A terminal over
a circle or an annulus is its tube. Any other terminal takes Ametani's cylinder of the area
``S`` and the perimeter ``l`` of its region:

```math
r_e = \\frac{l}{2\\pi}, \\qquad r_i = \\sqrt{r_e^2 - \\frac{S}{\\pi}}.
```

An inner radius within `tolerance(r_e)` of zero, decided on `nominal`, is zero. The
cylinder keeps the resistance of the region. Its relative permeability gives it the
geometric mean radius ``g`` of the region, with ``S_0`` its own section:

```math
\\mu = \\frac{\\log r_e - \\log g}{\\log r_e - \\log \\operatorname{gmd}(S_0, S_0)}.
```

The dielectric regions after a terminal in its stack are the layers of its interval. A
region that an offset declares around another outline than a circle is the annulus of
its thickness outside the layer before it. A tube that such an offset declares around
a filler other than a circle is the first conductor of its stack. It takes Ametani's
cylinder of its own cross-section. The interval of a tube reaches from ``r_e``
to ``r_d``, and its layer ``k`` of relative permeability ``\\mu_k`` reaches from ``a_k``
to ``b_k``. The current of a laid conductor makes ``N`` turns per unit length, which the
helix of its lay gives at the outer radius of its tube. The interval has

```math
\\mu_{ins} = \\frac{\\sum_k \\mu_k \\log(b_k / a_k)}{\\log(r_d / r_e)}
    \\left[1 + \\frac{2 \\pi^2 N^2 (r_d^2 - r_e^2)}{\\log(r_d / r_e)}\\right],
```

with the last factor evaluated as ``1 + 4 \\pi^2 N^2 r_d r_e \\sinh(u) / u``, where
``u = \\log(r_d / r_e)``, and ``\\sinh(u) / u`` at its limit 1 for ``r_d = r_e``. An
interval without layers has ``\\mu_{ins} = 1``. The permeability of each layer is unchanged.

The interior of an assembly with members begins with its filler. The filler is one
layer of the fill's material, from the axis to the container of the enclosure. A
container that is not round ends at the outer radius of Ametani's cylinder,
``l / 2\\pi`` for its perimeter ``l``.

The regions of the stack inside the enclosure join the filler, and so do the regions of
a member without a conductor. The filler then takes their composite [`Material`](@ref),
each with its fraction of the area. The annuli between the enclosure and the first
conductor of the stack are the other layers of the interior. A region inside the first
conductor of a stack without members lies in no interval.

# Returns

- A [`CableBlueprint`](@ref) in the number type of the design.

# Errors

- Throws the errors of [`flatten`](@ref) of a stack.
"""
function flatten(design::CableDesign{T}) where {T <: Real}
    rows = (r_in = T[], r_ex = T[], material = Material{T, :conductor}[], turns = T[],
        dielectric_ranges = UnitRange{Int}[], dielectric_r_in = T[],
        dielectric_r_ex = T[], dielectric_material = Material{T}[],
        assemblies = UnitRange{Int}[1:0], members = Vector{Int}[Int[]],
        positions = Tuple{T, T}[(zero(T), zero(T))],
        interior_ranges = UnitRange{Int}[1:0],
        fillers = Vector{Pair{Material{T}, T}}[Pair{Material{T}, T}[]])
    foreach(item -> flatten(rows, Placement(0, 0), 1, 1, item), flatten(design.tree).items)
    if isempty(rows.assemblies[1])
        n = length(rows.r_in)
        rows.assemblies[1] = (n + 1):n
    end
    (; r_in, r_ex, dielectric_ranges, dielectric_r_in, dielectric_r_ex) = rows
    dielectric_material = collect(
        Union{map(typeof, rows.dielectric_material)...}, rows.dielectric_material)
    # The multiplicative identity of a number type need not be of that type.
    mu_r_ins = convert(Vector{T},
        map(eachindex(r_ex)) do i
            span = dielectric_ranges[i]
            isempty(span) && return one(T)
            r_d = dielectric_r_ex[last(span)]
            u = log(r_d / r_ex[i])
            μ = dielectric_material[first(span)].mu_r
            return (μ +
                    sum(
                l -> (dielectric_material[l].mu_r - μ) *
                     log(dielectric_r_ex[l] / dielectric_r_in[l]) / u,
                span[2:end]; init = zero(T))) *
                   (1 +
                    4π^2 * rows.turns[i]^2 * r_d * r_ex[i] *
                    (iszero(nominal(u)) ? one(u) : sinh(u) / u))
        end)
    return CableBlueprint(design.id, r_in, r_ex, rows.material, mu_r_ins,
        dielectric_ranges, dielectric_r_in, dielectric_r_ex, dielectric_material,
        rows.assemblies, rows.members, rows.positions, rows.interior_ranges)
end

# The rows of a blueprint come from one walk of the flattened stack of its design. `rows`
# holds them, and each part of the stack adds its own. `a` is the assembly of the part, and
# `owner` the assembly that takes the regions of a member without a conductor.

# A member in the frame `frame` of its cable is an assembly about the centroid of its first
# conductor, and a member of the assembly `host`. A member without a conductor lies at its
# placement. Its members and its regions are those of `host`.
function flatten(rows::NamedTuple, frame::Placement, host::Int,
        stack::Stack)
    T = eltype(rows.r_in)
    l = length(rows.dielectric_r_in)
    push!(rows.assemblies, 1:0)
    push!(rows.members, Int[])
    push!(rows.fillers, Pair{Material{T}, T}[])
    push!(rows.interior_ranges, (l + 1):l)
    a = length(rows.assemblies)
    k = findfirst(item -> item isa Terminal, stack.items)
    if k === nothing
        push!(rows.positions, (frame.x, frame.y))
        foreach(item -> flatten(rows, frame, a, host, item), stack.items)
        n, l = length(rows.r_in), length(rows.dielectric_r_in)
        rows.assemblies[a] = (n + 1):n
        rows.interior_ranges[a] = (l + 1):l
    else
        push!(rows.positions, frame(centroid(boundary(stack.items[k]))))
        foreach(item -> flatten(rows, frame, a, a, item), stack.items)
        push!(rows.members[host], a)
    end
    return rows
end

# The tube of a round conductor is its region. It is the next conductor of the assembly
# `a`, whose interior ends where its first conductor begins.
function flatten(rows::NamedTuple, ::Placement, a::Int, ::Int,
        terminal::Terminal{<:Region{<:Union{Circle, Annulus}}})
    region = terminal.part
    push!(rows.r_in, r_in(region.primitive))
    push!(rows.r_ex, r_ex(region.primitive))
    push!(rows.material, convert(Material{eltype(rows.r_in)}, region.material))
    push!(rows.turns, 0)
    n, l = length(rows.r_in), length(rows.dielectric_r_in)
    push!(rows.dielectric_ranges, (l + 1):l)
    if isempty(rows.assemblies[a])
        isempty(rows.interior_ranges[a]) && (rows.interior_ranges[a] = (l + 1):l)
        rows.assemblies[a] = n:n
    else
        rows.assemblies[a] = first(rows.assemblies[a]):n
    end
    return rows
end

# Any other conductor takes Ametani's cylinder of the area and the perimeter of its
# cross-section `S`.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, terminal::Terminal{<:Region})
    return flatten(rows, frame, a, owner, terminal, terminal.part.primitive)
end
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, terminal::Terminal{<:Region}, S::AbstractShape)
    r_e = perimeter(boundary(S)) / 2π
    r_i = nominal(r_e^2 - area(S) / π) <= tolerance(r_e)^2 ? zero(r_e) :
          sqrt(r_e^2 - area(S) / π)
    return flatten(rows, frame, a, owner, terminal, S,
        iszero(nominal(r_i)) ? Circle(r_e) : Annulus(r_i, r_e))
end

# A part that an offset declares around another outline than a circle begins where the
# layer before it ends. `before` holds the outer radii of what lies before it in its
# assembly. In an assembly with a conductor, they are the layers of its last conductor, or
# its conductors. Before the first conductor, they are the layers of the interior. A part
# around a filler other than a circle has none.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int,
        part::Union{Region{<:Offset},
            Terminal{<:CablePart{<:Region{<:Offset}, <:PerforatedShape}}})
    tubes = rows.assemblies[a]
    span = isempty(tubes) ? rows.interior_ranges[a] : rows.dielectric_ranges[last(tubes)]
    return flatten(rows, frame, a, owner, part,
        isempty(span) ? view(rows.r_ex, tubes) : view(rows.dielectric_r_ex, span))
end

# Such a conductor is the tube of its thickness outside the last of the radii `before`.
# With none before it, it takes Ametani's cylinder of its own cross-section.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, terminal::Terminal{<:CablePart{<:Region{<:Offset}, <:PerforatedShape}},
        before::AbstractVector{<:Real})
    placed = terminal.part
    conductor = Terminal(terminal.name, placed.source)
    isempty(before) &&
        return flatten(rows, frame, a, owner, conductor, placed.shape)
    r = last(before)
    return flatten(rows, frame, a, owner, conductor, placed.shape,
        Annulus(r, r + placed.source.primitive.t))
end

# Such a dielectric layer is the annulus of its thickness outside the last of the radii
# `before`. With none before it, it has no radius to begin at.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, region::Region{<:Offset}, before::AbstractVector{<:Real})
    isempty(before) && throw(ArgumentError(
        "the region :$(region.tag) declares an Offset from the outline of a filler that is not round; " *
        "the coaxial input begins such a layer at the outer radius of a conductor or of a layer around one"))
    r = last(before)
    return flatten(rows, frame, a, owner,
        Region(region.tag, Annulus(r, r + region.primitive.t), region.material))
end

# The tube `tube` stands for a conductor of the cross-section `S`. Its material gives it the
# resistance and the geometric mean radius of `S`.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, terminal::Terminal{<:Region}, S::AbstractShape,
        tube::Union{Circle, Annulus})
    medium = terminal.part.material
    return flatten(rows, frame, a, owner,
        Terminal(terminal.name,
            Region(terminal.part.tag, tube, medium.rho / area(S), gmr(S, medium.mu_r),
                medium.T0, medium.alpha)))
end

# The helix of a laid conductor gives its turns at the outer radius of its tube.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, terminal::Terminal{<:Lay})
    (; helix, part) = terminal.part
    flatten(rows, frame, a, owner, Terminal(terminal.name, part))
    rows.turns[end] = helix.dir / pitch(helix, rows.r_ex[end])
    return rows
end

# A dielectric annulus after a conductor of its stack is a layer of the interval of that
# conductor. Before the first conductor and outside the members of the stack, it is a layer
# of the interior. Before the members, or in a stack without a conductor, it joins the
# filler of the assembly `owner`.
function flatten(rows::NamedTuple, ::Placement, a::Int, owner::Int,
        region::Region{<:Annulus})
    T = eltype(rows.r_in)
    if owner != a || isempty(rows.assemblies[a]) && isempty(rows.members[a])
        push!(rows.fillers[owner],
            convert(Material{T}, region.material) => area(region.primitive))
        return rows
    end
    push!(rows.dielectric_r_in, r_in(region.primitive))
    push!(rows.dielectric_r_ex, r_ex(region.primitive))
    push!(rows.dielectric_material, convert(Material{T}, region.material))
    l = length(rows.dielectric_r_in)
    if isempty(rows.assemblies[a])
        rows.interior_ranges[a] = (isempty(rows.interior_ranges[a]) ? l :
                                   first(rows.interior_ranges[a])):l
    else
        i = last(rows.assemblies[a])
        rows.dielectric_ranges[i] = first(rows.dielectric_ranges[i]):l
    end
    return rows
end

# Any other dielectric region declared by a primitive lies inside the first conductor or the
# members of its stack, and joins the filler.
function flatten(rows::NamedTuple, ::Placement, ::Int, owner::Int,
        region::Region{<:AbstractPrimitive})
    push!(rows.fillers[owner],
        convert(Material{eltype(rows.r_in)}, region.material) => area(region.primitive))
    return rows
end

# The filler of an enclosure ends at the outer radius of the circle that stands for its
# container. A circle or an annulus is its own circle. Any other container takes the outer
# radius of Ametani's cylinder, from its perimeter.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, enclosure::Enclosure{<:CablePart})
    return flatten(rows, frame, a, owner, enclosure,
        enclosure.fill.shape.outer)
end
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, enclosure::Enclosure{<:CablePart}, container::AbstractShape)
    return flatten(rows, frame, a, owner, enclosure,
        Circle(perimeter(boundary(container)) / 2π))
end

# An enclosure gives its members, then its fill. In the stack of an assembly the fill is the
# filler of the interior, from the axis to the circle `container`. The regions that joined
# the filler share its material by their areas. The cross-section of the resolved fill is its
# container without the outlines of its members.
function flatten(rows::NamedTuple, frame::Placement, a::Int,
        owner::Int, enclosure::Enclosure{<:CablePart}, container::Union{Circle, Annulus})
    T = eltype(rows.r_in)
    flatten(rows, frame, a, owner, enclosure.contents)
    fill, media = enclosure.fill, rows.fillers[owner]
    (owner != a || !isempty(media)) &&
        push!(media, convert(Material{T}, fill.source.material) => area(fill.shape))
    owner == a || return rows
    push!(rows.dielectric_r_in, zero(T))
    push!(rows.dielectric_r_ex, r_ex(container))
    push!(rows.dielectric_material,
        isempty(media) ? convert(Material{T}, fill.source.material) :
        Material(first.(media), last.(media) ./ sum(last, media)))
    l = length(rows.dielectric_r_in)
    rows.interior_ranges[a] = l:l
    return rows
end

# Each member of an assembly and each copy of a repeat is a member at its placement.
function flatten(rows::NamedTuple, frame::Placement, ::Int,
        owner::Int, assembly::Assembly)
    foreach(
        member -> flatten(rows, frame * member.first, owner, member.second),
        assembly.members)
    return rows
end
function flatten(rows::NamedTuple, frame::Placement, ::Int,
        owner::Int, repeat::Repeat)
    foreach(at -> flatten(rows, frame * at, owner, repeat.part),
        repeat.pattern)
    return rows
end

# Each copy of a laid repeat is a member at its placement. It follows the helix at the
# distance of its axis from the center of the lay. The overlength of the helix multiplies
# the resistivity of its conductors. The helix lies about another axis than theirs and does
# not turn their current.
function flatten(rows::NamedTuple, frame::Placement, ::Int, owner::Int,
        lay::Lay{<:Helix, <:Repeat})
    repeat = lay.part
    for at in repeat.pattern
        n, a = length(rows.material), length(rows.assemblies)
        flatten(rows, frame * at, owner, repeat.part)
        x, y = rows.positions[a + 1]
        ℓ = overlength(lay.helix, hypot(x - frame.x, y - frame.y))
        for i in (n + 1):length(rows.material)
            medium = rows.material[i]
            rows.material[i] = Material(Val(:conductor), ℓ * medium.rho, medium.eps_r,
                medium.mu_r, medium.T0, medium.alpha, medium.rho_thermal,
                medium.theta_max, medium.tan_delta, medium.sigma_solar)
        end
    end
    return rows
end
