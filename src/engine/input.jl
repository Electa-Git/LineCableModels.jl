"""
$(TYPEDEF)

Hold the numerical input of a computation in the coaxial model. Each conductor of the system
is an equivalent tube, and the dielectric layers of its interval surround it. Each cable has
a center and an outer radius. The plan of the reductions is that of [`reductions`](@ref)
under the `bundle` and `kron` options of the formulation. `CoaxialInput(problem, options)`
builds the input once from the blueprints of the designs and from the placements and the
connections of the system. The values have the problem's type `T`, and the conductors are in
the order of the terminals of the system, cable by cable and from the inside out.

The members of a cable that has no conductor around them are treated as cables.

$(TYPEDFIELDS)
"""
struct CoaxialInput{T <: Real}
    "Cable of each conductor."
    cable::Vector{Int}
    "Conductor index of each conductor in the circuit, `k ≥ 1` or zero."
    connection::Vector{Int}
    "Label of each conductor, `cable:<i>:<terminal>`."
    label::Vector{String}
    "Inner radius of the tube of each conductor \\[m\\]."
    r_in::Vector{T}
    "Outer radius of the tube of each conductor \\[m\\]."
    r_ex::Vector{T}
    "Material of the tube of each conductor."
    material::Vector{Material{T, :conductor}}
    """
    For each conductor, the outer radius of its dielectric interval, or the conductor's own
    outer radius for an empty interval \\[m\\].
    """
    r_ins_ex::Vector{T}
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
    dielectric_material::Vector{Union{Material{T, :insulator}, Material{T, :semicon}}}
    "Range of the conductors of each concentric stack."
    stacks::Vector{UnitRange{Int}}
    "Stacks in the interior of each stack with a conductor, empty for a stack without one."
    members::Vector{Vector{Int}}
    "Range of the conductors that the outermost conductor of each stack encloses, itself included."
    enclosed::Vector{UnitRange{Int}}
    "Axis of each stack in the frame of its cable \\[m\\]."
    positions::Vector{Tuple{T, T}}
    "Range of the interior layers of each stack, from its filler around its members."
    interior_ranges::Vector{UnitRange{Int}}
    "Range of the layers around each stack: the interior layers of the stack that holds it, empty for a stack in no interior."
    exterior_ranges::Vector{UnitRange{Int}}
    "Horizontal coordinate of the center of each cable in the frame of the system \\[m\\]."
    x::Vector{T}
    "Vertical coordinate of the center of each cable in the frame of the system \\[m\\]."
    y::Vector{T}
    """
    The outer radius of the tube of each cable: the outer radius of the dielectric interval
    of its last conductor \\[m\\].
    """
    radius::Vector{T}
    "Layer of the earth model at the center of each cable: 1 for the air, `k` for the `(k - 1)`-th earth layer."
    earth_layer::Vector{Int}
    "Conductor pairs `(first, other)` to merge with [`bundle!`](@ref), or an empty list."
    bundles::Vector{Tuple{Int, Int}}
    """
    Indices to keep in result order, with the first conductor of each positive index first.
    """
    kept::Vector{Int}
    "Indices to remove: other conductors with `bundle`, index zero with `kron`."
    eliminated::Vector{Int}
    """
    Label of each kept row: the label of its conductor, or the labels of a bundle joined by
    `+`.
    """
    terminals::Vector{String}
    @doc """
    $(TYPEDSIGNATURES)

    Read the input from the blueprint of each cable design, as returned by
    [`make_blueprint`](@ref), and from the placements and the connections of the system. The
    conductors, the layers and the stacks of the blueprints are in the order of the designs.
    The center of a cable is the placement of its design, moved to the axis of its stack.

    # Errors

    - Throws the errors of [`make_blueprint`](@ref).
    """
    function CoaxialInput(
            problem::LineParametersProblem{T}, options::FormulationOptions) where {T <:
                                                                                   Real}
        system = problem.system
        rows = (r_in = T[], r_ex = T[], material = Material{T, :conductor}[],
            mu_r_ins = T[], dielectric_ranges = UnitRange{Int}[], dielectric_r_in = T[],
            dielectric_r_ex = T[],
            dielectric_material = Union{Material{T, :insulator}, Material{T, :semicon}}[],
            stacks = UnitRange{Int}[], members = Vector{Int}[],
            positions = Tuple{T, T}[], interior_ranges = UnitRange{Int}[])
        roots = Int[]
        tube_ends = Int[]
        # `make_blueprint` runs once for a design that the system places several times. The rows of
        # each blueprint follow those of the designs before it, and its ranges and its
        # members count from them.
        distinct = [design
                    for (k, design) in enumerate(system.designs)
                    if findfirst(other -> other === design, system.designs) == k]
        blueprints = map(make_blueprint, distinct)
        for design in system.designs
            blueprint = blueprints[findfirst(other -> other === design, distinct)]
            n, l,
            a = length(rows.r_in), length(rows.dielectric_r_in),
            length(rows.stacks)
            push!(roots, a + 1)
            append!(rows.r_in, blueprint.r_in)
            append!(rows.r_ex, blueprint.r_ex)
            append!(rows.material,
                (convert(Material{T}, medium) for medium in blueprint.material))
            append!(rows.mu_r_ins, blueprint.mu_r_ins)
            append!(rows.dielectric_ranges,
                (span .+ l for span in blueprint.dielectric_ranges))
            append!(rows.dielectric_r_in, blueprint.dielectric_r_in)
            append!(rows.dielectric_r_ex, blueprint.dielectric_r_ex)
            append!(rows.dielectric_material,
                (convert(Material{T}, medium) for medium in blueprint.dielectric_material))
            append!(rows.stacks, (span .+ n for span in blueprint.stacks))
            append!(rows.members, (indices .+ a for indices in blueprint.members))
            append!(rows.positions, blueprint.positions)
            append!(rows.interior_ranges,
                (span .+ l for span in blueprint.interior_ranges))
            push!(tube_ends, length(rows.r_in))
        end
        (; r_in, r_ex, material, mu_r_ins, dielectric_ranges, dielectric_r_in,
            dielectric_r_ex, stacks, positions, interior_ranges) = rows
        connection = [row.connection for row in system.terminals]
        (; label, bundles, kept, eliminated, terminals) = reductions(system, options)
        r_ins_ex = [isempty(span) ? outer : dielectric_r_ex[last(span)]
                    for (span, outer) in zip(dielectric_ranges, r_ex)]
        dielectric_material = rows.dielectric_material
        # The cables that the earth formulas see: the root of a design, or each member of a
        # root without a conductor.
        cables = [(k, row)
                  for (k, root) in enumerate(roots)
                  for row in (isempty(stacks[root]) && !isempty(rows.members[root]) ?
                       rows.members[root] : [root])]
        members = [isempty(stacks[a]) ? Int[] : rows.members[a]
                   for a in eachindex(stacks)]
        enclosed = map(eachindex(stacks)) do a
            head = a
            while !isempty(members[head])
                head = first(members[head])
            end
            return first(stacks[head]):last(stacks[a])
        end
        exterior_ranges = fill(1:0, length(stacks))
        for (c, indices) in enumerate(members), m in indices

            exterior_ranges[m] = interior_ranges[c]
        end
        centers = [system.placements[k] * Placement(positions[row]...)
                   for (k, row) in cables]
        x = [convert(T, center.x) for center in centers]
        y = [convert(T, center.y) for center in centers]
        radius = [r_ins_ex[last(stacks[row])] for (k, row) in cables]
        # Each cable's conductors end at its last one, and the cables follow the conductors.
        ends = [row == roots[k] ? tube_ends[k] : last(stacks[row])
                for (k, row) in cables]
        cable = [searchsortedfirst(ends, i) for i in eachindex(r_in)]
        depths = cumsum([stratum.thickness for stratum in Base.tail(problem.earth.layers)])
        earth_layer = [center > 0 ? 1 : 1 + searchsortedfirst(depths, -center)
                       for center in y]
        return new{T}(
            cable, connection, label, r_in, r_ex, material,
            r_ins_ex, mu_r_ins, dielectric_ranges, dielectric_r_in,
            dielectric_r_ex, dielectric_material, stacks,
            members, enclosed, positions, interior_ranges, exterior_ranges,
            x, y, radius, earth_layer, bundles, kept,
            eliminated, terminals)
    end
end

# The walls of tubes with a hole, and m·D from the centers and tube radii of buried cables.
function domain(input::CoaxialInput{T}, problem::LineParametersProblem) where {T <: Real}
    N = typeof(nominal(zero(T)))
    none = (typemax(N), typemin(N))
    wall = extrema(
        nominal((input.r_ex[i] - input.r_in[i]) / (input.r_ex[i] + input.r_in[i]))
        for i in eachindex(input.r_in) if !iszero(input.r_in[i]); init = none)
    (; earth, frequencies) = problem
    deepest = last(earth.layers)
    buried = findall(i -> nominal(input.y[i]) < 0, eachindex(input.y))
    reach = extrema(
        (i == j ? nominal(input.radius[i]) :
         nominal(hypot(input.x[i] - input.x[j], input.y[i] - input.y[j]))
        for i in buried, j in buried); init = none)
    m = map(f -> nominal(sqrt(2π * f * μ₀ * deepest.mu_r / deepest.rho)),
        (first(frequencies), last(frequencies)))
    return (wall = ClosedInterval(wall...),
        mD = isempty(buried) ? ClosedInterval(none...) :
             ClosedInterval(first(m) * first(reach), last(m) * last(reach)))
end
