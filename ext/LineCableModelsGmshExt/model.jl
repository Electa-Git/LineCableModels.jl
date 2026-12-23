"Tags of the physical groups in the finite-element model."
const TAGS = (air = 1_001,
    earth = 1_002,
    air_pml = 1_003,
    earth_pml = 1_004,
    pml = 1_005,
    outer_boundary = 2_001,
    interface = 2_002,
    pml_inner_boundary = 2_003,
    outer_air_boundary = 2_004,
    outer_earth_boundary = 2_005,
    terminal_base = 3_000,
    terminal_contour_base = 4_000,
    cable_contour_base = 5_000,
    conductors = 6_001,
    passive = 6_002,
    measurement_line_base = 7_000,
    charge_earth = 1_006,
    direct_earth = 1_007,
    charge_boundary = 2_006,
    material_base = 10_000)

"""
$(TYPEDEF)

The construction of a conductive region of a conductor that has several, such as a wire of
a course, a segment of a core or a strip of a tape.
"""
struct Strand end

"""
$(TYPEDEF)

The construction of any other region: the one conductive region of a conductor, such as a
solid core, a fill or a dielectric layer.
"""
struct Solid end

"""
$(TYPEDEF)

Store the placed regions of the cables, the material groups, the terminal and the
construction of each region, the cable media, and the geometric scales of a finite-element
computation.

A material group has the name of its constitutive law and the properties of its material.
The native files evaluate the law at the frequency of a process. The air is the first layer of
the earth model of the problem. Each sample of a run has its frequency and its wavenumbers,
with the equivalent earth of that frequency, and the model depends on none of them.

The cables of a line can touch each other and the ground surface. In the model they do not:
a film of the medium around them separates the outlines, as the constructor states.

$(TYPEDFIELDS)
"""
struct FieldModel{T <: Real, P <: LineParametersProblem{T}}
    "Problem of the cables at their placements in the model, with its earth, temperature and frequencies."
    problem::P
    "Regions of the cables, each at its place in the model, in system order."
    regions::Vector{Region{T}}
    """
    The groups of regions that share a material. `class` is the class of the material,
    `:conductor`, `:insulator` or `:semicon`. `constitutive` is the name of the constitutive
    law of the group, the identifier of the formula that the formulation has for its class.

    The properties of the material are the conductivity `σ` \\[S/m\\] at the reference
    temperature `T0` \\[°C\\], the relative permittivity `εr` and the relative permeability
    `μr` \\[dimensionless\\]. They are also the temperature coefficient of resistivity `α`
    \\[1/°C\\] and the loss tangent `tanδ` \\[dimensionless\\].
    """
    materials::Vector{@NamedTuple{
        class::Symbol, constitutive::Symbol, σ::T, εr::T, μr::T, T0::T, α::T, tanδ::T}}
    "Material group of each region, in system order."
    material::Vector{Int}
    "Terminal of each region, in system order, or 0 for a region of no terminal."
    terminal::Vector{Int}
    "Construction of each region, in system order: one of the regions of a conductor or a region alone."
    construction::Vector{Union{Strand, Solid}}
    "Whether each region is a passive annulus, partitioned into thin-layer strips."
    layer::Vector{Bool}
    "Whether each cable lies in the air."
    air::Vector{Bool}
    "Mean horizontal placement of the cables \\[m\\]."
    center::T
    "Smallest radius of the cable outlines, used to size CAD points \\[m\\]."
    scale::T

    @doc """
    $(TYPEDSIGNATURES)

    Group the regions of one material class that have equal properties. The constitutive law
    of each group has the identifier of the formula of the formulation for its class. A
    conductor group has the resistivity law, an insulator group the insulator admittivity
    law, and a semicon group the semicon admittivity law. No law of a material is evaluated
    in the model. The native files contain one file for each law, and they evaluate it from
    the properties of the group, the temperature and the frequency.

    The air has the declared properties of the first layer of the earth model. The native
    files compute the admittivity and the permeability of the two media from the resistivity,
    the relative permittivity and the relative permeability of each.

    Outlines that touch can enclose a pocket of the medium around them, which joins the rest of
    the medium only at the points of contact. A current through such a point has no path of
    finite width, and its computed value depends on the size of the elements there. The model
    keeps a film of the medium between the outlines. The distance ``d_{ij}`` between the centers
    of two cables of outer radii ``r_i`` and ``r_j`` is at least ``1.001\\,(r_i + r_j)``, and the
    distance ``|y_i|`` of a center from the ground surface at least ``1.001\\,r_i``. Where the
    declared placements ``(x_i, y_i)`` are closer, all of them are scaled by one factor ``s``
    about the point of the ground surface at their mean abscissa ``\\bar x``:

    ```math
    (x_i, y_i) \\mapsto (\\bar x + s\\,(x_i - \\bar x),\\; s\\,y_i), \\qquad
    s = 1.001 \\max\\left(\\max_{i \\neq j} \\frac{r_i + r_j}{d_{ij}},\\;
        \\max_i \\frac{r_i}{|y_i|}\\right).
    ```

    The cables of a [`CableSystem`](@ref) do not overlap, and those of a problem do not cross
    the ground surface, so that ``s \\leq 1.001``. The placements of cables farther apart are
    those declared.

    # Arguments

    - `problem`: cable system, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
    - `formulation`: material laws and formulation options.

    # Returns

    - A validated [`FieldModel`](@ref).

    # Errors

    - Throws `DomainError` when a conductive region's conductivity is not finite and
      positive.
    """
    function FieldModel(problem::LineParametersProblem{T}, formulation::FEM) where {T <:
                                                                                    Real}
        system, at = problem.system, problem.system.placements
        R = [far(boundary(design)) for design in system.designs]
        s = max(1, maximum(1.001R[i] / abs(at[i].y) for i in eachindex(at)),
            maximum(
                (1.001(R[i] + R[j]) / hypot(at[i].x - at[j].x, at[i].y - at[j].y)
                for i in eachindex(at) for j in 1:(i - 1)); init = 1.0))
        o = sum(p.x for p in at) / length(at)
        placed = s == 1 ? system :
                 typeof(system)(system.id, system.line_length, system.designs,
            [typeof(p)(o + s * (p.x - o), s * p.y, p.φ) for p in at], system.terminals)
        listed = regions(placed)
        sources = [region.material for region in listed]
        class = map(function (material::Material{<:Real, K}) where {K}
                return K
            end, sources)
        constitutive = (conductor = nameof(formulation.resistivity),
            insulator = nameof(formulation.insulation_admittance),
            semicon = nameof(formulation.semicon_admittance))
        materials = @NamedTuple{
            class::Symbol, constitutive::Symbol, σ::T, εr::T, μr::T, T0::T, α::T,
            tanδ::T}[]
        material = Vector{Int}(undef, length(sources))
        for (r, source) in enumerate(sources)
            properties = (σ = inv(source.rho), εr = source.eps_r, μr = source.mu_r,
                T0 = source.T0, α = source.alpha, tanδ = source.tan_delta)
            group = (class = class[r], constitutive = constitutive[class[r]],
                properties...)
            found = findfirst(==(group), materials)
            found === nothing && push!(materials, group)
            material[r] = something(found, length(materials))
        end
        # The terminals of the line follow those of its designs, cable by cable.
        terminal, t = Int[], 0
        for design in placed.designs
            owner = IdDict{Region{T}, Int}()
            for own in terminals(design)
                t += 1
                for region in regions(own)
                    region.material isa CONDUCTOR && (owner[region] = t)
                end
            end
            append!(terminal, get(owner, region, 0) for region in regions(design))
        end
        construction = Union{Strand, Solid}[t > 0 && count(==(t), terminal) > 1 ? Strand() :
                                            Solid() for t in terminal]
        layer = [region.shape isa Tubular && !(region.material isa CONDUCTOR)
                 for region in listed]
        air = [p.y > 0 for p in at]
        return validate(new{T, typeof(problem)}(
            LineParametersProblem{T}(placed, problem.earth, problem.temperature,
                problem.frequencies),
            listed, materials, material, terminal, construction, layer, air, o, minimum(R)))
    end
end

"""
$(TYPEDSIGNATURES)

Check the conductivity of the conductive regions.

# Arguments

- `model`: finite-element model with evaluated material groups.

# Returns

- `model`, unchanged.

# Errors

- Throws `DomainError` when a conductive region's conductivity \\[S/m\\] at the reference
  temperature is not finite and positive.

The error contains the tag of the region and the label of its terminal.
"""
function validate(model::FieldModel)
    for (region, g, t) in zip(model.regions, model.material, model.terminal)
        (; class, σ) = model.materials[g]
        class !== :conductor || isfinite(σ) && σ > 0 ||
            throw(DomainError(σ,
                "the conductive region $(region.tag) of the terminal " *
                "$(model.problem.system.terminals[t].label) must have finite positive " *
                "conductivity"))
    end
    return model
end
