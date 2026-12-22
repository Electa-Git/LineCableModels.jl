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
    contact_base = 8_000,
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

Store the material groups, the terminal and the construction of each region, the cable
media, and the geometric scales of a finite-element computation.

A material group has the name of its constitutive law and the properties of its material.
The native files evaluate the law at the frequency of a process. The air is the first layer of
the earth model of the problem. Each sample of a run has its frequency and its wavenumbers,
with the equivalent earth of that frequency, and the model depends on none of them.

$(TYPEDFIELDS)
"""
struct FieldModel{T <: Real, P <: LineParametersProblem{T}}
    "Problem that supplies the cable system, earth, temperature, and frequencies."
    problem::P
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

    # Arguments

    - `problem`: cable system, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
    - `formulation`: material laws and formulation options.

    # Returns

    - A validated [`FieldModel`](@ref).

    # Errors

    - Throws `DomainError` when a conductive region's conductivity is not finite and
      positive.
    - Throws `DomainError` when a cable's outer circle touches the ground surface.
    """
    function FieldModel(problem::LineParametersProblem{T}, formulation::FEM) where {T <:
                                                                                    Real}
        sources = [convert(Material{T}, region.material)
                   for region in problem.system.regions]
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
        terminal = zeros(Int, length(sources))
        for (t, connected) in enumerate(problem.system.terminals)
            terminal[connected.regions] .= t
        end
        construction = Union{Strand, Solid}[]
        for design in problem.system.designs
            strand = falses(length(design.regions))
            for row in design.terminals
                length(row.regions) > 1 && (strand[row.regions] .= true)
            end
            append!(construction, (among ? Strand() : Solid() for among in strand))
        end
        layer = fill(false, length(sources))
        for r in findall(
            i -> problem.system.regions[i].shape isa Tubular &&
                 materials[material[i]].class !== :conductor,
            eachindex(problem.system.regions))
            layer[r] = true
        end
        air = [at.y > 0 for at in problem.system.placements]
        center = convert(T, sum(at.x for at in problem.system.placements) /
                            length(problem.system.placements))
        scale = convert(T, minimum(design -> far(design.outer), problem.system.designs))
        return validate(new{T, typeof(problem)}(
            problem, materials, material, terminal, construction, layer, air, center,
            scale))
    end
end

"""
$(TYPEDSIGNATURES)

Check the regions' conductivity and the cables' contact with the ground surface.

# Arguments

- `model`: finite-element model with evaluated material groups.

# Returns

- `model`, unchanged.

# Errors

- Throws `DomainError` when a conductive region's conductivity \\[S/m\\] at the reference
  temperature is not finite and positive.
- Throws `DomainError` when a cable's outer circle touches the ground surface.

The error for a cable contains its index, and the error for a conductive region also its
tag.
"""
function validate(model::FieldModel)
    offset = 0
    for (k, design) in enumerate(model.problem.system.designs)
        for r in eachindex(design.regions)
            group = model.materials[model.material[offset + r]]
            if group.class === :conductor && !(isfinite(group.σ) && group.σ > 0)
                throw(DomainError(group.σ,
                    "conductive region $(design.regions[r].tag) of cable $k " *
                    "($(design.id)) must have finite positive conductivity"))
            end
        end
        at = model.problem.system.placements[k]
        R = far(design.outer)
        abs(at.y) == R && throw(DomainError(at.y,
            "cable $k ($(design.id)) touches the ground surface at outer radius $R m"))
        offset += length(design.regions)
    end
    return model
end
