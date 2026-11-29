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
    field_maps = 6_003,
    measurement_line_base = 7_000,
    sampling_nodes = 9_002,
    material_base = 10_000)

"""
$(TYPEDEF)

The construction of a region that is a copy of a repeat, such as a strand of a conductor or
a wire of a screen.
"""
struct Strand end

"""
$(TYPEDEF)

The construction of a region laid alone, such as a solid conductor or a dielectric layer.
"""
struct Solid end

"""
$(TYPEDEF)

Store the terminal labels, material groups, region constructions, cable media, and
geometric scales of a finite-element computation.

The material groups and the two media have the admittivity ``\\hat{y}`` \\[S/m\\] and the
impedivity ``\\hat{z} = s \\mu_0 \\mu_r`` \\[Ω/m\\] at each frequency. The complex frequency
is ``s = \\mathrm{j} 2 \\pi f`` \\[1/s\\] at the frequency ``f`` \\[Hz\\], ``\\mu_0`` is the
vacuum permeability \\[H/m\\] and ``\\mu_r`` the relative permeability \\[dimensionless\\].

$(TYPEDFIELDS)
"""
struct FieldModel{T <: Real, P <: LineParametersProblem{T},
    K <: Union{Tuple{}, Matrix{Complex{T}}}}
    "Problem that supplies the cable system, earth, temperature, and frequencies."
    problem::P
    "Label of each terminal row, in system order."
    label::Vector{String}
    """
    The groups of regions that share a material. `conductor` states whether the regions are
    conductive. `ŷ` is the admittivity \\[S/m\\] and `ẑ` the impedivity \\[Ω/m\\] of the
    group at each frequency. `tag` is the physical tag, and `name` is the physical name,
    `LCM/material/<index>/<class>`.
    """
    materials::Vector{@NamedTuple{
        conductor::Bool, ŷ::Vector{Complex{T}}, ẑ::Vector{Complex{T}}, tag::Int, name::String}}
    "Material group of each region, in system order."
    material::Vector{Int}
    "Construction of each region, in system order: a copy of a repeat or a region laid alone."
    construction::Vector{Union{Strand, Solid}}
    "Whether each region is a passive annulus, partitioned into thin-layer strips."
    layer::Vector{Bool}
    "Whether each cable lies in the air."
    air::Vector{Bool}
    "Longitudinal wavenumber Γ at each frequency \\[1/m\\]."
    gamma::Vector{Complex{T}}
    """
    The transverse wavenumbers κ \\[1/m\\] of the two media, by medium and frequency. Medium 1
    is the air, and medium 2 is the earth, as in `earth`. A model without them has `()`, and
    the native files then compute them from Γ.
    """
    kappa::K
    """
    The admittivity `ŷ` \\[S/m\\] and the impedivity `ẑ` \\[Ω/m\\] of the two media, by medium
    and frequency. Medium 1 is the air, and medium 2 is the equivalent earth of the frequency.
    """
    earth::@NamedTuple{ŷ::Matrix{Complex{T}}, ẑ::Matrix{Complex{T}}}
    "Mean horizontal placement of the cables \\[m\\]."
    center::T
    "Smallest radius of the cable outlines, used to size CAD points \\[m\\]."
    scale::T

    @doc """
    $(TYPEDSIGNATURES)

    Evaluate the material laws at every frequency and group regions of one material type
    that have equal admittivity and impedivity. For a conductive region, evaluate

    ```math
    \\hat{y}(f) = \\frac{1}{\\rho(\\theta)} + \\mathrm{j} 2\\pi f \\varepsilon_0 \\varepsilon_r,
    ```

    where ``\\hat{y}`` is admittivity \\[S/m\\], ``\\rho`` is resistivity \\[Ω·m\\],
    ``\\theta`` is temperature \\[°C\\], ``f`` is frequency \\[Hz\\],
    ``\\varepsilon_0`` is vacuum permittivity \\[F/m\\], and ``\\varepsilon_r`` is
    relative permittivity \\[dimensionless\\]. Dielectric regions use the formulation's
    admittivity law for their class. Each region and each medium has the impedivity

    ```math
    \\hat{z}(f) = \\mathrm{j} 2\\pi f \\mu_0 \\mu_r,
    ```

    where ``\\hat{z}`` is impedivity \\[Ω/m\\], ``\\mu_0`` is vacuum permeability \\[H/m\\]
    and ``\\mu_r`` is relative permeability \\[dimensionless\\].
    Evaluate the formulation's earth law and equivalent earth at every frequency. The air
    takes the declared properties of the first layer of the earth model.

    The model takes the wavenumbers of the computation from `Γ` and `κ`. In each medium,
    they satisfy

    ```math
    \\kappa^2 = \\hat{z} \\hat{y} - \\Gamma^2,
    ```

    where ``\\Gamma`` is the longitudinal wavenumber \\[1/m\\] and ``\\kappa`` is the transverse
    wavenumber of the medium \\[1/m\\], one of the two roots.

    # Arguments

    - `problem`: cable system, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
    - `formulation`: material laws and formulation options.
    - `Γ`: longitudinal wavenumber \\[1/m\\], one value or one value per frequency.
    - `κ`: transverse wavenumbers \\[1/m\\] of the air in row 1 and of the earth in row 2, with
      one column per frequency. With `()`, the native files compute them from `Γ`.

    # Returns

    - A validated [`FieldModel`](@ref).

    # Errors

    - Throws `DomainError` when a conductive region's conductivity is not finite and
      positive.
    - Throws `DomainError` when a cable's outer circle touches the ground surface.
    - Throws `DomainError` when earth conductivity is not finite.
    - Throws `DimensionMismatch` when a vector `Γ` does not have one value per frequency.
    - Throws `DimensionMismatch` when `κ` does not have two rows and one column per
      frequency.
    - Throws `DomainError` when a value of `κ` is not finite.
    """
    function FieldModel(problem::LineParametersProblem{T}, formulation::FEM,
            Γ::Union{Number, AbstractVector{<:Number}},
            κ::Union{Tuple{}, Matrix{Complex{T}}}) where {T <: Real}
        label = reductions(problem.system, formulation.options).label
        sources = [convert(Material{T}, region.source.material)
                   for region in problem.system.regions]
        ŷ = [Complex{T}[admittivity(formulation, source, f, problem.temperature)
                        for f in problem.frequencies]
             for source in sources]
        ẑ = [Complex{T}[Complex{T}(im * (2 * π * f)) * (μ₀ * source.mu_r)
                        for f in problem.frequencies]
             for source in sources]
        conductive = findall(source -> source isa Material{T, :conductor}, sources)
        class = map(function (material::Material{<:Real, K}) where {K}
                return string(K)
            end, sources)
        materials = @NamedTuple{
            conductor::Bool, ŷ::Vector{Complex{T}}, ẑ::Vector{Complex{T}}, tag::Int,
            name::String}[]
        material = Vector{Int}(undef, length(sources))
        first_region = Int[]
        for r in eachindex(sources)
            found = findfirst(
                i -> typeof(sources[r]) == typeof(sources[first_region[i]]) &&
                     materials[i].ŷ == ŷ[r] && materials[i].ẑ == ẑ[r],
                eachindex(materials))
            if found === nothing
                g = length(materials) + 1
                push!(materials,
                    (conductor = r in conductive, ŷ = ŷ[r], ẑ = ẑ[r],
                        tag = TAGS.material_base + g,
                        name = "LCM/material/$(lpad(g, 4, '0'))/$(class[r])"))
                push!(first_region, r)
                material[r] = g
            else
                material[r] = found
            end
        end
        construction = Union{Strand, Solid}[Solid() for _ in sources]
        offset = 0
        for design in problem.system.designs
            for row in design.repeats, indices in row.copies, r in indices
                construction[offset + r] = Strand()
            end
            offset += length(design.regions)
        end
        layer = fill(false, length(sources))
        for r in findall(
            i -> problem.system.regions[i].shape isa Annulus &&
                 !materials[material[i]].conductor,
            eachindex(problem.system.regions))
            layer[r] = true
        end
        air = [at.y - support(design.outer) > 0
               for (design, at) in zip(problem.system.designs, problem.system.placements)]
        gamma = Vector{Complex{T}}(undef, length(problem.frequencies))
        gamma .= Γ
        equivalent = formulation.equivalent_earth(problem, formulation.earth_properties)
        validate(equivalent, formulation.equivalent_earth, problem.frequencies)
        earth = (ŷ = Matrix{Complex{T}}(undef, 2, length(problem.frequencies)),
            ẑ = Matrix{Complex{T}}(undef, 2, length(problem.frequencies)))
        for (k, f) in enumerate(problem.frequencies)
            s = Complex{T}(im * (2 * π * f))
            media = (first(problem.earth.layers), equivalent[k])
            earth.ŷ[:, k] .= map(medium -> admittivity(medium, s), media)
            earth.ẑ[:, k] .= map(medium -> s * (μ₀ * medium.mu_r), media)
        end
        center = convert(T, sum(at.x for at in problem.system.placements) /
                            length(problem.system.placements))
        scale = convert(T, minimum(design -> support(design.outer), problem.system.designs))
        return validate(new{T, typeof(problem), typeof(κ)}(
            problem, label, materials, material, construction, layer, air, gamma, κ, earth,
            center, scale))
    end
end

"""
$(TYPEDSIGNATURES)

Build the model of a computation at the longitudinal wavenumber that the option `Γ` of the
formulation prescribes. At each frequency it is zero for none, the value for a value, and
the propagation constant of the medium for a medium. The model has no transverse
wavenumbers, and the native files compute them.

# Arguments

- `problem`: cable system, earth, temperature \\[°C\\], and frequencies \\[Hz\\].
- `formulation`: material laws and formulation options.

# Returns

- A validated [`FieldModel`](@ref) whose `kappa` is `()`.
"""
function FieldModel(problem::LineParametersProblem{T}, formulation::FEM) where {T <: Real}
    Γ = [Γx(formulation.options.Γ, Complex{T}(im * (2 * π * f)))
         for f in problem.frequencies]
    return FieldModel(problem, formulation, Γ, ())
end

"""
$(TYPEDSIGNATURES)

Check the regions' and earth's conductivity and the cables' contact with the ground surface.
Check the size and the values of the transverse wavenumbers of a model that has them.

# Arguments

- `model`: finite-element model with evaluated material groups.

# Returns

- `model`, unchanged.

# Errors

- Throws `DomainError` when a conductive region's conductivity \\[S/m\\] is not finite
  and positive at every frequency.
- Throws `DomainError` when a cable's outer circle touches the ground surface.
- Throws `DomainError` when earth conductivity is not finite.
- Throws `DimensionMismatch` when the transverse wavenumbers do not have two rows and one
  column per frequency.
- Throws `DomainError` when a transverse wavenumber is not finite.

An error about a cable identifies its index. A conductive region's error also identifies its
tag. An error about earth conductivity identifies the frequency.
"""
function validate(model::FieldModel)
    κ = model.kappa
    κ === () || size(κ) == (2, length(model.problem.frequencies)) ||
        throw(DimensionMismatch(
            "the transverse wavenumbers have size $(size(κ)) for 2 media and " *
            "$(length(model.problem.frequencies)) frequencies"))
    all(isfinite, κ) || throw(DomainError(κ, "the transverse wavenumbers must be finite"))
    for (k, f) in enumerate(model.problem.frequencies)
        σ = real(model.earth.ŷ[2, k])
        isfinite(σ) || throw(DomainError(σ,
            "earth conductivity must be finite at frequency $f Hz"))
    end
    offset = 0
    for (k, design) in enumerate(model.problem.system.designs)
        for r in eachindex(design.regions)
            group = model.materials[model.material[offset + r]]
            if group.conductor &&
               any(ŷ -> !(isfinite(real(ŷ)) && real(ŷ) > 0), group.ŷ)
                throw(DomainError(group.ŷ,
                    "conductive region $(design.regions[r].source.tag) of cable $k " *
                    "($(design.id)) must have finite positive conductivity"))
            end
        end
        at = model.problem.system.placements[k]
        R = support(design.outer)
        abs(at.y) == R && throw(DomainError(at.y,
            "cable $k ($(design.id)) touches the ground surface at outer radius $R m"))
        offset += length(design.regions)
    end
    return model
end
