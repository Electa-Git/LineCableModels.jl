"""
    LineCableModels.Materials

Define the electrical and thermal properties of the materials of a cable. The properties of each
physics are the fields of one record, [`Electric`](@ref) or [`Thermal`](@ref).
"""
module Materials

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

export Material, material, Electric, Thermal
export resistivity, permittivity, permeability, reference_temperature,
       temperature_coefficient, loss_tangent, heat_capacity, emissivity, absorptivity,
       viscosity, expansion

"""
$(TYPEDEF)

Store the electrical properties of one material.

$(TYPEDFIELDS)
"""
struct Electric{T <: Real}
    "Electrical resistivity at the reference temperature `T₀` \\[Ω·m\\]."
    ρ::T
    "Relative permittivity \\[dimensionless\\]."
    εᵣ::T
    "Relative permeability \\[dimensionless\\]."
    μᵣ::T
    "Reference temperature \\[°C\\]."
    T₀::T
    "Temperature coefficient of the resistivity \\[1/K\\]."
    α::T
    "Polarization loss tangent, apart from the conduction given by `ρ` \\[dimensionless\\]."
    tanδ::T
    function Electric{T}(ρ, εᵣ, μᵣ, T₀, α, tanδ) where {T <: Real}
        return new{T}(ρ, εᵣ, μᵣ, T₀, α, tanδ)
    end
end

"""
$(TYPEDSIGNATURES)

Construct the electrical properties of a material in the type that they promote to with
`Float64`.

# Keywords

- `rho`: electrical resistivity `ρ` at the reference temperature \\[Ω·m\\].
- `eps_r`: relative permittivity `εᵣ` \\[dimensionless\\]. Default: `1`.
- `mu_r`: relative permeability `μᵣ` \\[dimensionless\\]. Default: `1`.
- `T0`: reference temperature `T₀` \\[°C\\]. Default: `20`.
- `alpha`: temperature coefficient `α` of the resistivity \\[1/K\\]. Default: `0`.
- `tan_delta`: polarization loss tangent `tanδ` \\[dimensionless\\]. Default: `0`.

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite. The
  resistivity alone can be infinite.
"""
function Electric(; rho::Real, eps_r::Real = 1, mu_r::Real = 1, T0::Real = 20,
        alpha::Real = 0, tan_delta::Real = 0)
    T = promote_type(Float64, typeof(rho), typeof(eps_r), typeof(mu_r), typeof(T0),
        typeof(alpha), typeof(tan_delta))
    electric = Electric{T}(rho, eps_r, mu_r, T0, alpha, tan_delta)
    (; ρ, εᵣ, μᵣ, T₀, α, tanδ) = electric
    isnan(ρ) && throw(DomainError(ρ, "electric.rho must not be NaN"))
    ρ > zero(ρ) || throw(DomainError(ρ, "electric.rho must be positive"))
    isfinite(εᵣ) && εᵣ >= zero(εᵣ) ||
        throw(DomainError(εᵣ, "electric.eps_r must be nonnegative and finite"))
    isfinite(μᵣ) && μᵣ > zero(μᵣ) ||
        throw(DomainError(μᵣ, "electric.mu_r must be positive and finite"))
    isfinite(T₀) || throw(DomainError(T₀, "electric.T0 must be finite"))
    isfinite(α) || throw(DomainError(α, "electric.alpha must be finite"))
    isfinite(tanδ) && tanδ >= zero(tanδ) ||
        throw(DomainError(tanδ, "electric.tan_delta must be nonnegative and finite"))
    return electric
end

"""
$(TYPEDEF)

Store the thermal properties of one material. A property that is not given is `nothing`.

$(TYPEDFIELDS)
"""
struct Thermal{T <: Real}
    "Thermal resistivity \\[K·m/W\\]."
    ρ::Union{T, Nothing}
    "Heat capacity per unit volume \\[J/(m³·K)\\]."
    c::Union{T, Nothing}
    "Emissivity \\[dimensionless\\]."
    ε::Union{T, Nothing}
    "Absorptivity of the solar radiation \\[dimensionless\\]."
    σ::Union{T, Nothing}
    "Kinematic viscosity \\[m²/s\\]."
    ν::Union{T, Nothing}
    "Coefficient of thermal expansion \\[1/K\\]."
    β::Union{T, Nothing}
    function Thermal{T}(ρ, c, ε, σ, ν, β) where {T <: Real}
        return new{T}(ρ, c, ε, σ, ν, β)
    end
end

"""
$(TYPEDSIGNATURES)

Construct the thermal properties of a material in the type that they promote to with
`Float64`. Each property is `nothing` by default.

# Keywords

- `rho`: thermal resistivity `ρ` \\[K·m/W\\].
- `c`: heat capacity per unit volume `c` \\[J/(m³·K)\\].
- `eps`: emissivity `ε` \\[dimensionless\\].
- `sigma`: absorptivity `σ` of the solar radiation \\[dimensionless\\].
- `nu`: kinematic viscosity `ν` \\[m²/s\\].
- `beta`: coefficient of thermal expansion `β` \\[1/K\\].

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite.
"""
function Thermal(; rho::Union{Real, Nothing} = nothing, c::Union{Real, Nothing} = nothing,
        eps::Union{Real, Nothing} = nothing, sigma::Union{Real, Nothing} = nothing,
        nu::Union{Real, Nothing} = nothing, beta::Union{Real, Nothing} = nothing)
    properties = (rho, c, eps, sigma, nu, beta)
    T = promote_type(Float64, map(typeof, filter(!isnothing, properties))...)
    thermal = Thermal{T}(properties...)
    (; ρ, c, ε, σ, ν, β) = thermal
    ρ === nothing || isfinite(ρ) && ρ > zero(ρ) ||
        throw(DomainError(ρ, "thermal.rho must be positive and finite"))
    c === nothing || isfinite(c) && c > zero(c) ||
        throw(DomainError(c, "thermal.c must be positive and finite"))
    ε === nothing || zero(ε) <= ε <= one(ε) ||
        throw(DomainError(ε, "thermal.eps must be between 0 and 1"))
    σ === nothing || zero(σ) <= σ <= one(σ) ||
        throw(DomainError(σ, "thermal.sigma must be between 0 and 1"))
    ν === nothing || isfinite(ν) && ν > zero(ν) ||
        throw(DomainError(ν, "thermal.nu must be positive and finite"))
    β === nothing || isfinite(β) ||
        throw(DomainError(β, "thermal.beta must be finite"))
    return thermal
end

Base.eltype(::Union{Electric{T}, Thermal{T}}) where {T} = T

function Base.convert(::Type{Electric{T}}, electric::Electric) where {T <: Real}
    (; ρ, εᵣ, μᵣ, T₀, α, tanδ) = electric
    return Electric{T}(ρ, εᵣ, μᵣ, T₀, α, tanδ)
end
function Base.convert(::Type{Thermal{T}}, thermal::Thermal) where {T <: Real}
    (; ρ, c, ε, σ, ν, β) = thermal
    return Thermal{T}(ρ, c, ε, σ, ν, β)
end

# The keywords of a record as a named tuple convert to the record.
Base.convert(::Type{Electric}, properties::NamedTuple) = Electric(; properties...)
Base.convert(::Type{Thermal}, properties::NamedTuple) = Thermal(; properties...)

"""
    resistivity(electric)
    resistivity(thermal)

Return the electrical resistivity of an [`Electric`](@ref) at its reference temperature
\\[Ω·m\\], or the thermal resistivity of a [`Thermal`](@ref) \\[K·m/W\\].
"""
resistivity(properties::Union{Electric, Thermal}) = properties.ρ

"""
$(TYPEDSIGNATURES)

Return the relative permittivity \\[dimensionless\\].
"""
permittivity(electric::Electric) = electric.εᵣ

"""
$(TYPEDSIGNATURES)

Return the relative permeability \\[dimensionless\\].
"""
permeability(electric::Electric) = electric.μᵣ

"""
$(TYPEDSIGNATURES)

Return the reference temperature of the resistivity \\[°C\\].
"""
reference_temperature(electric::Electric) = electric.T₀

"""
$(TYPEDSIGNATURES)

Return the temperature coefficient of the resistivity \\[1/K\\].
"""
temperature_coefficient(electric::Electric) = electric.α

"""
$(TYPEDSIGNATURES)

Return the polarization loss tangent \\[dimensionless\\].
"""
loss_tangent(electric::Electric) = electric.tanδ

"""
$(TYPEDSIGNATURES)

Return the heat capacity per unit volume \\[J/(m³·K)\\].
"""
heat_capacity(thermal::Thermal) = thermal.c

"""
$(TYPEDSIGNATURES)

Return the emissivity \\[dimensionless\\].
"""
emissivity(thermal::Thermal) = thermal.ε

"""
$(TYPEDSIGNATURES)

Return the absorptivity of the solar radiation \\[dimensionless\\].
"""
absorptivity(thermal::Thermal) = thermal.σ

"""
$(TYPEDSIGNATURES)

Return the kinematic viscosity \\[m²/s\\].
"""
viscosity(thermal::Thermal) = thermal.ν

"""
$(TYPEDSIGNATURES)

Return the coefficient of thermal expansion \\[1/K\\].
"""
expansion(thermal::Thermal) = thermal.β

"""
$(TYPEDEF)

Store the electrical and the thermal properties of one material. Its class, `:conductor`,
`:insulator` or `:semicon`, is the type parameter `K`, so that dispatch selects the
relations and the formulations by it.

$(TYPEDFIELDS)
"""
struct Material{T <: Real, K}
    "Electrical properties."
    electric::Electric{T}
    "Thermal properties."
    thermal::Thermal{T}
    function Material{T, K}(electric::Electric{T}, thermal::Thermal{T}) where {T <: Real, K}
        return new{T, K}(electric, thermal)
    end
end

# The class is given as `Val(K)`, so that it is known at compile time.
function Material(::Val{K}; electric, thermal = (;)) where {K}
    K === :conductor || K === :insulator || K === :semicon ||
        throw(DomainError(K, "Material class :$K must be :conductor, :insulator or :semicon"))
    electric, thermal = convert(Electric, electric), convert(Thermal, thermal)
    T = promote_type(eltype(electric), eltype(thermal))
    return Material{T, K}(convert(Electric{T}, electric), convert(Thermal{T}, thermal))
end

"""
    Material(kind; electric, thermal = (;))

Construct a material of class `kind` from its electrical and its thermal properties.

# Arguments

- `kind`: class of the material, `:conductor`, `:insulator` or `:semicon`.

# Keywords

- `electric`: the keywords of [`Electric`](@ref) as a named tuple, such as
  `(; rho = 1.72e-8, alpha = 0.00393)`, or the record of another material.
- `thermal`: the keywords of [`Thermal`](@ref) as a named tuple, or the record of another
  material. Default: `(;)`, by which each thermal property is `nothing`.

# Returns

- A `Material{T, kind}`, where `T` is the type that the properties promote to with
  `Float64`.

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite. The
  electrical resistivity alone can be infinite.
- Throws `DomainError` when the class is not `:conductor`, `:insulator` or `:semicon`.
"""
Material(kind::Symbol; properties...) = Material(Val(kind); properties...)

"""
$(TYPEDSIGNATURES)

Construct the material of the class of the combination of two dielectrics, with the
`properties` of the constructor of [`Material`](@ref). The combination of two insulators is an
insulator, and that of a semicon with an insulator or another semicon is a semicon. A conductor
is not combined with a dielectric, and the call has no method.
"""
function Material(::Material{<:Real, :insulator}, ::Material{<:Real, :insulator};
        properties...)
    return Material(Val(:insulator); properties...)
end
function Material(::Union{Material{<:Real, :insulator}, Material{<:Real, :semicon}},
        ::Union{Material{<:Real, :insulator}, Material{<:Real, :semicon}}; properties...)
    return Material(Val(:semicon); properties...)
end

"""
$(TYPEDSIGNATURES)

Construct a material of class `kind` with its electrical properties by position. The arguments
and `tan_delta` are the keywords of [`Electric`](@ref), and `rho_thermal` and `sigma_solar` are
`rho` and `sigma` of [`Thermal`](@ref).
"""
function Material(kind::Symbol, rho::Real, eps_r::Real = 1, mu_r::Real = 1, T0::Real = 20,
        alpha::Real = 0; rho_thermal::Union{Real, Nothing} = nothing, tan_delta::Real = 0,
        sigma_solar::Union{Real, Nothing} = nothing)
    return Material(kind; electric = (; rho, eps_r, mu_r, T0, alpha, tan_delta),
        thermal = (; rho = rho_thermal, sigma = sigma_solar))
end

"""
$(TYPEDSIGNATURES)

Build the [`Material`](@ref) of class `kind` from its properties, given as keywords with the
names and defaults of the positional constructor.
"""
function material(; kind::Symbol, rho::Real, eps_r::Real = 1, mu_r::Real = 1,
        T0::Real = 20, alpha::Real = 0, rho_thermal::Union{Real, Nothing} = nothing,
        tan_delta::Real = 0, sigma_solar::Union{Real, Nothing} = nothing)
    return Material(kind; electric = (; rho, eps_r, mu_r, T0, alpha, tan_delta),
        thermal = (; rho = rho_thermal, sigma = sigma_solar))
end

# The class of a material is a parameter of its type that its fields do not give, and it stays.
function Base.map(f, material::Material{T, K}) where {T, K}
    electric, thermal = map(f, material.electric), map(f, material.thermal)
    return Material{eltype(electric), K}(electric, thermal)
end

Base.eltype(::Material{T}) where {T} = T

function Base.convert(::Type{Material{T}}, material::Material{
        <:Real, K}) where {T <: Real, K}
    return Material{T, K}(
        convert(Electric{T}, material.electric), convert(Thermal{T}, material.thermal))
end

end
