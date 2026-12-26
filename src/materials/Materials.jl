"""
    LineCableModels.Materials

Define the electromagnetic and thermal properties of the materials of a cable.
"""
module Materials

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

export Material, material

"""
$(TYPEDEF)

Store the electromagnetic and thermal properties of one material. Its class, `:conductor`,
`:insulator` or `:semicon`, is the type parameter `K`, so that dispatch selects the
relations and the formulations by it.

$(TYPEDFIELDS)
"""
struct Material{T <: Real, K}
    "Electrical resistivity at the reference temperature `T0` \\[Ω·m\\]."
    rho::T
    "Relative permittivity \\[dimensionless\\]."
    eps_r::T
    "Relative permeability \\[dimensionless\\]."
    mu_r::T
    "Reference temperature \\[°C\\]."
    T0::T
    "Temperature coefficient of resistivity \\[1/°C\\]."
    alpha::T
    "Thermal resistivity \\[K·m/W\\]."
    rho_thermal::T
    "Maximum continuous operating temperature \\[°C\\]."
    theta_max::T
    "Polarization loss tangent, apart from the conduction given by `rho` \\[dimensionless\\]."
    tan_delta::T
    "Solar-absorption coefficient \\[dimensionless\\]."
    sigma_solar::T
    function Material{T, K}(rho::T, eps_r::T, mu_r::T, T0::T, alpha::T, rho_thermal::T,
            theta_max::T, tan_delta::T, sigma_solar::T) where {T <: Real, K}
        return new{T, K}(
            rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max, tan_delta, sigma_solar)
    end
end

"""
$(TYPEDSIGNATURES)

Construct a material of class `K`, given as `Val(K)` so that the class is known at compile time. The arguments are the fields of [`Material`](@ref), in their order.

# Returns

- A `Material{T, K}`, where `T` is the type that the properties promote to with `Float64`.

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite. The
  resistivity alone can be infinite.
- Throws `DomainError` when the class is not `:conductor`, `:insulator` or `:semicon`.
"""
function Material(::Val{K}, rho::Real, eps_r::Real, mu_r::Real, T0::Real, alpha::Real,
        rho_thermal::Real, theta_max::Real, tan_delta::Real, sigma_solar::Real) where {K}
    values = promote(
        rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max, tan_delta, sigma_solar)
    T = promote_type(Float64, eltype(values))
    rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max,
    tan_delta, sigma_solar = convert.(T, values)
    K === :conductor || K === :insulator || K === :semicon ||
        throw(DomainError(K, "Material class :$K must be :conductor, :insulator or :semicon"))
    isnan(rho) && throw(DomainError(rho, "Material.rho must not be NaN"))
    rho > zero(rho) || throw(DomainError(rho, "Material.rho must be positive"))
    isfinite(eps_r) && eps_r >= zero(eps_r) ||
        throw(DomainError(eps_r, "Material.eps_r must be nonnegative and finite"))
    isfinite(mu_r) && mu_r > zero(mu_r) ||
        throw(DomainError(mu_r, "Material.mu_r must be positive and finite"))
    isfinite(T0) || throw(DomainError(T0, "Material.T0 must be finite"))
    isfinite(alpha) || throw(DomainError(alpha, "Material.alpha must be finite"))
    isfinite(rho_thermal) && rho_thermal >= zero(rho_thermal) ||
        throw(DomainError(rho_thermal, "Material.rho_thermal must be nonnegative and finite"))
    isfinite(theta_max) ||
        throw(DomainError(theta_max, "Material.theta_max must be finite"))
    isfinite(tan_delta) && tan_delta >= zero(tan_delta) ||
        throw(DomainError(tan_delta, "Material.tan_delta must be nonnegative and finite"))
    isfinite(sigma_solar) && sigma_solar >= zero(sigma_solar) ||
        throw(DomainError(sigma_solar, "Material.sigma_solar must be nonnegative and finite"))
    return Material{T, K}(
        rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max, tan_delta, sigma_solar)
end

"""
$(TYPEDSIGNATURES)

Construct the material of the class of the combination of two dielectrics, with the
properties `values` in the order of the fields of [`Material`](@ref). The combination of two
insulators is an insulator, and that of a semicon with an insulator or another semicon is a
semicon. A conductor is not combined with a dielectric, and the call has no method.
"""
function Material(::Material{<:Real, :insulator}, ::Material{<:Real, :insulator},
        values::Real...)
    return Material(Val(:insulator), values...)
end
function Material(::Union{Material{<:Real, :insulator}, Material{<:Real, :semicon}},
        ::Union{Material{<:Real, :insulator}, Material{<:Real, :semicon}}, values::Real...)
    return Material(Val(:semicon), values...)
end

"""
$(TYPEDSIGNATURES)

Construct a material of class `kind`. The arguments and keywords are the fields of
[`Material`](@ref).

# Returns

- A `Material{T, kind}`, where `T` is the type that the properties promote to with
  `Float64`.

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite. The
  resistivity alone can be infinite.
- Throws `DomainError` when the class is not `:conductor`, `:insulator` or `:semicon`.
"""
function Material(kind::Symbol, rho::Real, eps_r::Real = 1, mu_r::Real = 1, T0::Real = 20,
        alpha::Real = 0; rho_thermal::Real = 0, theta_max::Real = 90, tan_delta::Real = 0,
        sigma_solar::Real = 0)
    return Material(Val(kind), rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max,
        tan_delta, sigma_solar)
end

"""
$(TYPEDSIGNATURES)

Build the [`Material`](@ref) of class `kind` from its properties, given as keywords with the
names and defaults of the positional constructor.

# Returns

- A `Material{T, kind}`, where `T` is the type that the properties promote to with
  `Float64`.
"""
function material(;
        kind::Symbol, rho::Real, eps_r::Real = 1, mu_r::Real = 1, T0::Real = 20,
        alpha::Real = 0, rho_thermal::Real = 0, theta_max::Real = 90, tan_delta::Real = 0,
        sigma_solar::Real = 0)
    return Material(Val(kind), rho, eps_r, mu_r, T0, alpha, rho_thermal, theta_max,
        tan_delta, sigma_solar)
end

# A material maps field by field into its storing constructor, at the number type that `f`
# gives promoted with `Float64`. Its class is a parameter of its type and stays.
function Base.map(f, value::Material{T, K}) where {T, K}
    S = promote_type(Float64, typeof(f(zero(T))))
    return Material{S, K}(
        ntuple(i -> convert(S, f(getfield(value, i))), Val(fieldcount(Material)))...)
end

Base.eltype(::Material{T, K}) where {T, K} = T

function Base.convert(::Type{Material{T}}, material::Material{
        <:Real, K}) where {T <: Real, K}
    return Material{T, K}(convert(T, material.rho), convert(T, material.eps_r),
        convert(T, material.mu_r), convert(T, material.T0), convert(T, material.alpha),
        convert(T, material.rho_thermal), convert(T, material.theta_max),
        convert(T, material.tan_delta), convert(T, material.sigma_solar))
end

end
