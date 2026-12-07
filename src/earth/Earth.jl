"""
    LineCableModels.Earth

Describe the earth below the air as an ordered stack of layers, semi-infinite air first. A
model of the equivalent earth reduces those layers to one medium at each frequency.
"""
module Earth

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: select, validate

export EarthLayer, EquivalentEarthLayer, EarthModel, homogeneous, @layers

"""
$(TYPEDEF)

Store the static properties of one earth or air layer.

$(TYPEDFIELDS)
"""
struct EarthLayer{T <: Real}
    "Electrical resistivity \\[Ω·m\\]."
    rho::T
    "Relative permittivity, at least 1 where an earth model declares it \\[dimensionless\\]."
    eps_r::T
    "Relative permeability \\[dimensionless\\]."
    mu_r::T
    "Thickness, infinite for a semi-infinite layer \\[m\\]."
    thickness::T
    function EarthLayer{T}(rho::T, eps_r::T, mu_r::T, thickness::T) where {T <: Real}
        return validate(new{T}(rho, eps_r, mu_r, thickness))
    end
end

"""
$(TYPEDSIGNATURES)

Construct one layer in the type that its properties promote to with `Float64`. The arguments
are the fields of [`EarthLayer`](@ref).

# Errors

- Throws `DomainError` when `rho`, `mu_r` or `thickness` is not positive, or when `eps_r` or
  `mu_r` is not finite.
"""
function EarthLayer(rho::Real, eps_r::Real, mu_r::Real, thickness::Real)
    values = promote(rho, eps_r, mu_r, thickness)
    T = promote_type(Float64, eltype(values))
    return EarthLayer{T}(convert.(T, values)...)
end

"""
$(TYPEDSIGNATURES)

Construct one semi-infinite layer: its thickness is infinite in the type that its properties
promote to with `Float64`.
"""
function EarthLayer(rho::Real, eps_r::Real, mu_r::Real)
    values = promote(rho, eps_r, mu_r)
    T = promote_type(Float64, eltype(values))
    return EarthLayer{T}(convert.(T, values)..., T(Inf))
end

function Base.map(f, layer::EarthLayer)
    return EarthLayer(f(layer.rho), f(layer.eps_r), f(layer.mu_r), f(layer.thickness))
end

function Base.convert(::Type{EarthLayer{T}}, layer::EarthLayer) where {T <: Real}
    return EarthLayer{T}(convert(T, layer.rho), convert(T, layer.eps_r),
        convert(T, layer.mu_r), convert(T, layer.thickness))
end

function validate(layer::EarthLayer)
    isnan(layer.rho) && throw(DomainError(layer.rho, "EarthLayer.rho must not be NaN"))
    layer.rho > zero(layer.rho) ||
        throw(DomainError(layer.rho, "EarthLayer.rho must be positive"))
    isfinite(layer.eps_r) ||
        throw(DomainError(layer.eps_r, "EarthLayer.eps_r must be finite"))
    isfinite(layer.mu_r) && layer.mu_r > zero(layer.mu_r) ||
        throw(DomainError(layer.mu_r, "EarthLayer.mu_r must be positive and finite"))
    layer.thickness > zero(layer.thickness) ||
        throw(DomainError(layer.thickness, "EarthLayer.thickness must be positive"))
    return layer
end

# An option whose default is none takes an earth layer as it is.
select(::Tuple{}, layer::EarthLayer) = layer

"""
$(TYPEDEF)

Store the semi-infinite medium that a model of the formulation's slot `equivalent_earth`
computes for the earth layers at one frequency. A model computes it, and no user declares it.
Its resistivity can have any value except `NaN`, a negative or an infinite one included.

$(TYPEDFIELDS)
"""
struct EquivalentEarthLayer{T <: Real}
    "Electrical resistivity, negative where the equivalent conductivity is negative \\[Ω·m\\]."
    rho::T
    "Relative permittivity, negative where the layers are inductive \\[dimensionless\\]."
    eps_r::T
    "Relative permeability, as the deepest layer declares it \\[dimensionless\\]."
    mu_r::T
    function EquivalentEarthLayer{T}(rho::T, eps_r::T, mu_r::T) where {T <: Real}
        return validate(new{T}(rho, eps_r, mu_r))
    end
end

"""
$(TYPEDSIGNATURES)

Construct the medium in the type that its properties promote to with `Float64`. The arguments
are the fields of [`EquivalentEarthLayer`](@ref).

# Errors

- Throws `DomainError` when `rho` is `NaN`, when `eps_r` is not finite, or when `mu_r` is not
  positive and finite.
"""
function EquivalentEarthLayer(rho::Real, eps_r::Real, mu_r::Real)
    values = promote(rho, eps_r, mu_r)
    T = promote_type(Float64, eltype(values))
    return EquivalentEarthLayer{T}(convert.(T, values)...)
end

# The checks refuse only the values that break the formulas.
function validate(layer::EquivalentEarthLayer)
    isnan(layer.rho) &&
        throw(DomainError(layer.rho, "EquivalentEarthLayer.rho must not be NaN"))
    isfinite(layer.eps_r) ||
        throw(DomainError(layer.eps_r, "EquivalentEarthLayer.eps_r must be finite"))
    isfinite(layer.mu_r) && layer.mu_r > zero(layer.mu_r) ||
        throw(DomainError(layer.mu_r, "EquivalentEarthLayer.mu_r must be positive and finite"))
    return layer
end

"""
$(TYPEDEF)

Store an earth description: semi-infinite air above the earth layers, the last of them
semi-infinite.

$(TYPEDFIELDS)
"""
struct EarthModel{T <: Real, N}
    "Layers from the top down, semi-infinite air first."
    layers::NTuple{N, EarthLayer{T}}
    function EarthModel{T, N}(layers::NTuple{N, EarthLayer{T}}) where {T <: Real, N}
        return validate(new{T, N}(layers))
    end
end

"""
$(TYPEDSIGNATURES)

Construct an earth model from its layers, semi-infinite air first.

# Errors

- Throws `ArgumentError` unless the first layer is semi-infinite air, the last is semi-infinite
  and each layer between has a finite thickness.
- Throws `ArgumentError` when the relative permittivity of a layer is below 1.
"""
function EarthModel(layers::Tuple{EarthLayer{T}, Vararg{EarthLayer{T}}}) where {T <: Real}
    return EarthModel{T, length(layers)}(layers)
end

Base.map(f, model::EarthModel) = EarthModel(map.(f, model.layers))

Base.eltype(::EarthModel{T}) where {T} = T

function Base.convert(::Type{EarthModel{T}}, model::EarthModel) where {T <: Real}
    return EarthModel(map(layer -> convert(EarthLayer{T}, layer), model.layers))
end

"""
    @layers begin
        layers...
    end

Build an [`EarthModel`](@ref) from the layers of a block, from the top down: semi-infinite air
first, the last layer semi-infinite.

# Arguments

- `layers`: [`EarthLayer`](@ref)s, each on its own line of the block.

# Returns

- An [`EarthModel`](@ref).

# Examples

```jldoctest
earth = @layers begin
    EarthLayer(Inf, 1.0, 1.0)
    EarthLayer(100.0, 10.0, 1.0, 5.0)
    EarthLayer(1000.0, 10.0, 1.0)
end
@assert length(earth.layers) == 3
# output
```
"""
macro layers(block)
    layers = [esc(layer) for layer in block.args if !(layer isa LineNumberNode)]
    return :($EarthModel(($(layers...),)))
end

function validate(model::EarthModel)
    layers = model.layers
    length(layers) >= 2 || throw(ArgumentError(
        "EarthModel.layers must be air and at least one earth layer; received " *
        "$(length(layers)) layers"))
    air = first(layers)
    isinf(air.rho) && isinf(air.thickness) ||
        throw(ArgumentError("EarthModel.layers[1] must be semi-infinite air"))
    isinf(last(layers).thickness) ||
        throw(ArgumentError("EarthModel.layers[$(length(layers))] must be semi-infinite"))
    all(layer -> isfinite(layer.thickness), layers[2:(end - 1)]) || throw(ArgumentError(
        "EarthModel.layers between the air and the last layer must have a finite thickness"))
    for (k, layer) in enumerate(layers)
        layer.eps_r >= 1 || throw(ArgumentError(
            "EarthModel.layers[$k].eps_r must be at least 1; received $(layer.eps_r)"))
    end
    return model
end

"""
$(TYPEDSIGNATURES)

Build the [`EarthModel`](@ref) of semi-infinite air, of relative permittivity and permeability
1, above one semi-infinite earth layer.

# Keywords

- `rho`: electrical resistivity of the earth \\[Ω·m\\].
- `eps_r`: relative permittivity of the earth \\[dimensionless\\].
- `mu_r`: relative permeability of the earth \\[dimensionless\\].

# Returns

- An `EarthModel{T, 2}`, where `T` is the type that the earth's properties promote to with
  `Float64`.
"""
function homogeneous(; rho::Real, eps_r::Real = 1, mu_r::Real = 1)
    earth = EarthLayer(rho, eps_r, mu_r)
    T = eltype(earth.rho)
    return EarthModel((EarthLayer(T(Inf), one(T), one(T)), earth))
end

end
