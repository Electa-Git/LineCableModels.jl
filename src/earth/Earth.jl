"""
    LineCableModels.Earth

Describe the earth below the air as an ordered stack of layers, semi-infinite air first.
Those layers are reduced to one medium at each frequency by a model of the equivalent earth.
"""
module Earth

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ..Commons: select
using ..Materials: Electric, Thermal

export EarthLayer, EarthModel, homogeneous, @layers

"""
$(TYPEDEF)

Store the electrical and the thermal properties of one earth or air layer, and its thickness.

$(TYPEDFIELDS)
"""
struct EarthLayer{T <: Real}
    "Electrical properties. In an earth model, the relative permittivity is at least 1."
    electric::Electric{T}
    "Thermal properties."
    thermal::Thermal{T}
    "Thickness, infinite for a semi-infinite layer \\[m\\]."
    thickness::T
    function EarthLayer{T}(electric::Electric{T}, thermal::Thermal{T},
            thickness::T) where {T <: Real}
        return new{T}(electric, thermal, thickness)
    end
end

"""
    EarthLayer(; electric, thermal = (;), thickness = Inf)

Construct one layer in the type that its properties promote to with `Float64`.

# Keywords

- `electric`: the keywords of [`Electric`](@ref) as a named tuple, such as
  `(; rho = 100, eps_r = 10)`, or the record of another layer.
- `thermal`: the keywords of [`Thermal`](@ref) as a named tuple, or the record of another
  layer. Default: `(;)`, by which each thermal property is `nothing`.
- `thickness`: thickness of the layer \\[m\\]. Default: `Inf`, for a semi-infinite layer.

# Errors

- Throws `DomainError` when a property is outside its physical domain or is not finite. The
  electrical resistivity alone can be infinite.
- Throws `DomainError` when the thickness is not positive.
"""
function EarthLayer(; electric, thermal = (;), thickness::Real = Inf)
    electric, thermal = convert(Electric, electric), convert(Thermal, thermal)
    T = promote_type(eltype(electric), eltype(thermal), typeof(thickness))
    layer = EarthLayer{T}(convert(Electric{T}, electric), convert(Thermal{T}, thermal),
        convert(T, thickness))
    layer.thickness > zero(layer.thickness) ||
        throw(DomainError(layer.thickness, "EarthLayer.thickness must be positive"))
    return layer
end

"""
$(TYPEDSIGNATURES)

Construct one layer from the keywords `rho`, `eps_r` and `mu_r` of [`Electric`](@ref) by
position, and its thickness \\[m\\].
"""
function EarthLayer(rho::Real, eps_r::Real, mu_r::Real, thickness::Real = Inf)
    # To be removed, as are the keywords `rho`, `eps_r` and `mu_r` of `homogeneous`.
    return EarthLayer(; electric = (; rho, eps_r, mu_r), thickness)
end

Base.eltype(::EarthLayer{T}) where {T} = T

function Base.convert(::Type{EarthLayer{T}}, layer::EarthLayer) where {T <: Real}
    return EarthLayer{T}(convert(Electric{T}, layer.electric),
        convert(Thermal{T}, layer.thermal), convert(T, layer.thickness))
end

# An option whose default is none takes an earth layer as it is.
select(::Tuple{}, layer::EarthLayer) = layer

"""
$(TYPEDEF)

Store an earth description: semi-infinite air above the earth layers, the last of them
semi-infinite.

$(TYPEDFIELDS)
"""
struct EarthModel{T <: Real, N}
    "Layers from the top down, semi-infinite air first."
    layers::NTuple{N, EarthLayer{T}}
    function EarthModel{T}(layers::NTuple{N, EarthLayer{T}}) where {T <: Real, N}
        return new{T, N}(layers)
    end
end

"""
$(TYPEDSIGNATURES)

Construct an earth model from its layers, semi-infinite air first, in the number type that
the layers promote to.

# Errors

- Throws `ArgumentError` unless the first layer is semi-infinite air, the last is semi-infinite
  and each layer between has a finite thickness.
- Throws `DomainError` when a layer below the air has an infinite electrical resistivity.
- Throws `DomainError` when the relative permittivity of a layer is below 1.
"""
function EarthModel(layers::Tuple{EarthLayer, Vararg{EarthLayer}})
    T = promote_type(map(eltype, layers)...)
    layers = map(layer -> convert(EarthLayer{T}, layer), layers)
    length(layers) >= 2 || throw(ArgumentError(
        "EarthModel.layers must be air and at least one earth layer; received " *
        "$(length(layers)) layers"))
    air = first(layers)
    isinf(air.electric.ρ) && isinf(air.thickness) ||
        throw(ArgumentError("EarthModel.layers[1] must be semi-infinite air"))
    isinf(last(layers).thickness) ||
        throw(ArgumentError("EarthModel.layers[$(length(layers))] must be semi-infinite"))
    all(layer -> isfinite(layer.thickness), layers[2:(end - 1)]) || throw(ArgumentError(
        "EarthModel.layers between the air and the last layer must have a finite thickness"))
    for (k, layer) in enumerate(layers)
        (; ρ, εᵣ) = layer.electric
        k == 1 || isfinite(ρ) ||
            throw(DomainError(
                ρ, "EarthModel.layers[$k].electric.rho must be finite below the air"))
        εᵣ >= 1 || throw(DomainError(
            εᵣ, "EarthModel.layers[$k].electric.eps_r must be at least 1"))
    end
    return EarthModel{T}(layers)
end

Base.eltype(::EarthModel{T}) where {T} = T

function Base.convert(::Type{EarthModel{T}}, model::EarthModel) where {T <: Real}
    return EarthModel{T}(map(layer -> convert(EarthLayer{T}, layer), model.layers))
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
    EarthLayer(electric = (; rho = Inf))
    EarthLayer(electric = (; rho = 100, eps_r = 10), thickness = 5)
    EarthLayer(electric = (; rho = 1000, eps_r = 10))
end
@assert length(earth.layers) == 3
# output
```
"""
macro layers(block)
    layers = [esc(layer) for layer in block.args if !(layer isa LineNumberNode)]
    return :($EarthModel(($(layers...),)))
end

"""
    homogeneous(; electric, thermal = (;))

Build the [`EarthModel`](@ref) of semi-infinite air, of relative permittivity and permeability
1 and without thermal properties, above one semi-infinite earth layer.

# Keywords

- `electric`: electrical properties of the earth, as in [`EarthLayer`](@ref). The keywords
  `rho`, `eps_r` and `mu_r` of [`Electric`](@ref) can also be given alone in its place, as in
  `homogeneous(rho = 100, eps_r = 10)`.
- `thermal`: thermal properties of the earth, as in [`EarthLayer`](@ref). Default: `(;)`.

# Returns

- An `EarthModel{T, 2}`, where `T` is the type that the earth's properties promote to with
  `Float64`.
"""
function homogeneous(; electric = nothing, thermal = (;), properties...)
    earth = electric === nothing ?
            EarthLayer(; electric = values(properties), thermal) :
            EarthLayer(; electric, thermal, properties...)
    return EarthModel((EarthLayer(; electric = (; rho = Inf)), earth))
end

end
