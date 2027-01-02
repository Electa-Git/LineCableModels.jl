"""
    Formula(Val(:ametani1980))

Magnetic term of the series impedance across an annular dielectric layer, from the field
between its radii [Ametani1980, Ametani2015b](@cite).

The term of a layer of inner radius ``r_\\mathrm{in}`` and outer radius ``r_\\mathrm{ex}``
is

```math
z = \\frac{\\hat{z}}{2 \\pi} \\ln \\frac{r_\\mathrm{ex}}{r_\\mathrm{in}},
```

where

- ``\\hat{z}`` is the impedivity of the layer \\[Ω/m\\], and
- ``r_\\mathrm{in}`` and ``r_\\mathrm{ex}`` are the inner and outer radii of the layer
  \\[m\\].

A dielectric that fills a circle has no term, because no current lies inside it.

# Callables

`formula(shape, ŷ, ẑ, s)` returns ``z`` \\[Ω/m\\].

- `shape`: cross-section of the layer, a [`Tubular`](@ref LineCableModels.DataModel.Tubular), or a
  [`Circular`](@ref LineCableModels.DataModel.Circular) for a dielectric without a bore, with its radii in
  \\[m\\].
- `ŷ`: admittivity of the layer \\[S/m\\], of which ``z`` is independent.
- `ẑ`: impedivity of the layer \\[Ω/m\\].
- `s`: complex frequency \\[1/s\\], of which ``z`` is independent beyond ``\\hat{z}``.
"""
Formula(::Val{:ametani1980})

defaults(::Type{Formula{:ametani1980}}) = (;)

function (::Formula{:ametani1980})(
        ::Circular{T}, ŷ::Complex{T}, ẑ::Complex{T}, s::Complex{T}) where {T <: Real}
    return zero(ẑ)
end
function (::Formula{:ametani1980})(
        shape::Tubular{T}, ŷ::Complex{T}, ẑ::Complex{T}, s::Complex{T}) where {T <: Real}
    return ẑ / 2T(π) * log(shape.ro / shape.ri)
end
