"""
$(TYPEDEF)

Store a semi-infinite medium of the line at one frequency: the air, or the equivalent earth
computed for the layers by the model of the formulation's slot `equivalent_earth`. Its
admittivity and its impedivity, in the terms of Harrington [Harrington2001](@cite), and the
square of its propagation constant are

```math
\\hat{y} = \\frac{1}{\\rho} + s \\varepsilon_0 \\varepsilon_r, \\qquad
\\hat{z} = s \\mu_0 \\mu_r, \\qquad
\\gamma^2 = \\hat{z} \\hat{y},
```

where ``s = \\mathrm{j} 2 \\pi f`` is the complex frequency \\[1/s\\]. It is computed, never
declared by a user. Its resistivity can have any value except `NaN`, a negative or an
infinite one included.

$(TYPEDFIELDS)
"""
struct Medium{T <: Real}
    "Electrical resistivity, negative where the equivalent conductivity is negative \\[Ω·m\\]."
    ρ::T
    "Relative permittivity, negative where the layers are inductive \\[dimensionless\\]."
    εᵣ::T
    "Relative permeability, that of the deepest layer for the earth \\[dimensionless\\]."
    μᵣ::T
    "Admittivity \\[S/m\\]."
    ŷ::Complex{T}
    "Impedivity \\[Ω/m\\]."
    ẑ::Complex{T}
    "Square of the propagation constant \\[1/m²\\]."
    γ²::Complex{T}
    function Medium{T}(ρ::T, εᵣ::T, μᵣ::T, f::T) where {T <: Real}
        s = Complex{T}(im * (2T(π) * f))
        ŷ = admittivity(ρ, εᵣ, s)
        ẑ = s * (μ₀ * μᵣ)
        return new{T}(ρ, εᵣ, μᵣ, ŷ, ẑ, ẑ * ŷ)
    end
end

"""
$(TYPEDSIGNATURES)

Construct the medium at the frequency `f` \\[Hz\\] in the type that the arguments promote to
with `Float64`. The other arguments are the first fields of [`Medium`](@ref).

# Errors

- Throws `DomainError` when `ρ` is `NaN`, when `εᵣ` is not finite, or when `μᵣ` is not
  positive and finite.
"""
function Medium(ρ::Real, εᵣ::Real, μᵣ::Real, f::Real)
    values = promote(ρ, εᵣ, μᵣ, f)
    T = promote_type(Float64, eltype(values))
    medium = Medium{T}(convert.(T, values)...)
    # The checks refuse only the values that break the formulas.
    isnan(medium.ρ) && throw(DomainError(medium.ρ, "Medium.ρ must not be NaN"))
    isfinite(medium.εᵣ) ||
        throw(DomainError(medium.εᵣ, "Medium.εᵣ must be finite"))
    isfinite(medium.μᵣ) && medium.μᵣ > zero(medium.μᵣ) ||
        throw(DomainError(medium.μᵣ, "Medium.μᵣ must be positive and finite"))
    return medium
end
