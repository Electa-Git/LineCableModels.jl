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
    rho::T
    "Relative permittivity, negative where the layers are inductive \\[dimensionless\\]."
    eps_r::T
    "Relative permeability, that of the deepest layer for the earth \\[dimensionless\\]."
    mu_r::T
    "Admittivity \\[S/m\\]."
    ŷ::Complex{T}
    "Impedivity \\[Ω/m\\]."
    ẑ::Complex{T}
    "Square of the propagation constant \\[1/m²\\]."
    γ²::Complex{T}
    function Medium{T}(rho::T, eps_r::T, mu_r::T, f::T) where {T <: Real}
        s = Complex{T}(im * (2 * π * f))
        ŷ = admittivity(rho, eps_r, s)
        ẑ = s * (μ₀ * mu_r)
        return new{T}(rho, eps_r, mu_r, ŷ, ẑ, ẑ * ŷ)
    end
end

"""
$(TYPEDSIGNATURES)

Construct the medium at the frequency `f` \\[Hz\\] in the type that the arguments promote to
with `Float64`. The other arguments are the first fields of [`Medium`](@ref).

# Errors

- Throws `DomainError` when `rho` is `NaN`, when `eps_r` is not finite, or when `mu_r` is not
  positive and finite.
"""
function Medium(rho::Real, eps_r::Real, mu_r::Real, f::Real)
    values = promote(rho, eps_r, mu_r, f)
    T = promote_type(Float64, eltype(values))
    medium = Medium{T}(convert.(T, values)...)
    # The checks refuse only the values that break the formulas.
    isnan(medium.rho) && throw(DomainError(medium.rho, "Medium.rho must not be NaN"))
    isfinite(medium.eps_r) ||
        throw(DomainError(medium.eps_r, "Medium.eps_r must be finite"))
    isfinite(medium.mu_r) && medium.mu_r > zero(medium.mu_r) ||
        throw(DomainError(medium.mu_r, "Medium.mu_r must be positive and finite"))
    return medium
end
