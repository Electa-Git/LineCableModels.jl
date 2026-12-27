"""
    Formula(Val(:linear))

Resistivity of a conductor at its operating temperature, by the linear correction of its
value at the reference temperature [IEC60287](@cite).

The resistivity at the temperature ``\\theta`` is

```math
\\rho(\\theta) = \\rho_0 \\left[1 + \\alpha (\\theta - T_0)\\right],
```

where

- ``\\rho_0`` is the resistivity `ρ` of the material at the reference temperature
  \\[Ω·m\\],
- ``T_0`` is the reference temperature, the field `T₀` \\[°C\\],
- ``\\alpha`` is the temperature coefficient `α` \\[1/K\\], and
- ``\\theta`` is the conductor temperature \\[°C\\].

The relation holds within 150 K of ``T_0``, and an infinite resistivity is returned
unchanged. A computation throws a `DomainError` for a conductor whose factor in brackets is
nonpositive or nonfinite at the operating temperature. It warns for a temperature more than
150 K from `T₀`.

# Callables

`formula(electric, θ)` returns ``\\rho(\\theta)`` \\[Ω·m\\].

- `electric`: electrical properties of the conductor, an [`Electric`](@ref).
- `θ`: temperature of the conductor \\[°C\\].
"""
Formula(::Val{:linear})

defaults(::Type{Formula{:linear}}) = (;)
domain(::Formula{:linear}) = (Δθ = 0.0 .. 150.0,)

# The factor 1 + α (θ − T0) of each conductor at the operating temperature is positive and
# finite.
function validate(problem::LineParametersProblem, formula::Formula{:linear})
    materials = (region.material
    for design in problem.system.designs for region in regions(design))
    factors = [1 + material.electric.α * (problem.temperature - material.electric.T₀)
               for material in materials
               if material isa Material{eltype(problem.system), :conductor}]
    all(factor -> isfinite(factor) && factor > 0, factors) ||
        throw(DomainError(factors,
            "the factor 1 + α (θ − T0) of the linear relation must be positive and finite"))
    return problem
end

function (::Formula{:linear})((; ρ, α, T₀)::Electric{T}, θ::T) where {T <: Real}
    return isinf(ρ) ? ρ : ρ * (1 + α * (θ - T₀))
end
