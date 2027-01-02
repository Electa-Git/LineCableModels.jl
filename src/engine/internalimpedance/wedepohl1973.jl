"""
    Formula(Val(:wedepohl1973))

Closed forms of the surface impedances of a thin tube and of a solid conductor, by Wedepohl
and Wilcox [Wedepohl1973](@cite).

The inner, outer and transfer impedances of a tube of inner radius ``r_\\mathrm{in}`` and
outer radius ``r_\\mathrm{ex}`` are equations (4) to (6) of [Wedepohl1973](@cite):

```math
\\begin{aligned}
z_\\mathrm{inner} &= \\frac{\\rho m}{2 \\pi r_\\mathrm{in}} \\coth(m \\Delta)
    - \\frac{\\rho}{2 \\pi r_\\mathrm{in} (r_\\mathrm{in} + r_\\mathrm{ex})}, \\\\
z_\\mathrm{outer} &= \\frac{\\rho m}{2 \\pi r_\\mathrm{ex}} \\coth(m \\Delta)
    + \\frac{\\rho}{2 \\pi r_\\mathrm{ex} (r_\\mathrm{in} + r_\\mathrm{ex})}, \\\\
z_\\mathrm{transfer} &= \\frac{\\rho m}{\\pi (r_\\mathrm{in} + r_\\mathrm{ex})
    \\sinh(m \\Delta)}, \\\\
\\Delta &= r_\\mathrm{ex} - r_\\mathrm{in}, \\qquad \\rho = 1 / \\hat{y}, \\qquad
m = \\sqrt{\\hat{z} \\hat{y}},
\\end{aligned}
```

where

- ``\\Delta`` is the thickness of the tube \\[m\\],
- ``\\rho`` is the resistivity of the conductor \\[Ω·m\\],
- ``m`` is the radial wavenumber \\[1/m\\],
- ``\\hat{y}`` is the admittivity of the conductor \\[S/m\\], and
- ``\\hat{z}`` is the impedivity of the conductor \\[Ω/m\\].

At zero frequency each of the three impedances equals the direct-current resistance of the
annulus. A solid conductor has no inner surface. Its inner and transfer impedances are zero,
and its outer impedance is equation (3) of [Wedepohl1973](@cite):

```math
z_\\mathrm{outer} = \\frac{\\rho m}{2 \\pi r_\\mathrm{ex}} \\coth(0.777 m r_\\mathrm{ex})
    + \\frac{0.356 \\rho}{\\pi r_\\mathrm{ex}^2}.
```

Wedepohl and Wilcox state good accuracy for ``\\Delta / (r_\\mathrm{in} + r_\\mathrm{ex}) < 1/8``,
and a computation warns for a thicker tube. The closed forms are those of a net current, at
order 0 alone, and the formula has no option `order`.

# Callables

`formula(shape, ŷ, ẑ)` returns the record `(; inner, outer, transfer)`, the impedances of the
inner and outer surfaces and the transfer impedance between them \\[Ω/m\\].

- `shape`: cross-section of the conductor, a [`Circular`](@ref LineCableModels.DataModel.Circular) for a
  solid conductor or a [`Tubular`](@ref LineCableModels.DataModel.Tubular), with its radii in \\[m\\].
- `ŷ`: admittivity of the conductor \\[S/m\\].
- `ẑ`: impedivity of the conductor \\[Ω/m\\].
"""
Formula(::Val{:wedepohl1973})

defaults(::Type{Formula{:wedepohl1973}}) = (;)
domain(::Formula{:wedepohl1973}) = (wall = 0.0 .. 0.125,)

function (::Formula{:wedepohl1973})(
        shape::Circular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    (; r) = shape
    ρ = inv(ŷ)
    m = sqrt(ẑ * ŷ)
    outer = (ρ * m / (2T(π) * r)) * coth(0.777 * m * r) + 0.356 * ρ / (π * r^2)
    return (inner = zero(outer), outer, transfer = zero(outer))
end

function (::Formula{:wedepohl1973})(
        shape::Tubular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    r_in, r_ex = shape.ri, shape.ro
    ρ = inv(ŷ)
    m = sqrt(ẑ * ŷ)
    Δ = r_ex - r_in
    inner = (ρ * m / (2T(π) * r_in)) * coth(m * Δ) -
            ρ / (2T(π) * r_in * (r_in + r_ex))
    outer = (ρ * m / (2T(π) * r_ex)) * coth(m * Δ) +
            ρ / (2T(π) * r_ex * (r_in + r_ex))
    transfer = (ρ * m / (π * (r_in + r_ex))) * csch(m * Δ)
    return (; inner, outer, transfer)
end
