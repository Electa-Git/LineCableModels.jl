"""
    Formula(Val(:martins2024); options...)

Mutual earth-return impedance and potential coefficient between a filament in the air and a
filament in the earth, in two homogeneous half-spaces, by the formulas of Martins-Britto and
coauthors [MartinsBritto2024](@cite).

With the medium numbering, admittivities, impedivities, decay parameters and spectral
denominators of [`Formula(::Val{:martins2026})`](@ref), the entries of the mixed pair are

```math
\\begin{aligned}
Z_{g,ij} = Z_{g,ji} &= \\frac{\\hat{z}_1 \\hat{z}_2}{\\pi} \\int_0^\\infty
    \\frac{e^{-a_1 h_a - a_2 h_g}}{\\Delta_{\\hat{z}}}
    \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda, \\\\
P_{g,ij} = P_{g,ji} &= \\frac{s}{\\pi} \\int_0^\\infty
    \\frac{\\hat{z}_1 a_1 + \\hat{z}_2 a_2}{\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}}
    e^{-a_1 h_a - a_2 h_g} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda, \\\\
\\kappa_t^2 &= \\hat{z}_t \\hat{y}_t - \\Gamma_x^2,
\\end{aligned}
```

where

- ``h_a > 0`` is the height of the conductor in the air \\[m\\],
- ``h_g > 0`` is the depth of the buried conductor \\[m\\],
- ``x_{ij} = |x_i - x_j|`` is the horizontal separation of the conductors \\[m\\], and
- ``\\Gamma_x`` is the longitudinal wavenumber, `sample.Γ` \\[1/m\\].

The formula includes the conduction and displacement currents and the material permeability
of both media. Only the entries of a mixed pair are given, and those of the pairs in the air
and in the earth are given by other formulas.

# Evaluation

The integrals are evaluated on the path of [`SommerfeldIntegral`](@ref), under the options
`integral` of [`integrate`](@ref). Each integral is written as a
[`SommerfeldIntegral`](@ref) with ``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = x_{ij}``.
Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| of ``Z_{g,ij}`` | 1 | 1 | ``\\Delta_{\\hat{z}}`` | ``(h_a, h_g)`` |
| of ``P_{g,ij}`` | 1 | ``\\hat{z}_1 a_1 + \\hat{z}_2 a_2`` | ``\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}`` | ``(h_a, h_g)`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.
- `Γ`: the prescribed longitudinal wavenumber, one value \\[1/m\\] or an
  [`EarthLayer`](@ref LineCableModels.Earth.EarthLayer) whose propagation constant at each
  frequency is the wavenumber. Default: none, `()`.

# Callables

`formula(Val(:Z), i, j, buffers, cables, sample, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\] and `formula(Val(:P), i, j, buffers, cables, sample, s)` an entry of
``\\mathbf P_g`` \\[m/F\\], with `i` the target conductor and `j` the source, in either
order of a mixed pair.
"""
Formula(::Val{:martins2024})

defaults(::Type{Formula{:martins2024}}) = (integral = integrate => :quad, Γ = ())
Γx(formula::Formula{:martins2024}) = formula.options.Γ
domain(::Formula{:martins2024}) = (;)

validate(formula::Formula{:martins2024}, ::typeof(impedance!)) = formula
validate(formula::Formula{:martins2024}, ::typeof(potential!)) = formula
function validate(formula::Formula{:martins2024}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(
        f::Formula{:martins2024}, cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

function (f::Formula{:martins2024})(::Val{:Z}, i, j, buffers, cables, sample, s)
    ẑ = map(medium -> medium.ẑ, sample.media)
    (; κ) = sample
    h_a = max(cables[i].y, cables[j].y)
    h_g = -min(cables[i].y, cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    section = f.options.integral
    # `1 / (ẑ₂ a₁ + ẑ₁ a₂)` over the height in the air and the depth in the earth
    J = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (d = ((ẑ[2], ẑ[1]),), h = (h_a, h_g))),
        section.method, section, buffers))
    return ẑ[1] * ẑ[2] / π * J
end

function (f::Formula{:martins2024})(::Val{:P}, i, j, buffers, cables, sample, s)
    ŷ = map(medium -> medium.ŷ, sample.media)
    ẑ = map(medium -> medium.ẑ, sample.media)
    (; κ) = sample
    h_a = max(cables[i].y, cables[j].y)
    h_g = -min(cables[i].y, cables[j].y)
    y = abs(cables[i].x - cables[j].x)
    # The forms of the magnetic and of the electric denominator in the roots.
    Δẑ, Δŷ = (ẑ[2], ẑ[1]), (ŷ[2], ŷ[1])
    section = f.options.integral
    # `(ẑ₁ a₁ + ẑ₂ a₂) / (Δẑ Δŷ)` over the height in the air and the depth in the earth
    P = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (n = (ẑ[1], ẑ[2]), d = (Δẑ, Δŷ), h = (h_a, h_g))),
        section.method, section, buffers))
    return s / π * P
end
