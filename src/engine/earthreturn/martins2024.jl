"""
    Formula(Val(:martins2024); options...)

Mutual impedance and potential coefficient between a filament in the air and a
filament in the earth, in two homogeneous half-spaces, by Martins-Britto et al.
[MartinsBritto2024](@cite). With the medium numbering, admittivities, impedivities,
decay parameters and spectral denominators of `Formula{:martins2026}`:

```math
\\begin{aligned}
Z_{g,ij} = Z_{g,ji} &= \\frac{\\hat{z}_1 \\hat{z}_2}{\\pi} \\int_0^\\infty
    \\frac{e^{-a_1 h_a - a_2 h_g}}{\\Delta_{\\hat{z}}}
    \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda, \\\\
P_{g,ij} = P_{g,ji} &= \\frac{s}{\\pi} \\int_0^\\infty
    \\frac{\\hat{z}_1 a_1 + \\hat{z}_2 a_2}{\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}}
    e^{-a_1 h_a - a_2 h_g} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda,
\\end{aligned}
```

where ``h_a > 0`` is the height of the conductor in the air, ``h_g > 0`` the depth of the
buried conductor and ``x_{ij} = |x_i - x_j|`` their horizontal separation \\[m\\]. The
formula includes the conduction and displacement currents and the material permeability of
both media. The longitudinal wavenumber ``\\Gamma_x`` is `buffers.Γx[]`, with
``\\kappa_t^2 = \\hat{z}_t \\hat{y}_t - \\Gamma_x^2``. The formula gives the entries of a
mixed pair alone, and other formulas give those of the pairs in the air and in the earth.
The integrals use the path of [`SommerfeldIntegral`](@ref) and the `integral` options of
[`integrate`](@ref).

The formula states each integral as a [`SommerfeldIntegral`](@ref) with
``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = x_{ij}``. Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| of ``Z_{g,ij}`` | 1 | 1 | ``\\Delta_{\\hat{z}}`` | ``(h_a, h_g)`` |
| of ``P_{g,ij}`` | 1 | ``\\hat{z}_1 a_1 + \\hat{z}_2 a_2`` | ``\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}`` | ``(h_a, h_g)`` |

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g``
\\[Ω/m\\] and `formula(Val(:P), i, j, buffers, input, media, s)` an entry of
``\\mathbf P_g`` \\[m/F\\], with `i` the target and `j` the source, in either order of a mixed pair.
"""
Formula(::Val{:martins2024})

defaults(::Type{Formula{:martins2024}}) = (integral = integrate => :quad, Γ = ())
source_wavenumber(formula::Formula{:martins2024}) = formula.options.Γ
domain(::Formula{:martins2024}) = (;)

validate(formula::Formula{:martins2024}, ::typeof(impedance!)) = formula
validate(formula::Formula{:martins2024}, ::typeof(potential!)) = formula
function validate(formula::Formula{:martins2024}, t::Int, s::Int)
    (t == 1) != (s == 1) || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:martins2024}, input::CoaxialInput{T},
        buffers) where {T}
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T, buffers)
end

function (f::Formula{:martins2024})(::Val{:Z}, i, j, buffers, input, media, s)
    (; ẑ, κ) = buffers.earth
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
    section = f.options.integral
    # `1 / (ẑ₂ a₁ + ẑ₁ a₂)` over the height in the air and the depth in the earth
    J = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (d = ((ẑ[2], ẑ[1]),), h = (h_a, h_g))),
        section.method, section, buffers))
    return ẑ[1] * ẑ[2] / π * J
end

function (f::Formula{:martins2024})(::Val{:P}, i, j, buffers, input, media, s)
    (; ŷ, ẑ, κ) = buffers.earth
    h_a = max(input.y[i], input.y[j])
    h_g = -min(input.y[i], input.y[j])
    y = abs(input.x[i] - input.x[j])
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
