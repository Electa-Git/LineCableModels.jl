"""
    Formula(Val(:papadopoulos2010); options...)

Impedance and potential coefficients of conductors in the earth, by Papadopoulos and coauthors
[Papadopoulos2010](@cite), under the longitudinal constant of the earth,
``k_x^2 = \\omega^2 \\mu_2 \\varepsilon_0 \\varepsilon_{r,2}`` \\[1/m²\\]. The symbols are
``\\gamma_t^2 = s \\mu_t \\hat{y}_t`` and ``\\kappa_t^2 = \\gamma_t^2 + k_x^2`` \\[1/m²\\], and
``a_t = \\sqrt{\\lambda^2 + \\kappa_t^2}`` \\[1/m\\], the air ``t = 1`` and the earth ``t = 2``. Their equations
(5) and (6) give:

```math
\\begin{aligned}
\\Delta &= a_2 \\mu_0 + a_1 \\mu_2, \\\\
J_{ij} &= \\int_0^\\infty \\frac{\\mu_0}{\\Delta} e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda)
    \\, \\mathrm{d}\\lambda, \\\\
\\tilde P_{ij} &= \\int_0^\\infty \\frac{\\mu_0}{\\Delta}
    \\left[1 + \\frac{\\mu_2 a_2 (\\gamma_2^2 - \\gamma_1^2)}{a_2 \\gamma_1^2 \\mu_2 + a_1 \\gamma_2^2 \\mu_0}\\right]
    e^{-a_2 H_{ij}} \\cos(y_{ij} \\lambda) \\, \\mathrm{d}\\lambda, \\\\
\\Lambda_{ij} &= K_0(\\kappa_2 D_{ij}) - K_0(\\kappa_2 D'_{ij}), \\\\
Z_{g,ij} &= \\frac{s \\mu_2}{2 \\pi} (\\Lambda_{ij} + 2 J_{ij}), \\qquad
P_{g,ij} = \\frac{s}{2 \\pi \\hat{y}_2} (\\Lambda_{ij} + 2 \\tilde P_{ij}),
\\end{aligned}
```

where ``\\hat{y}_1 = s \\varepsilon_0 \\varepsilon_{r,1}`` and
``\\hat{y}_2 = 1 / \\rho_2 + s \\varepsilon_0 \\varepsilon_{r,2}`` \\[S/m\\], ``\\mu_1 = \\mu_0`` and
``\\mu_2 = \\mu_0 \\mu_{r,2}`` \\[H/m\\], and ``J_{ij}`` and ``\\tilde P_{ij}`` are in \\[dimensionless\\]. The
lengths are those of `Formula{:gary1976}`, with ``h_i`` the depth of the conductor. A diagonal
entry is evaluated at ``y_{ii} = r_i``, ``D_{ii} = r_i`` and
``D'_{ii} = \\sqrt{r_i^2 + 4 h_i^2}``, the substitution of Papadopoulos and coauthors.

The earth's displacement current cancels in ``\\kappa_2^2 = s \\mu_2 / \\rho_2``. Papadopoulos
and coauthors write the direct and image term as a spectral integral, and ``\\Lambda_{ij}`` is
its closed form. The integrals are evaluated on the path of [`SommerfeldIntegral`](@ref), under
the options `integral` of [`integrate`](@ref). Each cable is represented by a filament of its
exterior radius. At ``\\varepsilon_{r,2} = \\varepsilon_{r,1}`` for a nonmagnetic earth,
``a_1 = \\lambda``, and the integrand of ``\\tilde P_{ij}`` has a pole off the real axis near ``\\lambda = 0``.

The formula states each integral as a [`SommerfeldIntegral`](@ref) with
``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = y_{ij}``. Each term has these coefficients:

| Integral | ``c`` | ``N`` | ``D`` | ``h`` |
| --- | --- | --- | --- | --- |
| ``J_{ij}`` | ``\\mu_0`` | 1 | ``\\mu_2 a_1 + \\mu_0 a_2`` | ``(0, H_{ij})`` |
| ``\\tilde P_{ij}`` | ``\\mu_0 \\gamma_2^2`` | ``\\mu_0 a_1 + \\mu_2 a_2`` | ``(\\mu_2 a_1 + \\mu_0 a_2) (\\gamma_2^2 \\mu_0 a_1 + \\gamma_1^2 \\mu_2 a_2)`` | ``(0, H_{ij})`` |

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of
``\\mathbf Z_g`` \\[Ω/m\\] and `formula(Val(:P), i, j, buffers, input, media, s)` an
entry of ``\\mathbf P_g`` \\[m/F\\], with `i` the target and `j` the source, and `i == j`
the conductor itself. The entries read ``\\gamma_t^2`` and ``\\kappa_t`` of the frequency from
the block of the formula, which [`to_buffer!`](@ref) writes.
"""
Formula(::Val{:papadopoulos2010})

defaults(::Type{Formula{:papadopoulos2010}}) = (integral = integrate => :quad,)
domain(::Formula{:papadopoulos2010}) = (;)

validate(formula::Formula{:papadopoulos2010}, ::typeof(impedance!)) = formula
validate(formula::Formula{:papadopoulos2010}, ::typeof(potential!)) = formula
function validate(formula::Formula{:papadopoulos2010}, t::Int, s::Int)
    t > 1 && s > 1 || invoke(validate, Tuple{Formula, Int, Int}, formula, t, s)
    return formula
end

function initialize_buffers(f::Formula{:papadopoulos2010}, input::CoaxialInput{T},
        buffers) where {T}
    block = (γ² = Vector{Complex{T}}(undef, 2), κ = Vector{Complex{T}}(undef, 2))
    return initialize_buffers(SommerfeldIntegral, f.options.integral.method, T,
        merge(buffers, (papadopoulos2010 = block,)))
end

# The media of the frequency under the longitudinal constant of the earth: γ_t² and κ_t.
function to_buffer!(f::Formula{:papadopoulos2010}, buffers, input::CoaxialInput, media, s)
    block = from_buffer(f, buffers)
    μ₂ = μ₀ * media[2].mu_r
    k_x² = -s^2 * μ₂ * (ε₀ * media[2].eps_r)
    block.γ²[1] = s^2 * μ₀ * (ε₀ * media[1].eps_r)
    block.γ²[2] = s * μ₂ * buffers.earth.ŷ[2]
    block.κ[1] = sqrt(block.γ²[1] + k_x²)
    block.κ[2] = sqrt(block.γ²[2] + k_x²)
    return buffers
end

function Λ(::Formula{:papadopoulos2010}, κ, r, D, D′)
    besselk(0, κ * D) - besselk(0, κ * D′)
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:papadopoulos2010})(::Val{:Z}, i, j, buffers, input, media, s)
    (; κ) = from_buffer(f, buffers)
    μ₂ = μ₀ * media[2].mu_r
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    section = f.options.integral
    # `μ₀ / (μ₂ a₁ + μ₀ a₂)` over the depth in the earth
    J = first(integrate(
        SommerfeldIntegral(
            (κ[1], κ[2]), y, (c = μ₀, d = ((μ₂, μ₀),), h = (0, H))),
        section.method, section, buffers))
    return s * μ₂ / (2π) * (Λ(f, κ[2], input.radius[i], D, D′) + 2J)
end

# The diagonal takes y_ii = r_i, so that D_ii = r_i and D′_ii = hypot(r_i, 2h_i).
function (f::Formula{:papadopoulos2010})(::Val{:P}, i, j, buffers, input, media, s)
    (; γ², κ) = from_buffer(f, buffers)
    μ₂ = μ₀ * media[2].mu_r
    ŷ₂ = buffers.earth.ŷ[2]
    h_i = abs(input.y[i])
    h_j = abs(input.y[j])
    y = i == j ? input.radius[i] : abs(input.x[i] - input.x[j])
    H = h_i + h_j
    D = hypot(y, h_i - h_j)
    D′ = hypot(y, H)
    section = f.options.integral
    # `μ₀ γ₂² (μ₀ a₁ + μ₂ a₂) / ((μ₂ a₁ + μ₀ a₂) (γ₂² μ₀ a₁ + γ₁² μ₂ a₂))` over the depth
    P̃ = first(integrate(
        SommerfeldIntegral((κ[1], κ[2]), y,
            (c = μ₀ * γ²[2], n = (μ₀, μ₂),
                d = ((μ₂, μ₀), (γ²[2] * μ₀, γ²[1] * μ₂)), h = (0, H))),
        section.method, section, buffers))
    return s / (2π * ŷ₂) * (Λ(f, κ[2], input.radius[i], D, D′) + 2P̃)
end
