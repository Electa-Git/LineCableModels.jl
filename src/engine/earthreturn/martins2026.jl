"""
    Formula(Val(:martins2026); options...)

Earth-return impedances and potential coefficients of cables in two homogeneous half-spaces,
from the field of each cable and its circumferential mean [MartinsBritto2026](@cite).

The air is medium 1, with ``y > 0``, and the earth is medium 2, with ``y < 0``. The fields
have the dependence ``e^{-\\Gamma_x \\ell}`` along the line, where ``\\ell`` is the axial
coordinate. Each cable is represented by a solid conductor bounded by its exterior
circumference, which lies wholly in one medium. The field of each conductor is that of one
axial line source, and the field on each circumference is represented by its circumferential
mean, the zeroth azimuthal harmonic. The formula contains the solutions of the underground
case [5437464](@cite) and of the mixed overhead and underground case
[MartinsBritto2024](@cite).

For each medium ``t``, the admittivity ``\\hat{y}_t`` \\[S/m\\], the impedivity
``\\hat{z}_t`` \\[Ω/m\\], the transverse wavenumber ``\\kappa_t`` \\[1/m\\], the vertical
decay parameter ``a_t`` \\[1/m\\] and the spectral denominators are

```math
\\begin{aligned}
\\hat{y}_t &= \\frac{1}{\\rho_t} + s \\varepsilon_0 \\varepsilon_{r,t}, \\qquad
\\hat{z}_t = s \\mu_0 \\mu_{r,t}, \\qquad
\\kappa_t^2 = \\hat{z}_t \\hat{y}_t - \\Gamma_x^2, \\qquad
a_t = \\sqrt{\\lambda^2 + \\kappa_t^2}, \\\\
\\Delta_{\\hat{z}} &= \\hat{z}_2 a_1 + \\hat{z}_1 a_2, \\qquad
\\Delta_{\\hat{y}} = \\hat{y}_2 a_1 + \\hat{y}_1 a_2, \\qquad
s = \\mathrm{j} 2 \\pi f,
\\end{aligned}
```

where

- ``s`` is the complex frequency \\[1/s\\],
- ``\\rho_t`` is the resistivity of medium ``t`` \\[Ω·m\\],
- ``\\varepsilon_{r,t}`` and ``\\mu_{r,t}`` are its relative permittivity and permeability
  \\[dimensionless\\],
- ``\\Gamma_x`` is the longitudinal wavenumber \\[1/m\\],
- ``\\lambda`` is the transverse Fourier variable \\[1/m\\], and
- ``\\varepsilon_0`` and ``\\mu_0`` are the constants [`ε₀`](@ref) and [`μ₀`](@ref).

At a prescribed ``\\Gamma_x``, ``\\kappa_t`` is the root with a nonnegative real part. At a
solved ``\\Gamma_x`` it is the root nearer in direction to that of the point before. The
root ``a_t`` is that of [`SommerfeldIntegral`](@ref).

In a coefficient ``ij``, ``i`` is the target conductor and ``j`` the source. Their
lengths are

```math
h_i = |y_i|, \\qquad x_{ij} = x_i - x_j, \\qquad
D'_{ij} = \\sqrt{x_{ij}^2 + (h_i + h_j)^2}, \\qquad D'_{ii} = 2 h_i,
```

where

- ``(x_i, y_i)`` is the center of conductor ``i`` \\[m\\],
- ``h_i`` is its distance to the interface and ``r_i`` its exterior radius \\[m\\],
- ``x_{ij}`` is the horizontal distance between the conductors \\[m\\],
- ``D_{ij}`` is the distance between the centers \\[m\\],
- ``D'_{ij}`` is the distance from conductor ``i`` to the image of conductor ``j`` \\[m\\],
  and
- ``t = m(i)`` is the medium of the target conductor, ``u = m(j)`` that of the source and
  ``\\bar u`` the other medium.

For conductors in the same medium, ``t = u``, the means of the direct and image fields and
the interface corrections are

```math
\\begin{aligned}
\\Lambda_{ii} &= K_0(\\kappa_u r_i) - I_0(\\kappa_u r_i) K_0(2 \\kappa_u h_i), \\qquad
\\Lambda_{ij} = I_0(\\kappa_u r_i)
    \\left[K_0(\\kappa_u D_{ij}) - K_0(\\kappa_u D'_{ij})\\right], \\\\
J_{ij} &= \\int_0^\\infty \\frac{\\hat{z}_{\\bar u}}{\\Delta_{\\hat{z}}}
    e^{-a_u (h_i + h_j)} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda, \\qquad
M_{ij} = \\int_0^\\infty
    \\frac{\\hat{y}_u (\\hat{z}_u a_u + \\hat{z}_{\\bar u} a_{\\bar u})}{\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}}
    e^{-a_u (h_i + h_j)} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda,
\\end{aligned}
```

where ``I_\\nu`` and ``K_\\nu`` are the modified Bessel functions of order ``\\nu``. The
axial vector-potential kernel ``\\widetilde L_{ij}`` \\[H/m\\] and the scalar-potential
kernel ``\\widetilde\\Phi_{ij}`` \\[m/F\\] are

```math
s \\widetilde L_{ij} = \\frac{\\hat{z}_u}{2 \\pi}
    \\left[\\Lambda_{ij} + 2 I_0(\\kappa_u r_i) J_{ij}\\right], \\qquad
\\widetilde\\Phi_{ij} = \\frac{s}{2 \\pi \\hat{y}_u}
    \\left[\\Lambda_{ij} + 2 I_0(\\kappa_u r_i) M_{ij}\\right]
```

for ``t = u``, and, from the transmitted fields,

```math
\\begin{aligned}
s \\widetilde L_{ij} &= \\frac{\\hat{z}_t \\hat{z}_u}{\\pi} I_0(\\kappa_t r_i) \\int_0^\\infty
    \\frac{e^{-a_t h_i - a_u h_j}}{\\Delta_{\\hat{z}}} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda, \\\\
\\widetilde\\Phi_{ij} &= \\frac{s}{\\pi} I_0(\\kappa_t r_i) \\int_0^\\infty
    \\frac{\\hat{z}_1 a_1 + \\hat{z}_2 a_2}{\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}}
    e^{-a_t h_i - a_u h_j} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda
\\end{aligned}
```

for ``t \\neq u``. The kernel ``\\widetilde K_{ij}`` \\[Ω/m\\], the negative mean axial
electric field at conductor ``i`` per source amplitude at conductor ``j``, is

```math
\\widetilde K_{ij} = s \\widetilde L_{ij} - \\frac{\\Gamma_x^2}{s} \\widetilde\\Phi_{ij}.
```

The voltage of a conductor is the circumferential mean of the integral of the vertical
electric field from infinite depth, in either medium. The source-normalized voltage
coefficients ``\\widetilde P_{ij}`` \\[m/F\\] of a conductor in the earth, and of a
conductor in the air referred to the interface below it, are

```math
\\begin{aligned}
\\widetilde P_{ij} &= \\delta_{tu} \\frac{s}{2 \\pi \\hat{y}_2} \\Lambda_{ij}
    + \\frac{s}{\\pi} I_0(\\kappa_2 r_i) \\int_0^\\infty \\frac{a_1}{a_2 \\Delta_{\\hat{y}}}
    e^{-a_2 h_i - a_u h_j} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda,
    & t &= 2, \\\\
\\widetilde P_{ij} &= \\delta_{tu} \\frac{s}{2 \\pi \\hat{y}_1} \\Lambda_{ij}
    + \\frac{s}{\\pi} \\int_0^\\infty \\frac{a_2}{a_1 \\Delta_{\\hat{y}}}
    \\left[I_0(\\kappa_1 r_i) e^{-a_1 h_i} - J_0(\\lambda r_i)\\right]
    e^{-a_u h_j} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda,
    & t &= 1,
\\end{aligned}
```

where ``\\delta`` is the Kronecker delta and ``J_0`` is the Bessel function of order zero,
by which the interface endpoint is averaged over the horizontal extent of the circumference.
For ``u = 1``, the integral of the line ``t = 1`` is ``-\\Theta_{ij} / \\hat{y}_1``, with
``\\Theta_{ij}`` the averaged interface correction of [MartinsBritto2026](@cite).

The voltage of a conductor in the air includes the voltage along the vertical below it, from
infinite depth to the interface, for a source in either medium [MartinsBritto2026](@cite):

```math
D_{ij} = \\frac{s}{\\pi} \\int_0^\\infty \\frac{a_1}{a_2 \\Delta_{\\hat{y}}} J_0(\\lambda r_i)
    e^{-a_u h_j} \\cos(\\lambda x_{ij}) \\, \\mathrm{d}\\lambda,
```

so that its coefficients at infinite depth are ``\\widetilde P_{ij} + D_{ij}``.

The enclosed currents follow from the complete field on the circumferences, with the
reflected and mutual fields, through the dimensionless current matrix ``\\mathbf T``, the
key `T` of the formula's block. The earth-return potential coefficients ``\\mathbf P_g``
\\[m/F\\] and impedances ``\\mathbf Z_g`` \\[Ω/m\\] follow from the elimination of the
source amplitudes:

```math
\\begin{aligned}
\\mathbf P_g &= \\widetilde{\\mathbf P} \\mathbf T^{-1}, \\qquad
\\mathbf Z_g = \\left(\\widetilde{\\mathbf K}
    + \\frac{\\Gamma_x^2}{s} \\widetilde{\\mathbf P}\\right) \\mathbf T^{-1}, \\\\
\\mathbf T &= \\mathbf W^{-1} - \\mathbf F \\widetilde{\\mathbf K}, \\qquad
W_{ii} = I_0(\\kappa_t r_i), \\qquad
F_{ii} = \\frac{2 \\pi \\hat{y}_t r_i I_1(\\kappa_t r_i)}{\\kappa_t I_0(\\kappa_t r_i)},
\\end{aligned}
```

where ``\\mathbf W`` \\[dimensionless\\] and ``\\mathbf F`` \\[m/Ω\\] are diagonal matrices.
The internal impedances of the conductors are in the impedance inside each cable, `Zin`, and
not in ``\\mathbf Z_g``.

# Evaluation

The admittivity ``\\hat{y}_t`` and the impedivity ``\\hat{z}_t`` of each medium are those of
`sample.media`, and its wavenumber ``\\kappa_t`` is that of `sample.κ`.
[`integrate`](@ref) evaluates the integrals along the complex path of each
[`SommerfeldIntegral`](@ref). The kernel ``\\widetilde\\Phi_{ij}``
contributes only for ``\\Gamma_x \\neq 0``. With ``\\xi = \\kappa_t r_i``, the ratio
``I_1(\\xi) / (\\xi I_0(\\xi))`` in ``F_{ii}`` is the series

```math
\\frac{I_1(\\xi)}{\\xi I_0(\\xi)} = \\frac{1}{2} - \\frac{\\xi^2}{16} + \\frac{\\xi^4}{96}
    - \\frac{11 \\xi^6}{6144}
```

for a nominal ``|\\xi| < 10^{-3}``. The direct and image terms are evaluated together for a
nominal ``|\\kappa_u D'_{ij}| < 0.5``, and their difference is ``\\ln(D'_{ij} / D_{ij})``
for ``\\kappa_u = 0``, with ``D_{ii} = r_i``. The implementation scales the column of each
source ``j`` by ``e^{|\\operatorname{Re} \\kappa_u r_j|}`` with exponentially scaled Bessel
functions, and the scaling cancels in ``\\mathbf P_g`` and ``\\mathbf Z_g``.

Each integral is written as a [`SommerfeldIntegral`](@ref) with
``\\kappa = (\\kappa_1, \\kappa_2)`` and ``y = |x_{ij}|``. The factor of a row multiplies
its integral, and each term has the coefficients of its row. The rows of
``\\widetilde P_{ij}`` at ``t = 1`` are the terms of one integral. The distance ``h`` of a
term lies in the medium named in its cell. With
``w_i = |\\operatorname{Re} \\kappa_{m(i)} r_i|``, the means ``I_0`` and ``I_0 - 1`` of a
row have the factor ``e^{-w_i}``. The value under the key `w` is added to the exponent, so
that each term has the factor ``e^{w_j}`` of its column.

| Quantity | Factor | ``c`` | ``N`` | ``D`` | ``h`` | Other keys |
| --- | --- | --- | --- | --- | --- | --- |
| ``s \\widetilde L_{ij}`` | ``I_0(\\kappa_t r_i) / \\pi`` | ``\\hat{z}_1 \\hat{z}_2`` | 1 | ``\\Delta_{\\hat{z}}`` | ``h_i`` in ``t``, ``h_j`` in ``u`` | ``w = w_i + w_j`` |
| ``\\widetilde\\Phi_{ij}`` | ``s I_0(\\kappa_t r_i) / \\pi`` | 1 | ``\\hat{z}_1 a_1 + \\hat{z}_2 a_2`` | ``\\Delta_{\\hat{z}} \\Delta_{\\hat{y}}`` | ``h_i`` in ``t``, ``h_j`` in ``u`` | ``w = w_i + w_j`` |
| ``\\widetilde P_{ij}``, ``t = 2`` | ``s I_0(\\kappa_2 r_i) / \\pi`` | 1 | ``a_1`` | ``a_2 \\Delta_{\\hat{y}}`` | ``h_i`` in ``t``, ``h_j`` in ``u`` | ``w = w_i + w_j`` |
| ``\\widetilde P_{ij}``, ``t = 1`` | ``s / \\pi`` | ``I_0(\\kappa_1 r_i) - 1`` | ``a_2`` | ``a_1 \\Delta_{\\hat{y}}`` | ``h_i`` in ``t``, ``h_j`` in ``u`` | ``w = w_i + w_j`` |
|  |  | ``-1`` | ``a_2`` | ``a_1 \\Delta_{\\hat{y}}`` | ``h_j`` in ``u`` | ``\\Delta h = (h_i, 0)``, ``w = w_j`` |
|  |  | ``-1`` | ``a_2`` | ``a_1 \\Delta_{\\hat{y}}`` | ``h_j`` in ``u`` | ``\\Delta r = r_i``, ``w = w_j`` |
| ``D_{ij}`` | ``s / \\pi`` | 1 | ``a_1`` | ``a_2 \\Delta_{\\hat{y}}`` | ``h_j`` in ``u`` | ``r = r_i``, ``w = w_j`` |

# Options

- `integral`: the integration method and its controls, those of [`integrate`](@ref).
  Default: `integrate => :quad`.
- `Γ`: the prescribed longitudinal wavenumber, one value \\[1/m\\] or an
  [`EarthLayer`](@ref LineCableModels.Earth.EarthLayer) whose propagation constant at each
  frequency is the wavenumber. Default: none, `()`.

# Callables

The entries are computed from the block of the formula, with `i` the target conductor and
`j` the source, and `i == j` the conductor itself:

- `formula(Val(:Z), i, j, buffers, cables, sample, s)`: an entry of ``\\mathbf Z_g``
  \\[Ω/m\\].
- `formula(Val(:P), i, j, buffers, cables, sample, s)`: an entry of ``\\mathbf P_g``
  \\[m/F\\].
"""
Formula(::Val{:martins2026})

"""
$(TYPEDSIGNATURES)

Return the declared options of the earth-return formula `Formula{:martins2026}`.

# Arguments

- `Formula{:martins2026}`: earth-return formula type.

# Returns

- `integral`: the default integration selection, `integrate => :quad`.
- `Γ`: the prescribed longitudinal wavenumber: one value \\[1/m\\], or an `EarthLayer` whose
  propagation constant at each frequency is the wavenumber. Default: none, `()`.
"""
function defaults(::Type{Formula{:martins2026}})
    return (integral = integrate => :quad, Γ = ())
end
Γx(formula::Formula{:martins2026}) = formula.options.Γ

"""
$(TYPEDSIGNATURES)

Check that each outer cable circumference lies strictly within one medium. The
circumference-current formula holds for an outer radius smaller than the distance from the
cable center to the interface.

# Arguments

- `problem`: cable geometry and earth model.
- `formula`: earth-return formula `Formula{:martins2026}` applied to the problem.

# Returns

- `problem`, unchanged.

# Errors

- Throws `DomainError` for a cable whose outer circumference touches or crosses the
  interface.
"""
function validate(problem::LineParametersProblem, formula::Formula{:martins2026})
    system = problem.system
    for (k, design) in enumerate(system.designs)
        y, R = system.placements[k].y, far(boundary(design))::eltype(system)
        R < abs(y) || throw(DomainError((y, R),
            "the formula :martins2026 needs the cable $k of $(system.id) in one medium: its " *
            "outer radius $R m reaches the interface $(abs(y)) m from its center"))
    end
    return problem
end

# The formula gives both earth-return quantities.
validate(formula::Formula{:martins2026}, ::typeof(impedance!)) = formula
validate(formula::Formula{:martins2026}, ::typeof(potential!)) = formula
validate(formula::Formula{:martins2026}, ::Int, ::Int) = formula

"""
$(TYPEDSIGNATURES)

Allocate cable matrices and state vectors under `martins2026`, then add the integral arrays for
the selected quadrature method.

# Arguments

- `formula`: earth-return formula `Formula{:martins2026}` with integration controls.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `buffers`: computation arrays already allocated.

# Returns

- `buffers` extended with the `martins2026` and `integral` blocks. [`evaluate!`](@ref) fills the
  `martins2026` arrays at each sample.
"""
function initialize_buffers(formula::Formula{:martins2026},
        cables::Vector{<:NamedTuple{<:Any, <:Tuple{T, Vararg}}},
        buffers) where {T}
    c = length(cables)
    block = (K̃ = Matrix{Complex{T}}(undef, c, c),
        P̃ = Matrix{Complex{T}}(undef, c, c),
        T = Matrix{Complex{T}}(undef, c, c),
        Zg = Matrix{Complex{T}}(undef, c, c),
        Pg = Matrix{Complex{T}}(undef, c, c),
        factor = Matrix{Complex{T}}(undef, c, c),
        rhs = Matrix{Complex{T}}(undef, c, c),
        pivots = Vector{BlasInt}(undef, c),
        Λ = Matrix{Complex{T}}(undef, c, c),
        ξ = Vector{Complex{T}}(undef, c),
        W = Vector{Complex{T}}(undef, c),
        F = Vector{Complex{T}}(undef, c),
        i0minus = Vector{Complex{T}}(undef, c),
        scaling = Vector{T}(undef, c))
    return initialize_buffers(SommerfeldIntegral, formula.options.integral.method, T,
        merge(buffers, (martins2026 = block,)))
end

"""
$(TYPEDSIGNATURES)

Write the earth-return term of the modal equation of the cables by the formula
`Formula{:martins2026}` into `M`, at the `sample`. The term is
``\\tilde{\\mathbf K} \\mathbf T^{-1}``, the negative mean axial electric field on the outer
circumference of each cable per unit current of each cable. Its equations are in the
docstring of [`Formula(::Val{:martins2026})`](@ref). The term contains no voltage. The state
of each cable, the direct and image term ``\\Lambda_{ij}`` of each pair,
``\\tilde{\\mathbf K}`` and ``\\mathbf T`` are stored in `buffers.martins2026`, from which
they are read by the fill of the formula.

# Arguments

- `f`: earth-return formula `Formula{:martins2026}` with integration controls.
- `M`: destination of the order of the cables \\[Ω/m\\].
- `buffers`: computation arrays with the blocks `integral` and `martins2026`.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].

# Returns

- `M`, with ``\\tilde{\\mathbf K} \\mathbf T^{-1}`` \\[Ω/m\\].

# Errors

- Throws `DomainError` for a nonfinite integral, or a spectral path whose geometric weight
  grows.
"""
function modal!(f::Formula{:martins2026}, M, buffers, cables, sample, s)
    block = buffers.martins2026
    section = f.options.integral
    (; Γ, κ) = sample
    # The medium state of the air and of the earth.
    ŷ = map(medium -> medium.ŷ, sample.media)
    ẑ = map(medium -> medium.ẑ, sample.media)
    # The magnetic and electric denominators in the roots.
    Δẑ, Δŷ = (ẑ[2], ẑ[1]), (ŷ[2], ŷ[1])
    # The state of each cable.
    for i in eachindex(cables)
        t = min(cables[i].earth_layer, 2)
        ξ = κ[t] * cables[i].radius
        block.ξ[i] = ξ
        block.scaling[i] = abs(real(ξ))
        block.W[i] = besselix(0, ξ)
        block.F[i] = 2 * (one(s) * π) * ŷ[t] * cables[i].radius^2 *
                     (if abs(nominal(ξ)) < 1e-3
                         begin
                             x2 = ξ * ξ
                             one(ξ) / 2 - x2 / 16 + x2 * x2 / 96 - 11x2^3 / 6144
                         end
                     else
                         besselix(1, ξ) / (ξ * besselix(0, ξ))
                     end)
        # I₀(ξ) − 1 scaled as W, without the cancellation of the difference near ξ = 0.
        block.i0minus[i] = abs(nominal(ξ)) > 0.5 ? block.W[i] - exp(-block.scaling[i]) :
                           i0m1(ξ) * exp(-block.scaling[i])
    end
    πT = one(s) * π
    for j in eachindex(cables), i in eachindex(cables)

        t = min(cables[i].earth_layer, 2)
        u = min(cables[j].earth_layer, 2)
        h_i = abs(cables[i].y)
        h_j = abs(cables[j].y)
        r = cables[i].radius
        y = abs(cables[i].x - cables[j].x)
        # The vertical distance of a term in each medium, from the source to the target
        # conductor.
        h_ts = ntuple(m -> (m == t) * h_i + (m == u) * h_j, 2)
        w = block.scaling[i] + block.scaling[j]
        # The direct and image term of two cables in one medium, averaged over the
        # circumference of the target conductor and scaled as the source column.
        Λ_ij = if t == u
            D = hypot(cables[i].x - cables[j].x, cables[i].y - cables[j].y)
            D′ = hypot(cables[i].x - cables[j].x, h_i + h_j)
            exp(block.scaling[j]) * Λ(f, κ[t], r, D, D′)
        else
            zero(s)
        end
        block.Λ[i, j] = Λ_ij
        # `ẑ₁ ẑ₂ / Δẑ` from the source to the target conductor
        sL̃ = block.W[i] / πT *
              first(integrate(
            SommerfeldIntegral(κ, y, (c = ẑ[1] * ẑ[2], d = (Δẑ,), h = h_ts, w)),
            section.method, section, buffers))
        t == u && (sL̃ += ẑ[t] / (2πT) * Λ_ij)
        Φ̃ = zero(sL̃)
        if !iszero(Γ)
            # `(ẑ₁ a₁ + ẑ₂ a₂) / (Δẑ Δŷ)` from the source to the target conductor
            Φ̃ = s / πT * block.W[i] *
                 first(integrate(
                     SommerfeldIntegral(
                         κ, y, (n = (ẑ[1], ẑ[2]), d = (Δẑ, Δŷ), h = h_ts, w)),
                     section.method, section, buffers))
            t == u && (Φ̃ += s / (2πT * ŷ[t]) * Λ_ij)
        end
        K̃_ij = sL̃ - Γ^2 / s * Φ̃
        block.K̃[i, j] = K̃_ij
        block.T[i, j] = (i == j ? inv(block.W[i]) : zero(K̃_ij)) - block.F[i] * K̃_ij
    end
    # The currents close on the circumferences.
    copyto!(block.factor, transpose(block.T))
    factor = factorize!(block.factor, block.pivots)
    copyto!(block.rhs, transpose(block.K̃))
    ldiv!(factor, block.rhs)
    copyto!(M, transpose(block.rhs))
    return M
end

"""
$(TYPEDSIGNATURES)

Compute the earth-return impedances and potential coefficients of the cables at a sample by
the formula `Formula{:martins2026}`, whose equations are in the docstring of
[`Formula(::Val{:martins2026})`](@ref). The fill writes the term of the modal equation by [`modal!`](@ref) into `martins2026.Zg` first,
then the potential coefficients into `martins2026.Pg`. The voltage reference is added to the
impedance entry. The results and the shared state of the two quantities are stored in
`buffers.martins2026`, from which the entries are read.

# Arguments

- `f`: earth-return formula `Formula{:martins2026}` with integration controls.
- `buffers`: computation arrays with the blocks `integral` and `martins2026`.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].

# Returns

- `buffers`, with `martins2026.Zg`, the term ``\\tilde{\\mathbf K} \\mathbf T^{-1}``
  \\[Ω/m\\], `martins2026.Pg` \\[m/F\\], and their shared state filled.

# Errors

- Throws `DomainError` for a nonfinite integral, or a spectral path whose geometric weight
  grows.
"""
function evaluate!(f::Formula{:martins2026}, buffers, cables,
        sample::NamedTuple, s)
    block = buffers.martins2026
    section = f.options.integral
    modal!(f, block.Zg, buffers, cables, sample, s)
    # The medium state of the air and of the earth.
    ŷ = map(medium -> medium.ŷ, sample.media)
    (; κ) = sample
    # The forms of the two roots and the electric denominators in the roots.
    a₁, a₂ = (1, 0), (0, 1)
    Δŷ = (ŷ[2], ŷ[1])
    πT = one(s) * π
    for j in eachindex(cables), i in eachindex(cables)

        t = min(cables[i].earth_layer, 2)
        u = min(cables[j].earth_layer, 2)
        h_i = abs(cables[i].y)
        h_j = abs(cables[j].y)
        r = cables[i].radius
        y = abs(cables[i].x - cables[j].x)
        # The vertical distance of a term in each medium: from the source to the target
        # conductor, and from the source to the interface.
        h_ts = ntuple(m -> (m == t) * h_i + (m == u) * h_j, 2)
        h_s = ntuple(m -> (m == u) * h_j, 2)
        w = block.scaling[i] + block.scaling[j]
        P̃_ij = if t == 1
            # The potential of the target conductor in the air to the interface,
            # `a₂ / (a₁ Δŷ)` in three terms. The first has the mean I₀ − 1 at the target
            # conductor. The second is the vertical from the interface to the target
            # conductor, and the third has the mean J₀ − 1 at the interface.
            s / πT * first(integrate(
                SommerfeldIntegral(κ, y,
                    (c = block.i0minus[i], n = a₂, d = (a₁, Δŷ), h = h_ts, w),
                    (c = -1, n = a₂, d = (a₁, Δŷ), h = h_s, Δh = (h_i, 0),
                        w = block.scaling[j]),
                    (c = -1, n = a₂, d = (a₁, Δŷ), h = h_s, Δr = r, w = block.scaling[j])),
                section.method, section, buffers))
        else
            # `a₁ / (a₂ Δŷ)` from the source to the target conductor
            s / πT * block.W[i] *
            first(integrate(
                SommerfeldIntegral(κ, y, (n = a₁, d = (a₂, Δŷ), h = h_ts, w)),
                section.method, section, buffers))
        end
        t == u && (P̃_ij += s / (2πT * ŷ[t]) * block.Λ[i, j])
        # A target conductor in the air adds the voltage of the vertical below it, from
        # infinite depth to the interface: `a₁ / (a₂ Δŷ)` with the mean J₀. Every voltage
        # refers to that depth.
        if t == 1
            P̃_ij += s / πT * first(integrate(
                SommerfeldIntegral(
                    κ, y, (n = a₁, d = (a₂, Δŷ), h = h_s, r, w = block.scaling[j])),
                section.method, section, buffers))
        end
        block.P̃[i, j] = P̃_ij
    end
    # The voltages close on the circumferences with the currents of the term.
    copyto!(block.factor, transpose(block.T))
    factor = factorize!(block.factor, block.pivots)
    copyto!(block.rhs, transpose(block.P̃))
    ldiv!(factor, block.rhs)
    copyto!(block.Pg, transpose(block.rhs))
    return buffers
end

function (f::Formula{:martins2026})(::Val{:Z}, i, j, buffers, cables, sample, s)
    block = buffers.martins2026
    return block.Zg[i, j] + sample.Γ^2 / s * block.Pg[i, j]
end

function (f::Formula{:martins2026})(::Val{:P}, i, j, buffers, cables, sample, s)
    buffers.martins2026.Pg[i, j]
end
