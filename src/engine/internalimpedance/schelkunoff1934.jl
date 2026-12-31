"""
    Formula(Val(:schelkunoff1934); options...)

Surface impedances of a homogeneous tubular conductor, from the cylindrical solution of the
field in the metal [Schelkunoff1934](@cite).

The inner, outer and transfer impedances of a tube of inner radius ``r_\\mathrm{in}`` and
outer radius ``r_\\mathrm{ex}`` are

```math
\\begin{aligned}
z_\\mathrm{inner} &= \\frac{\\hat{z}}{2 \\pi w_\\mathrm{in}}
    \\frac{I_0(w_\\mathrm{in}) K_1(w_\\mathrm{ex}) + K_0(w_\\mathrm{in})
      I_1(w_\\mathrm{ex})}{D}, \\\\
z_\\mathrm{outer} &= \\frac{\\hat{z}}{2 \\pi w_\\mathrm{ex}}
    \\frac{I_0(w_\\mathrm{ex}) K_1(w_\\mathrm{in}) + K_0(w_\\mathrm{ex})
      I_1(w_\\mathrm{in})}{D}, \\\\
z_\\mathrm{transfer} &= \\frac{1}{2 \\pi r_\\mathrm{in} r_\\mathrm{ex} \\hat{y} D}, \\\\
D &= I_1(w_\\mathrm{ex}) K_1(w_\\mathrm{in}) - I_1(w_\\mathrm{in}) K_1(w_\\mathrm{ex}), \\qquad
w = m r, \\qquad m = \\sqrt{\\hat{z} \\hat{y}},
\\end{aligned}
```

where

- ``I_\\nu`` and ``K_\\nu`` are the modified Bessel functions of order ``\\nu``,
- ``r`` is the radius ``r_\\mathrm{in}`` or ``r_\\mathrm{ex}`` at which ``w`` is evaluated \\[m\\],
- ``m`` is the radial wavenumber \\[1/m\\],
- ``\\hat{y}`` is the admittivity of the conductor \\[S/m\\], and
- ``\\hat{z}`` is the impedivity of the conductor \\[Ω/m\\].

A solid conductor has no inner surface. Its inner and transfer impedances are zero, and its
outer impedance is

```math
z_\\mathrm{outer} = \\frac{\\hat{z}}{2 \\pi w_\\mathrm{ex}}
    \\frac{I_0(w_\\mathrm{ex})}{I_1(w_\\mathrm{ex})}.
```

# Harmonic orders

At a harmonic order ``n``, the field varies around the axis of the conductor as
``\\cos n\\varphi`` or ``\\sin n\\varphi``. The impedances relate the axial electric field
``E`` to ``J = 2\\pi r H_\\varphi`` at the two surfaces:

```math
\\begin{aligned}
E(r_\\mathrm{in}) &= -z_\\mathrm{inner} J_\\mathrm{in} + z_\\mathrm{transfer} J_\\mathrm{ex}, \\\\
E(r_\\mathrm{ex}) &= -z_\\mathrm{transfer} J_\\mathrm{in} + z_\\mathrm{outer} J_\\mathrm{ex}.
\\end{aligned}
```

At ``n = 0``, ``J_\\mathrm{in}`` and ``J_\\mathrm{ex}`` are the currents inside the radii
``r_\\mathrm{in}`` and ``r_\\mathrm{ex}``, and the impedances are those above. Above order 0,
the impedances of a finite wall are the solution of the boundary-value problem of equations
(5) and (6) of [Kane1995](@cite), and the outer impedance of a solid conductor is that of
[Schelkunoff1934](@cite):

```math
\\begin{aligned}
z_\\mathrm{inner} &= \\frac{\\hat{z}}{2 \\pi w_\\mathrm{in}}
    \\frac{K_n(w_\\mathrm{in}) I_n'(w_\\mathrm{ex})
    - I_n(w_\\mathrm{in}) K_n'(w_\\mathrm{ex})}{D_n}, \\\\
z_\\mathrm{outer} &= \\frac{\\hat{z}}{2 \\pi w_\\mathrm{ex}}
    \\frac{I_n'(w_\\mathrm{in}) K_n(w_\\mathrm{ex})
    - K_n'(w_\\mathrm{in}) I_n(w_\\mathrm{ex})}{D_n}, \\\\
z_\\mathrm{transfer} &= \\frac{\\hat{z}}{2 \\pi w_\\mathrm{in} w_\\mathrm{ex} D_n}, \\\\
z_\\mathrm{outer}\\big|_{r_\\mathrm{in}=0} &= \\frac{\\hat{z}}{2 \\pi}
    \\frac{I_n(w_\\mathrm{ex})}{w_\\mathrm{ex} I_n'(w_\\mathrm{ex})}, \\\\
D_n &= I_n'(w_\\mathrm{in}) K_n'(w_\\mathrm{ex}) - K_n'(w_\\mathrm{in}) I_n'(w_\\mathrm{ex}),
\\end{aligned}
```

where the primes denote derivatives with respect to the argument.

# Evaluation

The Bessel functions are evaluated in their exponentially scaled form, at the orders 0 and 1
alone. The impedances at a higher order are computed from the ratios of consecutive
orders,

```math
\\alpha_k(w) = \\frac{w I_{k-1}(w)}{I_k(w)}, \\qquad
\\beta_k(w) = \\frac{w K_{k-1}(w)}{K_k(w)},
```

computed by the recurrences ``\\alpha_k = 2k + w^2/\\alpha_{k+1}``, backward from
``\\alpha_N = 2N`` with ``N = n + \\lceil |w_\\mathrm{ex}| \\rceil + 80`` at the nominal value
of ``|w_\\mathrm{ex}|``, and ``\\beta_{k+1} = w^2/(\\beta_k + 2k)``, forward from ``\\beta_1``.
With ``\\alpha_\\mathrm{in} = \\alpha_n(w_\\mathrm{in})``,
``\\alpha_\\mathrm{ex} = \\alpha_n(w_\\mathrm{ex})``,
``\\beta_\\mathrm{in} = \\beta_n(w_\\mathrm{in})``, ``\\beta_\\mathrm{ex} = \\beta_n(w_\\mathrm{ex})``
and the products of the orders 0 and 1

```math
\\lambda_n = \\frac{I_n(w_\\mathrm{in}) K_n(w_\\mathrm{ex})}{I_n(w_\\mathrm{ex}) K_n(w_\\mathrm{in})},
\\qquad \\Pi_n = I_n(w_\\mathrm{ex}) K_n(w_\\mathrm{in}),
```

the impedances at order ``n`` are

```math
\\begin{aligned}
\\Delta_n &= (\\beta_\\mathrm{in} + n)(\\alpha_\\mathrm{ex} - n)
    - \\lambda_n (\\alpha_\\mathrm{in} - n)(\\beta_\\mathrm{ex} + n), \\\\
z_\\mathrm{inner} &= \\frac{\\hat{z}}{2 \\pi}
    \\frac{(\\alpha_\\mathrm{ex} - n) + \\lambda_n (\\beta_\\mathrm{ex} + n)}{\\Delta_n}, \\\\
z_\\mathrm{outer} &= \\frac{\\hat{z}}{2 \\pi}
    \\frac{(\\beta_\\mathrm{in} + n) + \\lambda_n (\\alpha_\\mathrm{in} - n)}{\\Delta_n}, \\\\
z_\\mathrm{transfer} &= \\frac{\\hat{z}}{2 \\pi \\Pi_n \\Delta_n}, \\\\
z_\\mathrm{outer}\\big|_{r_\\mathrm{in}=0} &= \\frac{\\hat{z}}{2 \\pi (\\alpha_\\mathrm{ex} - n)},
\\end{aligned}
```

where ``\\Delta_n = w_\\mathrm{in} w_\\mathrm{ex} D_n / \\Pi_n`` is the determinant ``D_n`` in
dimensionless form.

# Options

- `order`: highest harmonic order of the field around each round conductor of a cable with several
  \\[dimensionless\\]. Default: none, and the surfaces in the cable determine the
  [`orders`](@ref LineCableModels.Engine.orders).

# Callables

`formula(shape, ŷ, ẑ)` returns the record `(; inner, outer, transfer)`, the impedances of the
inner and outer surfaces and the transfer impedance between them \\[Ω/m\\].

- `shape`: cross-section of the conductor, a [`Circular`](@ref LineCableModels.DataModel.Circular) for a
  solid conductor or a [`Tubular`](@ref LineCableModels.DataModel.Tubular), with its radii in \\[m\\].
- `ŷ`: admittivity of the conductor \\[S/m\\].
- `ẑ`: impedivity of the conductor \\[Ω/m\\].

`ŷ` and `ẑ` are finite and nonzero. A computation throws a `DomainError` for a terminal whose
conductor regions all have infinite resistivity.

`formula(n, shape, ŷ, ẑ)` returns that record at the harmonic order `n` \\[Ω/m\\]. The order
`n` \\[dimensionless\\] is a nonnegative integer, and the other arguments are those of the first
form. At `n = 0` it returns `formula(shape, ŷ, ẑ)`.
"""
Formula(::Val{:schelkunoff1934})

function defaults(::Type{Formula{:schelkunoff1934}})
    (order = (default = (), range = 0:typemax(Int)),)
end

function (::Formula{:schelkunoff1934})(
        shape::Circular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    w_ex = sqrt(ẑ * ŷ) * shape.r
    numerator = besselix(0, w_ex)
    denominator = besselix(1, w_ex)
    outer = (ẑ / 2T(π)) * (1 / w_ex) * (numerator / denominator)
    return (inner = zero(outer), outer, transfer = zero(outer))
end

function (::Formula{:schelkunoff1934})(
        shape::Tubular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    r_in, r_ex = shape.ri, shape.ro
    m = sqrt(ẑ * ŷ)
    w_ex = m * r_ex
    w_in = m * r_in
    sc_in = exp(abs(real(w_in)) - w_ex)
    sc_ex = exp(abs(real(w_ex)) - w_in)
    sc = sc_in / sc_ex
    i0_in = besselix(0, w_in)
    i1_in = besselix(1, w_in)
    k0_in = besselkx(0, w_in)
    k1_in = besselkx(1, w_in)
    i0_ex = besselix(0, w_ex)
    i1_ex = besselix(1, w_ex)
    k0_ex = besselkx(0, w_ex)
    k1_ex = besselkx(1, w_ex)
    numerator = k0_in * i1_ex + sc * i0_in * k1_ex
    denominator = k1_in * i1_ex - sc * i1_in * k1_ex
    inner = (ẑ / 2T(π)) * (1 / w_in) * (numerator / denominator)
    numerator = i0_ex * k1_in + sc * k0_ex * i1_in
    denominator = i1_ex * k1_in - sc * k1_ex * i1_in
    outer = (ẑ / 2T(π)) * (1 / w_ex) * (numerator / denominator)
    numerator = one(sc_ex) / sc_ex
    denominator = i1_ex * k1_in - sc * i1_in * k1_ex
    transfer = (1 / (2T(π) * r_in * r_ex * ŷ)) * (numerator / denominator)
    return (; inner, outer, transfer)
end

# The ratio α of the order `n` at the argument `w`, from the order `N` down.
function ratio(n::Int, N::Int, w::Complex{T}) where {T <: Real}
    α = complex(T(2N))
    for k in (N - 1):-1:n
        α = 2k + w^2 / α
    end
    return α
end

function (f::Formula{:schelkunoff1934})(
        n::Int, shape::Circular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    iszero(n) && return f(shape, ŷ, ẑ)
    w_ex = sqrt(ẑ * ŷ) * shape.r
    outer = (ẑ / 2T(π)) / (ratio(n, n + ceil(Int, nominal(abs(w_ex))) + 80, w_ex) - n)
    return (inner = zero(outer), outer, transfer = zero(outer))
end

function (f::Formula{:schelkunoff1934})(
        n::Int, shape::Tubular{T}, ŷ::Complex{T}, ẑ::Complex{T}) where {T <: Real}
    iszero(n) && return f(shape, ŷ, ẑ)
    m = sqrt(ẑ * ŷ)
    w_in = m * shape.ri
    w_ex = m * shape.ro
    N = n + ceil(Int, nominal(abs(w_ex))) + 80
    α_in, α_ex = ratio(n, N, w_in), ratio(n, N, w_ex)
    λ = besselix(0, w_in) * besselkx(0, w_ex) / (besselix(0, w_ex) * besselkx(0, w_in)) *
        exp(abs(real(w_in)) - abs(real(w_ex)) + w_in - w_ex)
    Π = besselix(0, w_ex) * besselkx(0, w_in)
    β_in = w_in * besselkx(0, w_in) / besselkx(1, w_in)
    β_ex = w_ex * besselkx(0, w_ex) / besselkx(1, w_ex)
    λ *= α_ex * β_in / (α_in * β_ex)
    Π *= w_ex * w_in / (α_ex * β_in)
    αk_in, αk_ex = α_in, α_ex
    for k in (n - 1):-1:1
        αk_in = 2k + w_in^2 / αk_in
        αk_ex = 2k + w_ex^2 / αk_ex
        β_in = w_in^2 / (β_in + 2(n - k))
        β_ex = w_ex^2 / (β_ex + 2(n - k))
        λ *= αk_ex * β_in / (αk_in * β_ex)
        Π *= w_ex * w_in / (αk_ex * β_in)
    end
    Δ = (β_in + n) * (α_ex - n) - λ * (α_in - n) * (β_ex + n)
    inner = (ẑ / 2T(π)) * ((α_ex - n) + λ * (β_ex + n)) / Δ
    outer = (ẑ / 2T(π)) * ((β_in + n) + λ * (α_in - n)) / Δ
    transfer = (ẑ / 2T(π)) * exp(w_in - abs(real(w_ex))) / (Π * Δ)
    return (; inner, outer, transfer)
end
