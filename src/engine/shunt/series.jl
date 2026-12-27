"""
    Formula(Val(:series); options...)

Potential coefficients inside a cable, from the series combination of its annular dielectric
layers [Ametani1980, Ametani2015b](@cite).

The conductors of a cable are numbered ``1, \\ldots, n`` from the inside out.
A layer ``l`` between the radii ``a_l`` and ``b_l`` has the coefficient ``p_l``, and the
coefficients of the layers ``\\mathcal{L}_i`` between conductor ``i`` and the next one outward sum to its
own coefficient ``p_i``. The entry between conductors ``i`` and ``j`` is the sum of the own
coefficients from the outer of the two to the outermost one:

```math
p_l = \\frac{s \\ln(b_l / a_l)}{2 \\pi \\hat{y}_l}, \\qquad
p_i = \\sum_{l \\in \\mathcal{L}_i} p_l, \\qquad
P_{\\mathrm{in}, ij} = \\sum_{k = \\max(i, j)}^{n} p_k,
```

where

- ``s`` is the complex frequency \\[1/s\\],
- ``a_l`` and ``b_l`` are the inner and outer radii of layer ``l`` \\[m\\],
- ``\\hat{y}_l`` is the admittivity of layer ``l`` \\[S/m\\], and
- ``p_l``, ``p_i`` and ``P_{\\mathrm{in}, ij}`` are in \\[m/F\\].

The calculation returns zero at ``a_l = 0`` and evaluates the expression otherwise.
Conductors of different cables have no entry in ``\\mathbf P_\\mathrm{in}``.

In a cable with members, the coefficients of the gap between them are added. The entries between
the conductors ``i`` and ``j`` of the members ``m`` and ``m'``, each with the conductors of its own
members, are increased by

```math
p_{ij} = \\frac{s \\ln(c / d_{ij})}{2 \\pi \\hat{y}_f} + \\sum_l p_l + P_\\beta + A_{ij},
```

where

- ``c`` is the outer radius of the filler, the region around the members \\[m\\],
- ``\\hat{y}_f`` is the admittivity of the filler \\[S/m\\],
- ``d_{ij}`` is the outer radius of the member for two conductors of one member, and the distance
  between the axes of the two members for conductors of two \\[m\\],
- ``\\sum_l p_l`` is the sum over the annuli outside the filler, out to the bore of a conductor
  or to the outer surface of the cable \\[m/F\\],
- ``P_\\beta`` is the sum of the own coefficients from the bore outward \\[m/F\\], and
- ``A_{ij}`` is the entry of the image matrix ``A`` \\[m/F\\].

# Harmonic orders

The image matrix ``A`` contains the image fields of the members, the bore and the medium around
the cable at the orders 1 to the option `order`. It is solved as for the impedances, with each
conductor an equipotential.

# Options

- `order`: highest harmonic order of the field around each member of an interior, for the
  potential coefficients \\[dimensionless\\]. Default: 0.

# Callables

`formula(r_in, r_ex, ŷ, ẑ, s)` returns ``p_l`` \\[m/F\\].

- `r_in`: inner radius of the layer \\[m\\].
- `r_ex`: outer radius of the layer \\[m\\].
- `ŷ`: admittivity of the layer \\[S/m\\].
- `ẑ`: impedivity of the layer \\[Ω/m\\], of which ``p_l`` is independent.
- `s`: complex frequency \\[1/s\\].
"""
Formula(::Val{:series})

defaults(::Type{Formula{:series}}) = (order = (default = 0, range = 0:typemax(Int)),)

function (::Formula{:series})(
        r_in::T, r_ex::T, ŷ::Complex{T}, ẑ::Complex{T}, s::Complex{T}) where {T <: Real}
    return iszero(r_in) ? zero(s) : s * log(r_ex / r_in) / (2T(π) * ŷ)
end
