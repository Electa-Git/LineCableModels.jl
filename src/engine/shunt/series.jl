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

In a cable whose bore contains members, the coefficients of the gap between them are added.
The entries between the conductors of the members ``m`` and ``m'``, each with the conductors
of its own members, are increased by

```math
p_{mm'} = \\frac{s \\ln(c / d_{mm'})}{2 \\pi \\hat{y}_f} + \\sum_l p_l + P_\\beta
    + \\frac{s}{2 \\pi \\hat{y}_f} A_{mm'},
```

where

- ``c`` is the outer radius of the filler, the region around the members \\[m\\],
- ``\\hat{y}_f`` is the admittivity of the filler \\[S/m\\],
- ``d_{mm'}`` is the distance between the axes of the members ``m`` and ``m'``, and
  ``d_{mm}`` is the outer radius of ``m`` \\[m\\],
- ``\\sum_l p_l`` is the sum over the annuli between the filler and the bore \\[m/F\\],
- ``P_\\beta`` is the sum of the own coefficients from the bore outward \\[m/F\\], and
- ``A_{mm'}`` is the entry of the image matrix ``A``.

# Harmonic orders

The image matrix ``A`` contains the image fields of the members and the bore at the orders 1
to the option `order`. It is solved as for the impedances, with each conductor an
equipotential.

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

defaults(::Type{Formula{:series}}) = (order = 0,)

# The highest order is a nonnegative integer.
function validate(options::FormulationOptions{<:Formula{:series}})
    options.order >= 0 || throw(DomainError(options.order,
        "the option order must be a nonnegative integer: the highest harmonic order of the field around a member that the recipes keep"))
    return options
end

function (::Formula{:series})(
        r_in::T, r_ex::T, ŷ::Complex{T}, ẑ::Complex{T}, s::Complex{T}) where {T <: Real}
    return iszero(r_in) ? zero(s) : s * log(r_ex / r_in) / (2π * ŷ)
end
