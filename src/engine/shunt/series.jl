"""
    Formula(Val(:series); options...)

Potential coefficients inside a cable, from the series combination of its annular dielectric
layers [Ametani1980, Ametani2015b](@cite).

The conductors of each concentric stack are numbered ``1, \\ldots, n`` from the inside out.
A layer ``l`` between the radii ``a_l`` and ``b_l`` has the coefficient ``p_l``, and the
coefficients of the layers ``\\mathcal{L}_i`` in the interval of conductor ``i`` sum to its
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

In a stack whose bore contains members, the coefficients of the gap between them are added.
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
  ``d_{mm}`` is the outer radius of the interval of ``m`` \\[m\\],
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

`formula(r_in, r_ex, ŷ, s)` returns ``p_l`` \\[m/F\\].

- `r_in`: inner radius of the layer \\[m\\].
- `r_ex`: outer radius of the layer \\[m\\].
- `ŷ`: admittivity of the layer \\[S/m\\].
- `s`: complex frequency, `j 2π f` \\[1/s\\].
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
        r_in::T, r_ex::T, ŷ::Complex{T}, s::Complex{T}) where {T <: Real}
    return iszero(r_in) ? zero(s) : s * log(r_ex / r_in) / (2π * ŷ)
end

"""
$(TYPEDSIGNATURES)

Write into `Pin` the potential coefficients inside the cables, conductor by conductor, by
the formula `Formula{:series}`, whose equations are in the docstring of
[`Formula(Val(:series))`](@ref LineCableModels.Engine.Shunt.Formula(::Val{:series})).

# Arguments

- `shunt`: annular dielectric series-chain formula.
- `Pin`: destination matrix of potential coefficients \\[m/F\\].
- `buffers`: computation arrays, with the admittivity of each dielectric layer and the
  `Proximity` of each stack.
- `data`: [`CableData`](@ref) of the system.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Pin`, its entries in \\[m/F\\].
"""
function potential!(shunt::Formula{:series}, Pin::AbstractMatrix{Complex{T}}, buffers,
        data::CableData{T}, s::Complex{T}) where {T <: Real}
    (; ŷ) = buffers.dielectric
    (; conductors, layers, stacks) = data
    fill!(Pin, zero(Complex{T}))
    for (a, stack) in enumerate(stacks)
        isempty(stack.conductors) && continue
        # The members' conductors precede the chain's from the first conductor of its first
        # member, and each charge inside a layer adds the layer's coefficient.
        start = first(stack.enclosed)
        running = zero(s)
        for i in reverse(stack.conductors)
            own = zero(s)
            for l in conductors[i].layers
                own += shunt(layers[l].r_in, layers[l].r_ex, ŷ[l], s)
            end
            running = i == last(stack.conductors) ? own : own + running
            for row in start:i
                Pin[row, i] += running
            end
            for column in start:(i - 1)
                Pin[i, column] += running
            end
        end
        isempty(stack.members) && continue
        # The gap between the members and the bore, and the returned fields, in the bore.
        f = first(stack.interior)
        c = layers[f].r_ex
        p_1 = s / (2π * ŷ[f])
        shell = running + sum(
            shunt(layers[l].r_in, layers[l].r_ex, ŷ[l], s)
            for l in stack.interior[2:end]; init = zero(s))
        (; d) = buffers.proximity.P[a]
        A = evaluate!(buffers.proximity.P[a], shunt, buffers, data, s)
        for (κ, n) in enumerate(stack.members), (β, m) in enumerate(stack.members)

            term = shunt(d[β, κ], c, ŷ[f], s) + shell + p_1 * A[β, κ]
            for column in stacks[n].enclosed, row in stacks[m].enclosed

                Pin[row, column] += term
            end
        end
    end
    return Pin
end
