"""
$(TYPEDEF)

Represent a line between its two ends by a π circuit at each frequency: a series admittance between
the ends and a shunt admittance at each end. The kind `K` of the circuit is `:exact` for
[`ExactPi`](@ref) and `:nominal` for [`NominalPi`](@ref). The parameter `R` states what the rows
are: `:conductors`, or `:sequences` after [`fortescue`](@ref).

With ``\\mathbf V_1``, ``\\mathbf V_2`` the voltages at the two ends and ``\\mathbf I_1``,
``\\mathbf I_2`` the currents into the line there, the circuit is

```math
\\begin{aligned}
\\mathbf I_1 &= \\mathbf Y_{\\mathrm{shunt},1} \\mathbf V_1
    + \\mathbf Y_{\\mathrm{series},1} (\\mathbf V_1 - \\mathbf V_2), \\\\
\\mathbf I_2 &= \\mathbf Y_{\\mathrm{shunt},2} \\mathbf V_2
    + \\mathbf Y_{\\mathrm{series},2} (\\mathbf V_2 - \\mathbf V_1).
\\end{aligned}
```

For a uniform line, the admittances of the two ends are equal. For a route of unlike sections or
connections, they are not equal in general.

The elements of the circuit are returned by [`impedance`](@ref), [`resistance`](@ref) and
[`reactance`](@ref) for the series impedance \\[Ω\\], and by [`admittance`](@ref),
[`conductance`](@ref) and [`susceptance`](@ref) for the shunt admittance \\[S\\].

$(TYPEDFIELDS)
"""
struct PiModel{K, T <: Real, R}
    """
    Series admittance between the two ends \\[S\\], with one matrix per frequency:
    ``\\mathbf Y_{\\mathrm{series},1}`` in the current into the `first` end and
    ``\\mathbf Y_{\\mathrm{series},2}`` in that into the `last` end.
    """
    Yseries::@NamedTuple{first::Array{Complex{T}, 3}, last::Array{Complex{T}, 3}}
    """
    Shunt admittance \\[S\\], with one matrix per frequency: ``\\mathbf Y_{\\mathrm{shunt},1}`` at
    the `first` end and ``\\mathbf Y_{\\mathrm{shunt},2}`` at the `last` end.
    """
    Yshunt::@NamedTuple{first::Array{Complex{T}, 3}, last::Array{Complex{T}, 3}}
    "Frequencies of the circuit \\[Hz\\]."
    frequencies::Vector{T}
    "Length of the line \\[m\\], the sum of those of its sections."
    line_length::T
    """
    Label of each row: that of its conductor at the first end, or those of several connected
    conductors joined by `+`. After [`fortescue`](@ref), the sequence and the labels of its
    conductors.
    """
    terminals::Vector{String}
end

"""
    ExactPi(line; line_length)
    ExactPi(route)

The [`PiModel`](@ref) with the voltages and currents of the transmission-line equations at the
two ends of the line [Dommel1996](@cite). For a uniform line of length ``\\ell``,

```math
\\mathbf Y_\\mathrm{series} =
    \\left(\\ell \\, \\frac{\\sinh \\mathbf X}{\\mathbf X} \\, \\mathbf Z\\right)^{-1}, \\qquad
\\mathbf Y_\\mathrm{shunt} =
    \\frac{\\ell}{2} \\, \\mathbf Y \\, \\frac{\\tanh (\\mathbf X / 2)}{\\mathbf X / 2},
\\qquad \\mathbf X^2 = \\ell^2 \\, \\mathbf Z \\mathbf Y,
```

where ``\\mathbf Z`` \\[Ω/m\\] and ``\\mathbf Y`` \\[S/m\\] are its series impedance and shunt
admittance. The model of a route is that of its sections in cascade.
"""
const ExactPi = PiModel{:exact}

"""
    NominalPi(line; line_length)
    NominalPi(route)

The [`PiModel`](@ref) with the total series impedance of a uniform line and one half of its total
shunt admittance at each end:

```math
\\mathbf Y_\\mathrm{series} = \\left(\\ell \\, \\mathbf Z\\right)^{-1}, \\qquad
\\mathbf Y_\\mathrm{shunt} = \\frac{\\ell}{2} \\, \\mathbf Y,
```

where ``\\mathbf Z`` \\[Ω/m\\] and ``\\mathbf Y`` \\[S/m\\] are the series impedance and the shunt
admittance of the line, and ``\\ell`` is its length. It is the limit of [`ExactPi`](@ref) for a
line much shorter than the wavelength of its modes [Dommel1996](@cite). The model of a route has one
such circuit per section, in cascade.
"""
const NominalPi = PiModel{:nominal}

"""
    PiModel{K}(route)

Build the π circuit of a route at each frequency of its line parameters. Each section has the
circuit of the kind `K`, and the conductors are connected at its ends as its nodes state.

The rows of the model are the nodes present at both ends of the route, by increasing number, without
the earth. The nodes of the joints and the open nodes are eliminated.

`PiModel{K}(line; line_length)` is the model of a uniform line with all its conductors as rows.

# Arguments

- `route`: sections of the line from its first end to its last. They have the same frequencies.
- `line`: line parameters of a uniform line, with the series impedance \\[Ω/m\\] and the shunt
  admittance \\[S/m\\].

# Keywords

- `line_length`: length of the line \\[m\\]. Default: the length stored in `line`.

# Returns

- A [`PiModel`](@ref) with the conductors as rows. Its number type is promoted from those of the
  line parameters and of the lengths.

# Errors

- Throws `ArgumentError` where two sections have unlike frequencies.
- Throws `DomainError` where a length is not positive and finite.

# Examples

```julia
line = compute(problem, CoaxialFormulation())
circuit = ExactPi(line; line_length = 12e3)               # all conductors, sheaths included
circuit = ExactPi(bothends(line, 12e3, :sheath))          # the cores, with grounded sheaths
impedance(fortescue(circuit)).first[2, 2, :]              # positive sequence, by frequency
```
"""
function PiModel{K}(route::AbstractVector{<:Section}) where {K}
    T = mapreduce(x -> typeof(x.line_length), promote_type, route)
    frequencies = route[begin].line.frequencies
    all(x -> x.line.frequencies == frequencies, route) || throw(ArgumentError(
        "the sections of a route must have the same frequencies"))
    nodes, labels = route[begin].first, route[begin].line.terminals
    rows = sort(setdiff(intersect(nodes, route[end].last), 0))
    circuits = [cascade(PiModel{K, T}, route, rows, k) for k in eachindex(frequencies)]
    Yseries = (first = stack(x -> x.Yseries.first, circuits),
        last = stack(x -> x.Yseries.last, circuits))
    Yshunt = (first = stack(x -> x.Yshunt.first, circuits),
        last = stack(x -> x.Yshunt.last, circuits))
    terminals = [join(labels[nodes .== row], "+") for row in rows]
    return PiModel{K, T, :conductors}(
        Yseries, Yshunt, frequencies, sum(x -> x.line_length, route), terminals)
end

function PiModel{K}(line::LineParameters; line_length::Real = line.line_length) where {K}
    return PiModel{K}([Section(line, line_length)])
end

"""
    cascade(::Type{PiModel{K, T}}, route, rows, k)

Return the series admittance `Yseries` and the shunt admittance `Yshunt` \\[S\\] of a route at its
frequency `k`, between the nodes `rows`, each at the `first` and at the `last` end.

The nodal equations of a section have the admittances ``\\mathbf Y_\\mathrm{series}`` and
``\\mathbf Y_\\mathrm{shunt}`` of its [`circuit`](@ref) between the nodes to which its conductors are
connected. The sections are added one after another, and the nodes of a joint are eliminated once its
two sections are in the equations.

A shunt admittance is the current into one end for equal voltages at the two ends. On a short line it
is many orders of magnitude smaller than the series admittance, and the difference of the nodal
admittances that gives it loses as many digits. The columns `1:n` of the equations contain these
currents from the start, for one volt on each of the `n` rows at all joints. The elimination is
applied to them too.
"""
function cascade(::Type{PiModel{K, T}}, route, rows, k) where {K, T}
    n = length(rows)
    from = sort(setdiff(route[begin].first, 0))
    M = zeros(Complex{T}, length(from), n + length(from))
    nodes = from
    # The key is compared by identity, because two independent measured lengths can be equal.
    circuits = IdDict{Any, NTuple{2, Matrix{Complex{T}}}}()
    for (i, x) in enumerate(route)
        next = i == length(route) ? Int[] : route[i + 1].first
        joint = sort(setdiff(union(x.last, next), 0))
        P, Q = x.first .== permutedims(nodes), x.last .== permutedims(joint)
        U, W = x.first .== permutedims(rows), x.last .== permutedims(rows)
        Ys,
        Yp = get!(circuits, (x.line, x.line_length)) do
            return circuit(PiModel{K}, x.line.Z[:, :, k], x.line.Y[:, :, k], x.line_length)
        end
        section = [P'*(Yp * U + Ys * (U - W)) P'*(Ys + Yp)*P -P'*Ys*Q
                   Q'*(Yp * W + Ys * (W - U)) -Q'*Ys*P Q'*(Ys + Yp)*Q]
        m = size(M, 1)
        old = (m - length(nodes) + 1):m
        both = first(old):(m + length(joint))
        N = zeros(Complex{T}, last(both), n + last(both))
        N[1:m, 1:(n + m)] = M
        N[both, [1:n; n .+ both]] += section
        M = i == 1 ? N : eliminate(N, old)
        nodes = joint
    end
    M = eliminate(M, findall(!in(rows), [from; nodes]))
    a, b = 1:n, (n + 1):(2n)
    return (Yseries = (first = -M[a, n .+ b], last = -M[b, n .+ a]),
        Yshunt = (first = M[a, 1:n], last = M[b, 1:n]))
end

# The nodal equations without the nodes `out`, whose currents are zero. The columns of the shunt
# currents come first.
function eliminate(M, out)
    n = size(M, 2) - size(M, 1)
    rows, columns = setdiff(axes(M, 1), out), setdiff(axes(M, 2), n .+ out)
    return M[rows, columns] - M[rows, n .+ out] * (M[out, n .+ out] \ M[out, columns])
end

"""
    circuit(::Type{<:PiModel}, Z, Y, ℓ)

Return the series admittance and the shunt admittance at each end \\[S\\] of the π circuit of a
line of length `ℓ` \\[m\\], by the equations of [`ExactPi`](@ref) or [`NominalPi`](@ref). The line
is given by its matrices `Z` \\[Ω/m\\] and `Y` \\[S/m\\] at one frequency.

The exact circuit is computed in every number type, without the eigenvectors of
``\\mathbf Z \\mathbf Y``. The line is divided into ``2^k`` sections, of which the circuit is
obtained by the power series of ``\\sinh X / X`` and ``\\cosh X - 1`` in
``\\mathbf X^2``. The circuit of twice the length is then that of two equal circuits in cascade.
Eliminating the node between them gives

```math
\\begin{aligned}
\\mathbf Y_\\mathrm{shunt} &\\leftarrow
    \\mathbf Y_\\mathrm{shunt} + \\mathbf D \\mathbf Y_\\mathrm{shunt}, \\\\
\\mathbf Y_\\mathrm{series} &\\leftarrow \\tfrac12 \\mathbf D \\mathbf Y_\\mathrm{series}, \\qquad
\\mathbf D = \\mathbf Y_\\mathrm{series}
    \\left(\\mathbf Y_\\mathrm{series} + \\mathbf Y_\\mathrm{shunt}\\right)^{-1}.
\\end{aligned}
```
"""
circuit(::Type{NominalPi}, Z, Y, ℓ) = (inv(Z * ℓ), Y * (ℓ / 2))

function circuit(::Type{ExactPi}, Z, Y, ℓ)
    W = Z * Y * ℓ^2
    k = 1 + ceil(Int, log2(1 + opnorm(W, 1)) / 2)
    h = ℓ / 2^k
    X² = W / 4^k
    # The terms are X²ʲ/(2j)!. With ‖X²‖ ≤ 1/4, the norm of a term is at most `bound` ‖X²‖.
    bound = oftype(ℓ, 4)
    S, C, term = one(X²), zero(X²), one(X²)
    j = 0
    while bound > eps(typeof(bound))
        j += 1
        term = term * X² / ((2j - 1) * 2j)
        C += term
        S += term / (2j + 1)
        bound /= 4 * (2j - 1) * 2j
    end
    Yseries = inv(h * S * Z)
    Yshunt = h / 2 * Y * ((I + C / 2) \ S)
    for _ in 1:k
        D = Yseries / (Yseries + Yshunt)
        Yshunt += D * Yshunt
        Yseries = D * Yseries / 2
    end
    return Yseries, Yshunt
end

"""
$(TYPEDSIGNATURES)

Return the series impedance of a π circuit, the inverse of `Yseries`.

The inverse is that of the whole matrix. For a line with couplings between its rows, the inverse
of one entry of `Yseries` is another quantity. It is the impedance of that row with equal voltages
at the two ends of the others.

# Arguments

- `circuit`: the π circuit.

# Returns

- A named tuple with the impedances \\[Ω\\] in the current into the `first` end and in that into the
  `last` end, each with one matrix per frequency in the rows of the circuit.

# Notes

The attenuations of two modes over the line can differ by more than about 35 Np. `Yseries` in
`Float64` then does not contain the more attenuated mode, and its inverse is not accurate.

# Examples

```julia
sequences = fortescue(ExactPi(bothends(line, 12e3, :sheath)))
impedance(sequences).first[2, 2, :]      # R + jX of the positive sequence, by frequency
```
"""
impedance(circuit::PiModel) = map(Y -> stack(inv, eachslice(Y; dims = 3)), circuit.Yseries)

"""
$(TYPEDSIGNATURES)

Return the shunt admittance of a π circuit, its field `Yshunt`.

# Arguments

- `circuit`: the π circuit.

# Returns

- A named tuple with the admittances \\[S\\] at the `first` and at the `last` end, each with one
  matrix per frequency in the rows of the circuit.

# Examples

```julia
sequences = fortescue(ExactPi(bothends(line, 12e3, :sheath)))
admittance(sequences).first[2, 2, :]     # G + jB of the positive sequence, by frequency
```
"""
admittance(circuit::PiModel) = circuit.Yshunt

"""
$(TYPEDSIGNATURES)

Return the series resistance of a π circuit \\[Ω\\], the real part of its [`impedance`](@ref) at the
`first` and at the `last` end.
"""
resistance(circuit::PiModel) = map(real, impedance(circuit))

"""
$(TYPEDSIGNATURES)

Return the series reactance of a π circuit \\[Ω\\], the imaginary part of its [`impedance`](@ref) at
the `first` and at the `last` end.
"""
reactance(circuit::PiModel) = map(imag, impedance(circuit))

"""
$(TYPEDSIGNATURES)

Return the shunt conductance of a π circuit \\[S\\], the real part of its [`admittance`](@ref) at the
`first` and at the `last` end.
"""
conductance(circuit::PiModel) = map(real, admittance(circuit))

"""
$(TYPEDSIGNATURES)

Return the shunt susceptance of a π circuit \\[S\\], the imaginary part of its [`admittance`](@ref)
at the `first` and at the `last` end.
"""
susceptance(circuit::PiModel) = map(imag, admittance(circuit))
