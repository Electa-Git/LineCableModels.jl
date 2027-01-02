"""
$(TYPEDSIGNATURES)

Transform a line model to the symmetrical components of its circuits [Fortescue1918](@cite).

For a circuit of ``n`` conductors, Fortescue's matrix is

```math
T_{mj} = \\frac{1}{\\sqrt n} \\, e^{-\\mathrm{j} 2 \\pi (m - 1)(j - 1) / n},
\\qquad m, j = 1, \\ldots, n.
```

The matrix ``\\mathbf T`` of the model has one such block per circuit, and it is unitary. The
voltages and the currents of the sequences are ``\\mathbf T^\\mathsf{H} \\mathbf V`` and
``\\mathbf T^\\mathsf{H} \\mathbf I``, and an admittance ``\\mathbf Y`` of the model becomes
``\\mathbf T^\\mathsf{H} \\mathbf Y \\mathbf T``. These are full matrices. The entries off the
diagonal are the couplings between the sequences, of one circuit and of different circuits.

# Arguments

- `model`: line model with the phases as rows. The result of `fortescue` is not accepted.
- `circuits`: phases of each circuit, as rows of `model` in order. Each row is in one circuit, and a
  row alone in its circuit is not transformed. Default: one circuit, for up to three rows.

# Returns

- A [`PiModel`](@ref) of the same kind, with `:sequences` as its last type parameter. The rows are
  the sequences of the first circuit, then those of the next. For a circuit of three phases they are
  the zero, the positive and the negative sequence. The labels in `terminals` contain the sequence
  and the labels of its conductors.

# Errors

- Throws `ArgumentError` when a row of `model` is in no circuit or in more than one, or when `model`
  has more than three rows and `circuits` is not given.

# Examples

```julia
circuit = ExactPi(bothends(line, 12e3, :sheath))
sequences = fortescue(circuit)                          # one circuit
impedance(sequences).first[2, 2, :]                     # positive sequence of three phases [Ω]
sequences = fortescue(circuit, [[1, 2, 3], [4, 5, 6]])  # two circuits of three phases
sequences.Yseries.first[2, 5, :]                        # between their positive sequences [S]
```
"""
function fortescue(model::PiModel{K, T, :conductors},
        circuits::AbstractVector{<:AbstractVector{<:Integer}} = singlecircuit(
            length(model.terminals))) where {K, T <: Real}
    n = length(model.terminals)
    sort(reduce(vcat, circuits)) == 1:n || throw(ArgumentError(
        "circuits = $circuits must contain each row from 1 to $n once"))
    A = zeros(Complex{T}, n, n)
    labels = String[]
    for rows in circuits
        n, columns = length(rows), length(labels)
        for j in 1:n, m in 1:n

            A[rows[m], columns + j] = cis(-2T(π) * ((m - 1) * (j - 1)) / n) / sqrt(T(n))
        end
        names = n == 3 ? ["zero", "positive", "negative"] : string.("sequence:", 0:(n - 1))
        conductors = join(model.terminals[rows], ",")
        append!(labels, n == 1 ? [conductors] : names .* ":" .* conductors)
    end
    sequences(Y) = stack(M -> A' * M * A, eachslice(Y; dims = 3))
    return PiModel{K, T, :sequences}(
        map(sequences, model.Yseries), map(sequences, model.Yshunt),
        model.frequencies, model.line_length, labels)
end
