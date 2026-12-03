"""
$(TYPEDEF)

Store the line parameters of a problem: the series impedance and the shunt admittance per
unit length of the retained conductors at each frequency. Each row has the label of its
conductor, and the record keeps the formulation that computed it and the length of the line.
The constructor warns once where the series impedance is not passive at some frequency.

$(TYPEDFIELDS)
"""
struct LineParameters{T <: Real, F <: AbstractFormulation, N <: NamedTuple}
    "Series impedance of the line \\[Ω/m\\], with one matrix per frequency."
    Z::Array{Complex{T}, 3}
    "Shunt admittance of the line \\[S/m\\], with one matrix per frequency."
    Y::Array{Complex{T}, 3}
    "Frequencies of the scan \\[Hz\\]."
    frequencies::Vector{T}
    """
    Label of each retained conductor: `cable:<i>:<terminal>`, or the labels of a bundle
    joined by `+`.
    """
    terminals::Vector{String}
    "Length of the line \\[m\\]."
    line_length::T
    "Formulation that computed the result."
    formulation::F
    """
    The matrices that build `Z` and `Y`. Each is an `Array{Complex{T}, 3}` whose last index
    is the frequency, and it is empty when the computation did not keep it. The trace has
    one type on every backend, whether or not the computation keeps the matrices.

    - `Z` \\[Ω/m\\] and `P` \\[m/F\\]: by conductor, before the bundle and Kron reductions.
    - `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\]: inside the cables, by conductor.
    - `Zg` \\[Ω/m\\] and `Pg` \\[m/F\\]: of the earth return, by cable.

    [`GmshBackend`](@ref) keeps `Z` and `P`, and its other four arrays are empty.
    """
    trace::N
    function LineParameters{T}(Z::Array{Complex{T}, 3}, Y::Array{Complex{T}, 3},
            frequencies::Vector{T}, terminals::Vector{String}, line_length::T,
            formulation::F,
            trace::N
    ) where {T <: Real, F <: AbstractFormulation, names,
            N <: NamedTuple{names, <:Tuple{Vararg{Array{Complex{T}, 3}}}}}
        return validate(new{T, F, N}(
            Z, Y, frequencies, terminals, line_length, formulation, trace))
    end
end

# Z and Y are square, of one size, with one slice per frequency and one label per row, and
# finite. A Z that is not passive at some frequency warns once.
function validate(result::LineParameters)
    n = size(result.Z, 1)
    size(result.Z) == (n, n, length(result.frequencies)) &&
    size(result.Y) == size(result.Z) ||
        throw(DimensionMismatch("LineParameters.Z and Y must be n × n × " *
                                "$(length(result.frequencies)), one slice per frequency; " *
                                "received $(size(result.Z)) and $(size(result.Y))"))
    length(result.terminals) == n || throw(DimensionMismatch(
        "LineParameters.terminals must label the $n rows of Z; received " *
        "$(length(result.terminals)) labels"))
    for matrix in result.trace
        isempty(matrix) || size(matrix, 3) == length(result.frequencies) ||
            throw(DimensionMismatch("LineParameters.trace arrays must have " *
                                    "$(length(result.frequencies)) slices, one per frequency; " *
                                    "received $(size(matrix))"))
    end
    all(isfinite, result.Z) ||
        throw(DomainError(result.Z, "LineParameters.Z must be finite"))
    all(isfinite, result.Y) ||
        throw(DomainError(result.Y, "LineParameters.Y must be finite"))
    # Z is passive at a frequency where the Hermitian part of its slice has no negative
    # eigenvalue. The check divides entry (i, j) of that part by √(|Z_ii| |Z_jj|). H is the
    # result plus `margin` times the identity, with `margin` the tolerance at one. H has a
    # Cholesky factor where the least eigenvalue of the scaled part exceeds -margin.
    H = Matrix{typeof(nominal(zero(eltype(result.Z))))}(undef, n, n)
    margin = tolerance(one(real(eltype(H))))
    nonpassive = Int[]
    for k in axes(result.Z, 3)
        Z = view(result.Z,:,:,k)
        for j in 1:n
            for i in 1:n
                H[i, j] = (nominal(Z[i, j]) + conj(nominal(Z[j, i]))) / 2 /
                          sqrt(abs(nominal(Z[i, i])) * abs(nominal(Z[j, j])))
            end
        end
        for i in 1:n
            H[i, i] += margin
        end
        isposdef!(Hermitian(H)) || push!(nonpassive, k)
    end
    isempty(nonpassive) ||
        @warn "the series impedance Z is not passive at $(length(nonpassive)) of " *
              "$(length(result.frequencies)) frequencies, from " *
              "$(nominal(result.frequencies[first(nonpassive)])) Hz to " *
              "$(nominal(result.frequencies[last(nonpassive)])) Hz; the results may be " *
              "nonphysical"
    return result
end

"""
$(TYPEDEF)

Store a line in its modes. The record keeps the line parameters and the roots of the modal
equation in two sets. It also keeps the characteristic admittance of the line and the
propagation of its currents over its length. The first set contains the modes of the line,
one per conductor. The second contains a root near the TM pole of the air-earth interface,
attached to the interface [Olsen1978](@cite). The voltage vectors of the modes are
``\\mathbf T_v = \\mathbf Z \\mathbf T_i \\boldsymbol\\Gamma^{-1}``, with ``\\mathbf T_i`` the
current vectors and ``\\boldsymbol\\Gamma`` the propagation constants of `roots[1]`. At a
frequency of `parameters`,

```math
\\mathbf Z \\mathbf T_i = \\mathbf T_v \\boldsymbol\\Gamma, \\qquad
\\mathbf Y \\mathbf T_v = \\mathbf T_i \\boldsymbol\\Gamma.
```

$(TYPEDFIELDS)
"""
struct PropagationParameters{P <: LineParameters, F <: AbstractVector{<:Real},
    R <: NTuple{2, NamedTuple{(:Γ, :Ti)}}, C <: AbstractArray{<:Complex, 3},
    D <: AbstractArray{<:Complex, 3},
    S <: NamedTuple{(:relative_step, :evaluations, :halvings, :accepted)}}
    "Series impedance and shunt admittance of the line, at the frequencies where its modes form them."
    parameters::P
    "Frequencies of the modes \\[Hz\\]."
    frequencies::F
    """
    The roots of the modal equation in two sets. Each set holds `Γ` \\[1/m\\], by root and
    frequency, and the current vectors `Ti`, by conductor, root and frequency, with a largest
    entry of one. An entry is NaN where its search did not find a root.

    - `roots[1]`: the modes, one per conductor. At a frequency of `parameters`, `Γ` is the
      propagation constant of each mode.
    - `roots[2]`: the root that issues from the TM pole of the interface, which the loop
      seeks under the control `tm_pole`. Without that control the set is NaN. Under a
      prescription the modal matrix has no such pole, and the set is NaN too.
    """
    roots::R
    """
    The characteristic admittance ``\\mathbf T_i \\mathbf T_v^{-1}`` \\[S\\], one matrix per
    frequency of `parameters`.
    """
    Yc::C
    """
    Propagation of the currents over the length ``\\ell`` of the line,
    ``\\mathbf T_i e^{-\\boldsymbol\\Gamma \\ell} \\mathbf T_i^{-1}``, one matrix per frequency
    of `parameters`.
    """
    H::D
    """
    The steps of the loop of the modes by mode and frequency. The arrays are empty where the
    computation did not keep them. `relative_step` is the relative step of the search at the
    candidate of the mode, zero for an eigenpair. `evaluations` counts the evaluations of the
    modal matrix spent on it, and `halvings` the halvings of its step. `accepted` tells
    whether the loop accepted it.
    """
    trace::S
end

"""
$(TYPEDSIGNATURES)

Build the record of a line in its modes from its line parameters and its roots. At each
frequency of `parameters`, with ``\\mathbf T_i`` the current vectors and
``\\boldsymbol\\Gamma`` the propagation constants of `roots[1]`,

```math
\\mathbf Y_c = \\mathbf T_i \\left(\\mathbf Z \\mathbf T_i
\\boldsymbol\\Gamma^{-1}\\right)^{-1}, \\qquad
\\mathbf H = \\mathbf T_i e^{-\\boldsymbol\\Gamma \\ell} \\mathbf T_i^{-1},
```

where ``\\ell`` is the length of the line.

# Arguments

- `parameters`: series impedance and shunt admittance of the line, at the frequencies where
  its modes form them.
- `frequencies`: frequencies of the modes \\[Hz\\]. They include those of `parameters`.
- `roots`: the roots of the modal equation in two sets, each with `Γ` \\[1/m\\] and `Ti`.
- `trace`: the steps of the loop of the modes by mode and frequency. The arrays are empty
  where the computation did not keep them.

# Returns

- A [`PropagationParameters`](@ref) record, with `Yc` \\[S\\] and `H` computed.
"""
function PropagationParameters(
        parameters::LineParameters, frequencies::AbstractVector{<:Real},
        roots::NTuple{2, NamedTuple{(:Γ, :Ti)}}, trace::NamedTuple)
    (; Γ, Ti) = roots[1]
    Yc = similar(parameters.Z)
    H = similar(Yc)
    for (j, k) in enumerate(findall(in(parameters.frequencies), frequencies))
        Tk = view(Ti,:,:,k)
        Yc[:, :, j] = Tk / (view(parameters.Z,:,:,j) * Tk / Diagonal(view(Γ, :, k)))
        H[:, :, j] = Tk * Diagonal(exp.(-view(Γ, :, k) .* parameters.line_length)) / Tk
    end
    return PropagationParameters(parameters, frequencies, roots, Yc, H, trace)
end

"""
$(TYPEDSIGNATURES)

Return the real part of the root of each mode, ``\\alpha = \\operatorname{Re} \\Gamma``. At a
frequency of the line parameters, it is the attenuation constant of the mode.

# Arguments

- `propagation`: the line in its modes.

# Returns

- The attenuation constants \\[Np/m\\], mode × frequency, NaN where a search did not find a root.
"""
alpha(propagation::PropagationParameters) = real.(propagation.roots[1].Γ)

"""
$(TYPEDSIGNATURES)

Return the imaginary part of the root of each mode, ``\\beta = \\operatorname{Im} \\Gamma``.
At a frequency of the line parameters, it is the phase constant of the mode.

# Arguments

- `propagation`: the line in its modes.

# Returns

- The phase constants \\[rad/m\\], mode × frequency, NaN where a search did not find a root.
"""
beta(propagation::PropagationParameters) = imag.(propagation.roots[1].Γ)

"""
$(TYPEDSIGNATURES)

Return ``v = 2 \\pi f / \\beta`` of the root of each mode. At a frequency of the line
parameters, it is the phase velocity of the mode.

# Arguments

- `propagation`: the line in its modes.

# Returns

- The phase velocities \\[m/s\\], mode × frequency, NaN where a search did not find a root.
"""
function velocity(propagation::PropagationParameters)
    2π .* transpose(propagation.frequencies) ./ beta(propagation)
end
