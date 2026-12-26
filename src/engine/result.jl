"""
$(TYPEDEF)

Store the line parameters of a problem: the series impedance and the shunt admittance per
unit length of the retained conductors at each frequency. Each row has the label of its
conductor, and the record stores the formulation by which it was computed and the length of
the line.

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
    "Formulation by which the result was computed."
    formulation::F
    """
    The matrices of which `Z` and `Y` are built. Each is an `Array{Complex{T}, 3}` whose
    last index is the frequency, and it is empty when the computation did not record it. The
    trace has one type on every backend, whether or not the computation records the
    matrices.

    - `Z` \\[Ω/m\\] and `P` \\[m/F\\]: by conductor, before the bundle and Kron reductions.
    - `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\]: inside the cables, by conductor.
    - `Zg` \\[Ω/m\\] and `Pg` \\[m/F\\]: of the earth return, by cable. For a cable without metal
      around its members, `Zg` has one row per member.

    [`GmshBackend`](@ref) records `Z` and `P`, and its other four arrays are empty.
    """
    trace::N
    function LineParameters{T}(Z::Array{Complex{T}, 3}, Y::Array{Complex{T}, 3},
            frequencies::Vector{T}, terminals::Vector{String}, line_length::T,
            formulation::F,
            trace::N
    ) where {T <: Real, F <: AbstractFormulation, names,
            N <: NamedTuple{names, <:Tuple{Vararg{Array{Complex{T}, 3}}}}}
        return new{T, F, N}(
            Z, Y, frequencies, terminals, line_length, formulation, trace)
    end
end

"""
$(TYPEDEF)

Store a line in its modes. The record stores the line parameters and the roots of the modal
equation, the modes of the line, one per conductor. It also stores the characteristic
admittance of the line and the propagation of its currents over its length. The voltage
vectors of the modes are
``\\mathbf T_v = \\mathbf Z \\mathbf T_i \\boldsymbol\\Gamma^{-1}``, with ``\\mathbf T_i`` the
current vectors and ``\\boldsymbol\\Gamma`` the propagation constants of `roots`. At a
frequency of `parameters`,

```math
\\mathbf Z \\mathbf T_i = \\mathbf T_v \\boldsymbol\\Gamma, \\qquad
\\mathbf Y \\mathbf T_v = \\mathbf T_i \\boldsymbol\\Gamma.
```

$(TYPEDFIELDS)
"""
struct PropagationParameters{P <: LineParameters, F <: AbstractVector{<:Real},
    R <: NamedTuple{(:Γ, :Ti)}, C <: AbstractArray{<:Complex, 3},
    D <: AbstractArray{<:Complex, 3},
    S <: NamedTuple{(:relative_step, :evaluations, :halvings, :accepted)}}
    """
    Series impedance and shunt admittance of the line, at the frequencies where they are
    built from its modes.
    """
    parameters::P
    "Frequencies of the modes \\[Hz\\]."
    frequencies::F
    """
    The modes of the line as roots of the modal equation, one per conductor. `Γ` \\[1/m\\] is
    by mode and frequency. The current vectors `Ti` are by conductor, mode and frequency, with
    a largest entry of one. An entry is NaN where its search did not find a root. At a
    frequency of `parameters`, `Γ` is the propagation constant of each mode.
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
    computation did not record them. `relative_step` is the relative step of the search at the
    candidate of the mode, zero for an eigenpair. `evaluations` is the number of
    evaluations of the modal matrix for it, and `halvings` the number of halvings of its
    step. `accepted` is true where it was accepted by the loop.
    """
    trace::S
end

"""
$(TYPEDSIGNATURES)

Build the record of a line in its modes from its line parameters and its roots. At each
frequency of `parameters`, with ``\\mathbf T_i`` the current vectors and
``\\boldsymbol\\Gamma`` the propagation constants of `roots`,

```math
\\mathbf Y_c = \\mathbf T_i \\left(\\mathbf Z \\mathbf T_i
\\boldsymbol\\Gamma^{-1}\\right)^{-1}, \\qquad
\\mathbf H = \\mathbf T_i e^{-\\boldsymbol\\Gamma \\ell} \\mathbf T_i^{-1},
```

where ``\\ell`` is the length of the line.

# Arguments

- `parameters`: series impedance and shunt admittance of the line, at the frequencies where
  they are built from its modes.
- `frequencies`: frequencies of the modes \\[Hz\\]. They include those of `parameters`.
- `roots`: the modes, `Γ` \\[1/m\\] by mode and frequency and the current vectors `Ti` by
  conductor, mode and frequency.
- `trace`: the steps of the loop of the modes by mode and frequency. The arrays are empty
  where the computation did not record them.

# Returns

- A [`PropagationParameters`](@ref) record, with `Yc` \\[S\\] and `H` computed.
"""
function PropagationParameters(
        parameters::LineParameters, frequencies::AbstractVector{<:Real},
        roots::NamedTuple{(:Γ, :Ti)}, trace::NamedTuple)
    (; Γ, Ti) = roots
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
alpha(propagation::PropagationParameters) = real.(propagation.roots.Γ)

"""
$(TYPEDSIGNATURES)

Return the imaginary part of the root of each mode, ``\\beta = \\operatorname{Im} \\Gamma``.
At a frequency of the line parameters, it is the phase constant of the mode.

# Arguments

- `propagation`: the line in its modes.

# Returns

- The phase constants \\[rad/m\\], mode × frequency, NaN where a search did not find a root.
"""
beta(propagation::PropagationParameters) = imag.(propagation.roots.Γ)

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
