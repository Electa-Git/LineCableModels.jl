"""
    LineCableModelsPowerImpedanceExt

Build the cables and overhead lines of a PowerImpedance network from their design and laying, with the
formulas of this package. The methods `cable(system, earth, formulation)` and
`overhead_line(system, earth, formulation)` return a line of the network, with the ports `side1` and
`side2`.
"""
module LineCableModelsPowerImpedanceExt

import PowerImpedance: bases, cable, electricalconnections, eval_abcd, eval_parameters,
                       overhead_line
using LineCableModels: AbstractFormulation, CableSystem, EarthModel, ExactPi,
                       LineParametersProblem, compute, initialize_buffers
using LineCableModels.Engine.LineModels: circuit
using LinearAlgebra: I
using PowerImpedance: ACABC, DC_CM, Port, Transmission_line

"""
    TransmissionLine

Transmission line of a PowerImpedance network, with one cross-section along its length.
"""
struct TransmissionLine{
    S <: CableSystem, E <: EarthModel, F <: AbstractFormulation, T <: Real} <:
       Transmission_line
    "Cables or conductors of the line in one cross-section, with the length of the line."
    system::S
    "Air and the earth below it."
    earth::E
    "Formulation of the line parameters."
    formulation::F
    "Temperature of every conductor and dielectric \\[°C\\]."
    temperature::T
    "Labels of the conductors at each end of the line."
    terminals::Vector{String}
end

function TransmissionLine(system, earth, formulation, temperature)
    formulation.modes === () || throw(ArgumentError(
        "a line of PowerImpedance is not computed with a formula in `modes`. Give a " *
        "formulation without `modes`"))
    (; terminals) = initialize_buffers(Float64, system, formulation.options).kron
    length(terminals) <= 3 || throw(ArgumentError(
        "a line of PowerImpedance has one to three conductors, and the system $(system.id) has " *
        "$(join(terminals, ", ")). Connect its sheaths and earth wires to the index 0, as in " *
        "[:core => 1, :sheath => 0]"))
    return TransmissionLine(system, earth, formulation, temperature, terminals)
end

"""
    cable(system, earth, formulation; temperature = 20)

Return a cable of a PowerImpedance network from its design, its laying and the earth.

# Arguments

- `system`: the `CableSystem`, with the length of the line in `line_length` \\[m\\]. One to three of
  its conductors have an index `k ≥ 1`. Three are the phases a, b and c in the order in which
  `connections` first names them. The terminals on the index 0, such as the sheaths, are grounded along
  the line.
- `earth`: the `EarthModel`.
- `formulation`: a `CoaxialFormulation`, or `FEM` with one finite-element computation per frequency.

# Keywords

- `temperature`: temperature of every conductor and dielectric \\[°C\\]. Default: `20`.

# Returns

- A line with the ports `side1` and `side2`. The ports have the domain `ACABC` for three conductors, and
  `DC_CM` for one or two.

# Errors

- Throws `ArgumentError` when the line has more than three conductors, or when the `formulation` has a
  formula in `modes`.

# Examples

```julia
line = cable(system, homogeneous(electric = (; rho = 100.0)), CoaxialFormulation())
```
"""
function cable(system::CableSystem, earth::EarthModel, formulation::AbstractFormulation;
        temperature::Real = 20)
    return TransmissionLine(system, earth, formulation, temperature)
end

"""
    overhead_line(system, earth, formulation; temperature = 20)

Return an overhead line of a PowerImpedance network from its conductors, their positions and the earth.
The arguments, the result and the errors are those of `cable(system, earth, formulation)`. The
subconductors of a bundle have the same index, and the earth wires have the index 0.

# Examples

```julia
line = overhead_line(tower, homogeneous(electric = (; rho = 100.0)),
    CoaxialFormulation(earth_impedance = :carson1926))
```
"""
function overhead_line(system::CableSystem, earth::EarthModel,
        formulation::AbstractFormulation; temperature::Real = 20)
    return TransmissionLine(system, earth, formulation, temperature)
end

function electricalconnections(line::TransmissionLine)
    port = Port(length(line.terminals) == 3 ? ACABC : DC_CM)
    return (side1 = port, side2 = port)
end

bases(::TransmissionLine) = nothing

"""
    eval_parameters(line::TransmissionLine, s)

Return the series impedance \\[Ω/m\\] and the shunt admittance \\[S/m\\] of the line at `s = j2πf`.
"""
function eval_parameters(line::TransmissionLine, s::Complex)
    (; system, earth, formulation, temperature) = line
    f = imag(s) / 2π
    problem = LineParametersProblem(system, earth; temperature, frequencies = [abs(f)])
    (; Z, Y) = compute(problem, formulation)
    # In the dq frame, PowerImpedance evaluates a line at the frequency of the study plus and minus 50 Hz, and
    # the second can be negative. The matrices of the line at -f are the conjugates of those at f.
    return f < 0 ? (conj(Z[:, :, 1]), conj(Y[:, :, 1])) : (Z[:, :, 1], Y[:, :, 1])
end

"""
    eval_abcd(line::TransmissionLine, s)

Return the matrix ``[A \\, B; C \\, D]`` of the line at `s = j2πf`, from its exact π circuit. With
``\\mathbf Z`` the series impedance of the circuit and ``\\mathbf Y`` the shunt admittance at each end,

```math
\\mathbf A = \\mathbf I + \\mathbf Z \\mathbf Y, \\quad \\mathbf B = \\mathbf Z, \\quad
\\mathbf C = 2 \\mathbf Y + \\mathbf Y \\mathbf Z \\mathbf Y, \\quad
\\mathbf D = \\mathbf I + \\mathbf Y \\mathbf Z.
```
"""
function eval_abcd(line::TransmissionLine, s::Complex)
    Yseries, Y = circuit(ExactPi, eval_parameters(line, s)..., line.system.line_length)
    Z = inv(Yseries)
    return [I+Z * Y Z; 2Y+Y * Z * Y I+Y * Z]
end

end
