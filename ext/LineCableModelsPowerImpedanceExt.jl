"""
    LineCableModelsPowerImpedanceExt

Build the cables and overhead lines of a PowerImpedance network from their design and laying, with the
formulas of this package. The methods `cable(system, earth, formulation, route)` and
`overhead_line(system, earth, formulation, route)` return a line of the network, with the ports
`side1` and `side2`.
"""
module LineCableModelsPowerImpedanceExt

import PowerImpedance: bases, cable, electricalconnections, eval_abcd, eval_parameters,
                       overhead_line
using LineCableModels: AbstractFormulation, CableSystem, EarthModel, ExactPi,
                       LineParameters,
                       LineParametersProblem, NominalPi, compute, initialize_buffers
using LinearAlgebra: I
using PowerImpedance: ACABC, DC_CM, Port, Transmission_line

"""
    TransmissionLine

Transmission line of a PowerImpedance network, computed at each frequency from the line parameters of
`system` and the function `route`.
"""
struct TransmissionLine{
    S <: CableSystem, E <: EarthModel, F <: AbstractFormulation, R, T <: Real} <:
       Transmission_line
    "Cables or conductors of the line in one cross-section."
    system::S
    "Air and the earth below it."
    earth::E
    "Formulation of the line parameters."
    formulation::F
    "Function `route(line)` that returns the route of the line from `side1` to `side2`."
    route::R
    "Temperature of every conductor and dielectric \\[°C\\]."
    temperature::T
    "Number of conductors at each end of the line."
    conductors::Int
end

function TransmissionLine(system, earth, formulation, route, temperature)
    formulation.modes === () || throw(ArgumentError(
        "a line of PowerImpedance is not computed with a formula in `modes`. Give a " *
        "formulation without `modes`"))
    # PowerImpedance takes the ports before the first frequency. The connections of a route depend on
    # the labels of the conductors alone, so those of a line with unit matrices are the same. The line
    # has the frequency 50 Hz because `route` can compute another laying at `line.frequencies`.
    (; terminals) = initialize_buffers(Float64, system).bundle
    n = length(terminals)
    unit = reshape(Matrix{ComplexF64}(I, n, n), n, n, 1)
    circuit = NominalPi(route(
        LineParameters{Float64}(unit, unit, [50.0], terminals, formulation, (;))))
    length(circuit.terminals) <= 3 || throw(ArgumentError(
        "a line of PowerImpedance has one to three conductors, and the route of the system " *
        "$(system.id) has $(join(circuit.terminals, ", ")) at both ends. Ground the " *
        "sheaths and the earth wires in the route, as in bothends(line, line_length, :sheath)"))
    return TransmissionLine(
        system, earth, formulation, route, temperature, length(circuit.terminals))
end

"""
    cable(system, earth, formulation, route; temperature = 20)

Return a cable of a PowerImpedance network from its design, its laying, the earth and the bonding of its
sheaths.

# Arguments

- `system`: the `CableSystem`.
- `earth`: the `EarthModel`.
- `formulation`: a `CoaxialFormulation`, or `FEM` with one finite-element computation per frequency.
- `route`: a function `route(line)` that returns the route of the cable from `side1` to `side2`, by
  `bothends`, `singlepoint`, `crossbonded`, `transposed` or a vector of `Section`. `line` contains the
  line parameters of `system` at one frequency. Where the laying or the design changes along the cable,
  the function computes the line parameters of the other system at `line.frequencies`. One to three
  conductors are connected at the two ends of the route. Three are the phases a, b and c in the order in
  which `connections` first names them.

# Keywords

- `temperature`: temperature of every conductor and dielectric \\[°C\\]. Default: `20`.

# Returns

- A line with the ports `side1` and `side2`. The ports have the domain `ACABC` for three conductors, and
  `DC_CM` for one or two.

# Errors

- Throws `ArgumentError` when the route has more than three conductors at both ends, or when the
  `formulation` has a formula in `modes`.

# Examples

```julia
earth = homogeneous(electric = (; rho = 100.0))
solid = cable(system, earth, CoaxialFormulation(), line -> bothends(line, 12e3, :sheath))
major = cable(system, earth, CoaxialFormulation(),
    line -> repeat(crossbonded(line, (500, 500, 500), :sheath), 8))

# The third minor section lies flat.
function mixed(line)
    other = compute(LineParametersProblem(flat, earth; line.frequencies), CoaxialFormulation())
    return crossbonded(
        [Section(line, 500), Section(line, 500), Section(other, 500)], :sheath)
end
cable(system, earth, CoaxialFormulation(), mixed)
```
"""
function cable(
        system::CableSystem, earth::EarthModel, formulation::AbstractFormulation, route;
        temperature::Real = 20)
    return TransmissionLine(system, earth, formulation, route, temperature)
end

"""
    overhead_line(system, earth, formulation, route; temperature = 20)

Return an overhead line of a PowerImpedance network from its conductors, their positions, the earth and
the connections of its earth wires. The arguments, the result and the errors are those of
`cable(system, earth, formulation, route)`. The subconductors of a bundle have the same index.

# Examples

```julia
spans(line) = repeat(bothends(line, 400, :shield), 125)     # 50 km, grounded at each tower
line = overhead_line(tower, homogeneous(electric = (; rho = 100.0)),
    CoaxialFormulation(earth_impedance = :carson1926), spans)
```
"""
function overhead_line(system::CableSystem, earth::EarthModel,
        formulation::AbstractFormulation, route; temperature::Real = 20)
    return TransmissionLine(system, earth, formulation, route, temperature)
end

function electricalconnections(line::TransmissionLine)
    port = Port(line.conductors == 3 ? ACABC : DC_CM)
    return (side1 = port, side2 = port)
end

bases(::TransmissionLine) = nothing

# The line parameters at `s = j2πf`, with f > 0. In the dq frame, PowerImpedance evaluates a line at the
# frequency of the study plus and minus 50 Hz, and the second can be negative. The matrices at -f are the
# conjugates of those at f, and the two functions below return these.
function line_parameters(line::TransmissionLine, s::Complex)
    (; system, earth, formulation, temperature) = line
    problem = LineParametersProblem(
        system, earth; temperature, frequencies = [imag(s) / 2π])
    return compute(problem, formulation)
end

"""
    eval_parameters(line::TransmissionLine, s)

Return the series impedance \\[Ω/m\\] and the shunt admittance \\[S/m\\] of the line at `s = j2πf`,
with the sheaths and the earth wires as conductors.
"""
function eval_parameters(line::TransmissionLine, s::Complex)
    imag(s) < 0 && return conj.(eval_parameters(line, conj(s)))
    (; Z, Y) = line_parameters(line, s)
    return Z[:, :, 1], Y[:, :, 1]
end

"""
    eval_abcd(line::TransmissionLine, s)

Return the matrix ``[A \\, B; C \\, D]`` of the line at `s = j2πf`, from the exact π circuit of its
route. With ``\\mathbf Y_{s1}`` the series admittance in the current into `side1`, ``\\mathbf Z_2`` the
series impedance in the current into `side2`, and ``\\mathbf Y_1`` and ``\\mathbf Y_2`` the shunt
admittances of the two sides,

```math
\\mathbf A = \\mathbf I + \\mathbf Z_2 \\mathbf Y_2, \\quad \\mathbf B = \\mathbf Z_2, \\quad
\\mathbf C = \\mathbf Y_{s1} \\mathbf Z_2 \\mathbf Y_2 + \\mathbf Y_1 \\mathbf A, \\quad
\\mathbf D = (\\mathbf Y_{s1} + \\mathbf Y_1) \\mathbf Z_2.
```
"""
function eval_abcd(line::TransmissionLine, s::Complex)
    imag(s) < 0 && return conj(eval_abcd(line, conj(s)))
    (; Yseries, Yshunt) = ExactPi(line.route(line_parameters(line, s)))
    Ys, Y1, Y2 = Yseries.first[:, :, 1], Yshunt.first[:, :, 1], Yshunt.last[:, :, 1]
    Z = inv(Yseries.last[:, :, 1])
    A = I + Z * Y2
    return [A Z; Ys * Z * Y2+Y1 * A (Ys + Y1)*Z]
end

end
