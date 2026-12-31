"""
    LineCableModelsPowerDynamicsExt

Convert the π circuit of a cable or an overhead line to a line of PowerDynamics. The component
`PiLine(circuit; name, Vbase)` is a branch to combine with others, and
`compile_line(circuit; Vbase, src, dst)` returns the line between two buses.
"""
module LineCableModelsPowerDynamicsExt

import PowerDynamics: compile_line
import PowerDynamics.Library: PiLine
using LineCableModels: PiModel, admittance, fortescue, impedance
using PowerDynamics: Zbase, get_Sbase, get_fbase

"""
    positive(circuit, k)

Return the elements of a π circuit of three phases in the positive sequence, at its frequency `k`: the
series impedance of the last end \\[Ω\\], and the shunt admittances of the first and of the last end
\\[S\\].
"""
function positive(sequences::PiModel{K, T, :sequences}, k) where {K, T}
    Y = admittance(sequences)
    return impedance(sequences).last[2, 2, k], Y.first[2, 2, k], Y.last[2, 2, k]
end

function positive(circuit::PiModel{K, T, :conductors}, k) where {K, T}
    positive(fortescue(circuit), k)
end

"""
    PiLine(circuit::PiModel; name, Vbase, kwargs...)

Return the `PiLine` of PowerDynamics for the positive sequence of a π circuit. The first end of the
circuit is the `src` end of the line. The `circuit` has three phases, or it is the result of
`fortescue` for them. `PiLine` has one series impedance, that of the last end of the circuit.

`Vbase` is that of the bus at the `src` end, between lines \\[kV\\]. The power base is `get_Sbase()` of
PowerDynamics. The other keywords are those of `PiLine` in PowerDynamics.

The circuit is read at the frequency `get_fbase()` of PowerDynamics. The method throws an
`ArgumentError` when the circuit does not have this frequency or three phases.

# Examples

A cable between two buses with the bases 380 kV and 400 kV:

```julia
cable = Library.PiLine(circuit; name = :cable, Vbase = 380.0, r_dst = 400 / 380)
```
"""
function PiLine(circuit::PiModel; name, Vbase, kwargs...)
    length(circuit.terminals) == 3 || throw(ArgumentError(
        "a PiLine has three phases, and the circuit has the rows " *
        "$(join(circuit.terminals, ", ")). Give the circuit of one cable system, with its " *
        "sheaths grounded in the route, as in bothends(line, line_length, :sheath)"))
    # `get_fbase()` is 59.99999999999999 after `set_fbase!(60)`, because it is stored in rad/s.
    k = findfirst(≈(get_fbase()), circuit.frequencies)
    isnothing(k) && throw(ArgumentError(
        "the circuit has no frequency of $(round(get_fbase(); digits = 6)) Hz, that of " *
        "PowerDynamics. Add it to the `frequencies` of the LineParametersProblem, or set that of " *
        "PowerDynamics by `set_fbase!`"))
    base = Zbase(get_Sbase(), Vbase)
    z, y1, y2 = positive(circuit, k)
    z, y1, y2 = z / base, y1 * base, y2 * base
    return PiLine(; name, R = real(z), X = imag(z), G_src = real(y1), B_src = imag(y1),
        G_dst = real(y2), B_dst = imag(y2), kwargs...)
end

"""
    compile_line(circuit::PiModel; Vbase, src, dst, kwargs...)

Return the line of a PowerDynamics network between the buses `src` and `dst`, with the positive
sequence of a π circuit. Its only branch is `PiLine(circuit; name = :piline, Vbase)`. The other keywords
are those of `compile_line` in PowerDynamics.

`Vbase` is that of the two buses, between lines \\[kV\\]. PowerDynamics also uses it for the voltages in
kV and the currents in kA at the ends of the line.

# Examples

A cable of 12 km with cross-bonded sheaths, between two buses of 30 kV:

```julia
circuit = ExactPi(repeat(crossbonded(line, (500, 500, 500), :sheath), 8))
source = pfSlack(V = 1.0; vidx = 1, Vbase = 30.0)
load = pfPQ(P = -0.2, Q = -0.05; vidx = 2, Vbase = 30.0)
cable = compile_line(circuit; Vbase = 30.0, src = 1, dst = 2)
solve_powerflow(Network([source, load], [cable]))
```
"""
function compile_line(circuit::PiModel; Vbase, kwargs...)
    return compile_line(PiLine(circuit; name = :piline, Vbase);
        src₊Vbase = Vbase, dst₊Vbase = Vbase, kwargs...)
end

end
