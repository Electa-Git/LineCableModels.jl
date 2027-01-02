# Power-system dynamics

```@meta
CurrentModule = LineCableModels
```

The power flow and the electromechanical transients of a network are computed by
[PowerDynamics.jl](https://github.com/JuliaEnergy/PowerDynamics.jl). With the extension for that
package, a line of the network is obtained from the π circuit of a cable or an overhead line, at the
frequency of the network or over a range of frequencies.

## Loading the extension

The extension is loaded by `using LineCableModels, PowerDynamics`. It requires PowerDynamics 5.1.

Both packages export the name `Terminal`, with different meanings. In a script that declares a cable
with [`Terminal`](@ref), import that of this package. The library of PowerDynamics is not exported and
is imported by its name:

```julia
using LineCableModels, PowerDynamics
using LineCableModels: Terminal
using PowerDynamics: Library
```

## Cable between two buses

The line parameters are computed at the frequency of the network. The cable below has a length of
12 km and cross-bonded sheaths in eight major sections, and its π circuit is that of
[Line models](theory/line-models.md):

```julia
line = compute(problem, CoaxialFormulation())        # `frequencies` of the problem contains 50.0
circuit = ExactPi(repeat(crossbonded(line, (500, 500, 500), :sheath), 8))
```

The function `compile_line` returns the line between two buses, and the rest of the study is written as
for any other line:

```julia
source = pfSlack(V = 1.0; vidx = 1, Vbase = 30.0)
load = pfPQ(P = -0.2, Q = -0.05; vidx = 2, Vbase = 30.0)
cable = compile_line(circuit; Vbase = 30.0, src = 1, dst = 2)

network = Network([source, load], [cable])
state = solve_powerflow(network)
state[VIndex(2, :busbar₊u_kV)]                       # voltage at the load [kV]
state[EIndex(1, :piline₊R)]                          # resistance of the cable per unit
```

The elements of the circuit are divided by the bases of the network:

- The voltage is the keyword `Vbase` of the line, in kV between lines. It is that of its buses, and not
  the rated voltage of the cable.
- The power is that of `set_Sbase!`, 100 MVA by default.
- The frequency is that of `set_fbase!`, 50 Hz by default. A circuit without this frequency throws an
  `ArgumentError`.

PowerDynamics reads the power and the frequency when a line or a bus is built, so set them before.

## Cable as a component

The method `PiLine(circuit; name, Vbase)` returns the component of PowerDynamics in place of the line.
Use it for a branch that contains more than the cable, such as a breaker, or for two cables in
parallel:

```julia
cable1 = Library.PiLine(circuit; name = :cable1, Vbase = 30.0)
cable2 = Library.PiLine(circuit; name = :cable2, Vbase = 30.0)
cables = compile_line(MTKLine(cable1, cable2); src = 1, dst = 2)
```

The other keywords of the component are those of PowerDynamics. One of them, `r_dst`, joins two grids
with unlike bases, such as 380 kV and 400 kV. `Vbase` is then that of the bus `src`, and `r_dst` is the
base of the bus `dst` divided by it:

```julia
cable = Library.PiLine(circuit; name = :cable, Vbase = 380.0, r_dst = 400 / 380)
border = compile_line(cable; src = 1, dst = 2)
```

## Frequency-dependent cable

The resistance and the inductance of a cable depend on the frequency, by the skin effect and by the
currents in the sheaths and in the earth. They determine the damping of the oscillations between the
cable and a converter. For such a study, divide the cable into sections and give `compile_line` a vector
with the circuit of each section, in order from `src` to `dst`. The frequencies of the line parameters are
those of the study, and that of the network is one of them:

```julia
frequencies = sort([50.0; exp10.(range(0, log10(5000); length = 50))])
line = compute(LineParametersProblem(system, earth; frequencies), CoaxialFormulation())

section = NominalPi(bothends(line, 3e3, :sheath))    # 3 km, sheaths grounded at both ends
cable = compile_line(fill(section, 4); Vbase = 30.0, src = 1, dst = 2)
```

The line is the cascade of its sections, with a series impedance between the shunt admittances. Each
series impedance is that of several RL branches in parallel, the model of
[Beerten2016](@cite). Their resistances and reactances are fitted to the series impedance of the
circuits over their frequencies. They are positive, so that the line is passive at every frequency. The
voltages of the shunts and the currents of the branches are states of the line.

`solve_powerflow` and `initialize_from_pf` take the line as it is. Its model for the power flow is the
`PiLine` with the same currents at the frequency of the network:

```julia
source = compile_bus(Library.SlackAlgebraic(; name = :source);
    vidx = 1, pf = pfSlack(V = 1.0), Vbase = 30.0)
load = compile_bus(Library.ConstantYLoad(; name = :load);
    vidx = 2, pf = pfPQ(P = -0.2, Q = -0.05), Vbase = 30.0)

network = Network([source, load], [cable])
state = initialize_from_pf(network)
jacobian_eigenvals(state)                            # frequencies and damping of the network [1/s]
```

Choose the load with care. A load of constant power, such as `PQLoad`, is unstable at the end of a line
whose currents are states. This is so for `DynamicSeriesRLBranch` of PowerDynamics too.

The cable of this page has a length of 12 km. The table gives the largest error of the currents into its
two ends, with a voltage at one end and the other end short-circuited. The reference is the
[`ExactPi`](@ref LineCableModels.Engine.LineModels.ExactPi) of the whole cable:

| Sheaths | Sections | 250 Hz | 1 kHz | 2.5 kHz |
|---|---|---|---|---|
| grounded at both ends | 2 of 6 km | 0.08 % | 0.5 % | 3 % |
| grounded at both ends | 4 of 3 km | 0.03 % | 0.1 % | 0.7 % |
| grounded at both ends | 8 of 1.5 km | 0.02 % | 0.04 % | 0.1 % |
| cross-bonded | 8 of 1.5 km | 0.4 % | 4 % | 15 % |

At 50 Hz the error is less than 0.005 % in each row. With the resistance and the inductance of 50 Hz at
all frequencies, the error of the cable with grounded sheaths is 65 % at 250 Hz.

- A section of a cross-bonded cable is a major section, as in
  `NominalPi(crossbonded(line, (500, 500, 500), :sheath))`. Its error is larger, because the line has no
  coupling between the positive sequence and the others at the joints of the major sections.
- The sections can be unlike, such as those of a cable followed by an overhead line. They have the same
  frequencies.
- The capacitance and the conductance are constant, those at the frequency of the network.
- A circuit with one frequency gives a line with constant resistance, inductance and capacitance.

## Circuit of the line

Both lines represent the positive sequence. The component `PiLine` is algebraic. It has the circuit at
the frequency of the network, with one series impedance and a shunt admittance at each end:

- The circuit has three conductors at its two ends, the phases, or it is the result of
  [`fortescue`](@ref LineCableModels.Engine.LineModels.fortescue) for them. Any other number throws an
  `ArgumentError`, such as that of a cable whose sheaths are not grounded.
- The first end of the route is at the bus `src`. Each shunt admittance is that of its end.
- The series impedance is that of the current into the last end. In a cross-bonded cable it differs
  from that of the first end, by 0.02 % for the resistance of the cable above.
- The couplings between the sequences are left out. They are zero for transposed phases.
- The numbers have no uncertainty. For a circuit computed from inputs with a `±`, the power flow of
  PowerDynamics throws a `MethodError`.
