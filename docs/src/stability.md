# Impedance-based stability

```@meta
CurrentModule = LineCableModels
```

The impedances at the buses of a network of converters, and the stability of the network, are computed by
[PowerImpedance.jl](https://github.com/Electa-Git/PowerImpedance.jl). The extension for that package computes
the lines of the network from the design of a cable or an overhead line, its laying and the earth. The formulas
are those of this package.

## Loading the extension

The extension is loaded by `using LineCableModels, PowerImpedance`. It requires PowerImpedance 0.4.

Both packages export the names `compute` and `impedance`, with different meanings. In a session with
both packages, import the one that you call:

```julia
using LineCableModels, PowerImpedance
using PowerImpedance: compute, impedance
```

## Cable of a network

A cable is declared once, as for a computation of its line parameters. Each core and each sheath has
a conductor index:

```julia
aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00403))
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
design = @design "18/30 kV, 630 mm² Al" begin
    @terminal :core begin
        core(aluminum; r = 14.16e-3)
    end
    insulation(below, xlpe; t = 9.6e-3)
    @terminal :sheath begin
        sheath(below, copper; t = 0.3e-3)
    end
    jacket(below, xlpe; t = 2.5e-3)
end
placements = trefoil(design; spacing = 2r_ex(boundary(design)), at = Placement(0.0, -1.0))
system = build(CableSystem, fill(design, 3), placements;
    connections = [[:core => k, :sheath => k + 3] for k in 1:3], id = "trefoil")
earth = homogeneous(electric = (; rho = 100.0))
```

The function `cable` of PowerImpedance returns the line of the network for this system. Its last argument
is a function of the line parameters that returns the route of the line from `side1` to `side2`. The
route contains the length of the cable and the bonding of its sheaths, and is built by the functions of
[Line models](theory/line-models.md). The following cable is 10 km long, with sheaths grounded at its two
ends. The rest of the study is written as for any other line:

```julia
using PowerImpedance.NetworkBuilder: Bus, define

solid(line) = bothends(line, 10e3, :sheath)
elements = (
    grid = ac_source(v = 30 * sqrt(2 / 3)),
    line = cable(system, earth, CoaxialFormulation(), solid),
    load = impedance(z = 4.5, conductors = 3)
)
topology = (
    Bus(:sending; ports = ((:grid, :ac), (:line, :side1)), domain = ACDQ),
    Bus(:receiving; ports = ((:line, :side2), (:load, :side1)), domain = ACDQ),
    Bus(:gnd; ports = ((:load, :side2),), domain = ACDQ)
)
network = define(elements, topology; options = (; voltageBase = 30 / sqrt(3)))
state = compute(PowerFlowProblem(network), ACDCPowerFlow())
state.operating_point[:grid].ac                      # power of the source [MW, Mvar]

problem = PowerImpedanceProblem(network; nodes = [:receivingd, :receivingq],
    frequency_range = (1.0, 5e3, 200))
compute(problem, NodalImpedance()).response          # impedance at the load in the dq frame [Ω]
```

A cable with cross-bonded sheaths has another route, here of eight major sections of 1.5 km:

```julia
major(line) = repeat(crossbonded(line, (500, 500, 500), :sheath), 8)
line = cable(system, earth, CoaxialFormulation(), major)
```

The laying or the design can change along the line. The function of the route then computes the line
parameters of the other laying at the frequency of `line`. In the following cable, the third minor
section of each major section lies flat:

```julia
flat = build(CableSystem, fill(design, 3), [Placement(x, -1.0) for x in (-0.2, 0.0, 0.2)];
    connections = [[:core => k, :sheath => k + 3] for k in 1:3], id = "flat")
function mixed(line)
    other = LineCableModels.compute(
        LineParametersProblem(flat, earth; line.frequencies), CoaxialFormulation())
    sections = [Section(line, 500), Section(line, 500), Section(other, 500)]
    return repeat(crossbonded(sections, :sheath), 8)
end
line = cable(system, earth, CoaxialFormulation(), mixed)
```

`cable` also calls this function once at 50 Hz, to count the conductors of the line.

An overhead line is returned by `overhead_line(system, earth, formulation, route)`, with the same
arguments. The subconductors of a bundle have one index, and the earth wires are grounded in the route,
as in `repeat(bothends(line, 400, :shield), 125)` for 50 km with a tower each 400 m.

## Formulas of the line

Every formula of [`CoaxialFormulation`](@ref) is accepted but those of the slot `modes`. The following line
has the earth-return impedance of Carson and an earth with frequency-dependent properties:

```julia
line = overhead_line(tower, earth,
    CoaxialFormulation(earth_impedance = :carson1926, earth_properties = :cigre2019),
    line -> repeat(bothends(line, 400, :shield), 125))
```

The impedance and the admittance are computed at each frequency at which the network is evaluated. No
table is interpolated. For an impedance in the dq frame at the frequency ``f``, PowerImpedance evaluates
the line at ``f + 50`` Hz and ``f - 50`` Hz. For a power flow in direct current it evaluates it at
``1.6 \times 10^{-7}`` Hz.

With [`FEM`](@ref), each of these frequencies is one finite-element computation per laying, two per
frequency of a study in the dq frame.

## Conductors of the line

A line of PowerImpedance has the same conductors at its two ends, those that the route connects at both:

- With three conductors, the ports `side1` and `side2` have the domain `ACABC`. With one or two, they have
  the domain `DC_CM`. More than three throw an `ArgumentError`, as for
  a cable whose sheaths are not grounded.
- The phases a, b and c are the three conductors in the order in which the `connections` of the system
  first name them. The core of the first cable is the phase a, also where its index is 2.
- The two ends of a route can be unlike, as for sheaths grounded at one end. The port `side1` is the
  first end of the route and `side2` the last.
- In a power flow, PowerImpedance 0.4.0 gives both ends the shunt admittance of `side2`. With unlike
  ends, the power flow is then wrong, and the impedance scan is right.
- The numbers have no uncertainty. For a system or an earth with a `±`, the network throws an
  `ArgumentError` with [`CoaxialFormulation`](@ref). With [`FEM`](@ref), the line is computed from the
  nominal values.
