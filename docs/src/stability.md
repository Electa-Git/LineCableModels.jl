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

A cable is declared once, as for a computation of its line parameters. The length of the line is the
`line_length` of the system:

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
    connections = [[:core => k, :sheath => 0] for k in 1:3], id = "trefoil",
    line_length = 12e3)
earth = homogeneous(electric = (; rho = 100.0))
```

The function `cable` of PowerImpedance returns the line of the network for this system. The rest of the
study is written as for any other line:

```julia
using PowerImpedance.NetworkBuilder: Bus, define

elements = (
    grid = ac_source(v = 30 * sqrt(2 / 3)),
    line = cable(system, earth, CoaxialFormulation()),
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

An overhead line is returned by `overhead_line(system, earth, formulation)`, with the same arguments. The
subconductors of a bundle have one index, and the earth wires have the index 0.

## Formulas of the line

Every formula of [`CoaxialFormulation`](@ref) is accepted but those of the slot `modes`. The following line
has the earth-return impedance of Carson and an earth with frequency-dependent properties:

```julia
line = overhead_line(tower, earth,
    CoaxialFormulation(earth_impedance = :carson1926, earth_properties = :cigre2019))
```

The impedance and the admittance are computed at each frequency at which the network is evaluated. No
table is interpolated. For an impedance in the dq frame at the frequency ``f``, PowerImpedance evaluates
the line at ``f + 50`` Hz and ``f - 50`` Hz. For a power flow in direct current it evaluates it at
``1.6 \times 10^{-7}`` Hz.

With [`FEM`](@ref), each of these frequencies is one finite-element computation, two per frequency of a
study in the dq frame.

## Conductors of the line

A line of PowerImpedance is uniform and has the same conductors at its two ends:

- With three conductors, the ports `side1` and `side2` have the domain `ACABC`. With one or two, they have
  the domain `DC_CM`. More than three throw an `ArgumentError`.
- The phases a, b and c are the three conductors in the order in which the `connections` of the system
  first name them. The core of the first cable is the phase a, also where its index is 2.
- The sheaths and the earth wires on the index 0 are grounded along the line. The connections of
  [Line models](theory/line-models.md), such as the cross-bonding of sheaths, are not available for these
  lines.
- The numbers have no uncertainty. For a system or an earth with a `±`, the network throws an
  `ArgumentError` with [`CoaxialFormulation`](@ref). With [`FEM`](@ref), the line is computed from the
  nominal values.
