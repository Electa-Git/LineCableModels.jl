# Electromagnetic transients

```@meta
CurrentModule = LineCableModels
```

The electromagnetic transients of a network are computed in the time domain by programs such as
ATP-EMTP, whose circuits are drawn in [ATPDraw](https://www.atpdraw.net). The module `ATPDraw` of this
package writes a cable or an overhead line for the line and cable component (LCC) of that program, in
one of two forms:

| Form | Call | Matrices computed by | Cables |
| --- | --- | --- | --- |
| matrices of a result | `ATPDraw.write(path, line)` | this package | of any construction |
| cables of a problem | `ATPDraw.write(path, problem, formulation; line_length)` | ATPDraw or ATP | coaxial, side by side or in one pipe |

The matrices contain the formulas and the backend of the result. The cables of a problem can be changed in the
dialog of ATPDraw, and their matrices are computed by the formulas of that program.

## Cable of a network

A cable is declared once, as for a computation of its line parameters:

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

## Matrices of a result

The component requires the matrices over the frequencies of the transient, about three per decade:

```julia
frequencies = 10.0 .^ range(0, 6; length = 19)
problem = LineParametersProblem(system, earth; frequencies)
line = compute(problem, CoaxialFormulation())
ATPDraw.write("trefoil_matrices.xml", line)
```

The file is read in the dialog of the LCC component, with the options *Internal calculation* and *Matrix
import*. The length of the line is entered there. The phases of the component are the rows of the matrices, in the
order of `line.terminals`. Here they are the core and the sheath of the first cable, then those of the second
and the third. Keep as many phases as rows, six here, and ground the sheaths at their nodes. With three phases, the component would ground the last three rows,
among them two cores.

A result of [`FEM`](@ref) is written by the same call.

## Cables of a problem

The same system is written as an ATPDraw project that contains the component. The following line is 1 km long, as a
π circuit at 50 Hz:

```julia
ATPDraw.write("trefoil_cables.xml", problem, CoaxialFormulation();
    line_length = 1.0e3, frequency = 50.0)
```

Each conductor of the component is a tube with one homogeneous insulation. The radii and the materials are those of
the [`CableData`](@ref) of each cable, and the layers between two conductors are reduced to one by the
equations of [`write`](@ref LineCableModels.ATPDraw.write). The resistivities are those at the temperature
of the problem.

The phases are the three cores and then the three sheaths. The nodes have the conductor index of `connections` in their
names. The sheath with the index 4 has the node `C4SND` at the sending end and `C4RCV` at the receiving end. In
ATPDraw, connect these nodes to the earth or to the other sheaths.

## Cables in a pipe

A system of one cable that contains others, with one conductor around them, is written as an *enclosing pipe*. It
can be a pipe-type cable or a three-core cable with its armour:

```julia
phase(name) = begin
    conductor = Terminal(name, core(aluminum; r = 19.5e-3))
    Group(conductor, insulation(conductor, xlpe; t = 8.5e-3))
end
steel = Material(:conductor; electric = (; rho = 7.0e-8, mu_r = 10, alpha = 0.0045))
bundle = Enclosure(:filler, Circular(62.0e-3), xlpe,
    cores(phase.((:a, :b, :c)); r = 2 * 28.0e-3 / sqrt(3)))
pipe = Terminal(:pipe, sheath(bundle, steel; t = 3.0e-3))
design = build(CableDesign, "pipe-type cable", bundle, pipe, jacket(pipe, xlpe; t = 5.0e-3))
system = build(CableSystem, [design], [Placement(0.0, -1.0)];
    connections = [[:a => 1, :b => 2, :c => 3, :pipe => 4]], id = "pipe")
problem = LineParametersProblem(system, earth; frequencies = [50.0])
ATPDraw.write("pipe.xml", problem, CoaxialFormulation(); line_length = 1.0e3)
```

## Approximations of the component

The component has fewer parameters than the cable in these cases, and the matrices of a result do not have
these approximations:

- **Helical wires.** The axial field of a wire screen or an armour changes the self and the mutual impedances
  of the conductors, and the component has one permeability per insulation. The impedance of the loop of two
  neighboring conductors and the mutual impedance of the two outermost ones are those of the cable. The
  other self and mutual impedances of the cable are approximate.
- **Several dielectrics in a pipe.** The component has one permittivity between the cables and the pipe. The
  conductance of these dielectrics is left out.
- **Helical armour around the cables.** The axial field of a pipe or an armour around other cables is left out.
- **Earth.** The component has one resistivity. It is that of the equivalent earth at `frequency`.

The component does not describe a cable with sector-shaped cores, cables in a covering without metal or a cable of
more than three concentric conductors. `ATPDraw.write` then throws an `ArgumentError`. Write the matrices of
the result of such a cable.
