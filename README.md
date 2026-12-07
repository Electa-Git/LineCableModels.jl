# LineCableModels.jl

<img src="docs/src/assets/logo.svg" align="left" width="150" alt="LineCableModels.jl logo" />

[![Coverage](https://codecov.io/github/Electa-Git/LineCableModels.jl/branch/main/graph/badge.svg)](https://app.codecov.io/github/Electa-Git/LineCableModels.jl)
[![Aqua QA](https://juliatesting.github.io/Aqua.jl/dev/assets/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://electa-git.github.io/LineCableModels.jl/stable/)
[![CI](https://github.com/Electa-Git/LineCableModels.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Electa-Git/LineCableModels.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![License: BSD 3-Clause](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](LICENSE)

`LineCableModels.jl` is a Julia package for computing the series impedances and shunt admittances per unit length of arbitrary
arrangements of underground and overhead power cables, with uncertainty propagation. A computation is defined by a problem, which describes the cables, the earth, the operating temperature and the frequencies of interest, and by a formulation, which selects the formulas for each physical contribution. The computation is carried out either by the coaxial analytical backend of the package or by the finite-element backend of the Gmsh extension.

## Main features

- **High-fidelity cable modeling.** Detailed representation of solid and stranded conductors,
  with round wires or rectangular strands laid on helices, semicon screens, insulation layers,
  sheaths, beddings, armors of round wires, jackets and fillers. Any number of cables can be
  placed in the same cross-section to form a cable system. A group can press the round wires
  of its strand into its container, and each wire keeps its area.
- **Equivalent tubular representation.** Each terminal of a cable is represented by an
  equivalent tubular conductor that preserves the DC resistance and the geometric mean radius
  of its regions, including the overlength of the round wires and rectangular strands laid on
  helices. The relative permeability of the insulation layers is corrected to account for the
  solenoid effect introduced by the helical path of the current in stranded conductors.
- **Internal impedances and admittances.** Internal impedances of multilayered coaxial cables
  by the general formulation of Ametani. The surface impedances of the conductors follow
  Schelkunoff or Wedepohl and Wilcox, and their resistivities follow the operating
  temperature.
- **Lossy dielectrics.** The admittivity of an insulation or semicon layer includes its
  conduction and polarization loss when the formulation selects the lossy law.
- **Earth-return impedances and admittances.** Earth-return impedances and potential
  coefficients of underground, overhead and mixed systems, computed by a unified formulation
  with a prescribed longitudinal wavenumber.
- **Classical earth-return formulas.** Carson, Pollaczek, Wise, Gary, Wedepohl and Wilcox,
  Saad, Papadopoulos, Xue, Lucca and Ametani, selected per domain of a pair of cables.
  The macro `@formulation` writes a selection per domain as a block.
- **Earth models.** Layered earth models, with nine soil laws for the frequency dependence of
  each layer and two models of an equivalent homogeneous earth.
- **Phase-domain matrices.** Series impedance and shunt admittance matrices of polyphase
  systems with any number of conductors per phase, with bundling of bonded conductors, Kron
  elimination of grounded conductors and ideal transposition.
- **Modes of propagation.** With a formula in the slot `modes`, the computation returns the
  propagation constant and the current eigenvectors of each mode. It also returns the
  characteristic admittance and the propagation of the currents along the line. Where the
  earth formulas prescribe no wavenumber, each mode solves the modal equation with its own Γ.
- **Analytical and FEM solutions.** The same problem is solved by the analytical coaxial
  formulation of the package, which combines the closed-form internal impedances of the
  tubular conductors with the earth-return integrals, or by the finite-element backend, which
  solves the field equations on a mesh of the actual cross-section of the cables with Gmsh
  and GetDP. Both return a `LineParameters` record.
- **Uncertainty quantification.** Linear propagation of the uncertainties of materials,
  dimensions, positions, earth properties and temperature to the line parameters, by means of
  the [Measurements.jl](https://github.com/JuliaPhysics/Measurements.jl) package.

## Installation

Add the registered package to the Julia environment:

```julia-repl
pkg> add LineCableModels
```

Then, in your Julia code, import the package:

```julia
using LineCableModels
```

The extension modules are loaded with the packages they build on, as described below.

## Example

The following example computes the line parameters of two insulated copper wires, buried at
1 m depth with a horizontal spacing of 1 m, in a homogeneous earth of 100 Ω·m:

```julia
using LineCableModels

copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
polyethylene = Material(:insulator, 1.0e14, 2.3)
wire = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
    insulation(polyethylene; t = 1.0e-3) # [m]
end
system = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
    connections = [[:core => 1], [:core => 2]], id = "two_wires", line_length = 1000.0)
problem = LineParametersProblem(system, homogeneous(rho = 100.0);
    frequencies = [50.0, 1e3, 1e6]) # [Hz]
result = compute(problem, CoaxialFormulation())
result.Z[:, :, 1] # [Ω/m] at 50 Hz
result.terminals
```

## Extension modules

LineCableModels.jl provides extension modules that load with the packages they build on. They
add a backend or a number type to the same problems and results, or draw the cables.

### Gmsh.jl

Finite-element capabilities are introduced with `using Gmsh, GetDP_jll`, which loads the
finite-element extension. Its OpenBLAS32_jll and OpenBLAS_jll triggers load automatically.
Gmsh.jl provides the Gmsh library that meshes the cross-section,
and GetDP_jll 3.5.1 provides GetDP to solve the field equations in complex arithmetic. It holds
GetDP's release candidate `getdp_4_0_0_rc2` (`c6c73876`), linked to Yggdrasil's PETSc_jll and gmsh_jll.
A build of your own is selected through GetDP_jll's `getdp_path` preference,
and the same problem is computed by `compute(problem, FEM())`. The
[finite-element guide](https://electa-git.github.io/LineCableModels.jl/dev/fem/) describes the options of the backend, its run directory and
its accuracy on the reference systems.

### Measurements.jl

Uncertainty quantification is introduced with `using Measurements`. Any input of the problem
can then be given as an uncertain value, such as `Circular(4.0e-3 ± 1.0e-5)`. The resulting `Z`
and `Y` have uncertain real and imaginary parts, which the extension propagates linearly
through every formula. The [uncertainty quantification guide](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) describes the propagation and the
tests that verify it.

### ForwardDiff.jl

`using ForwardDiff` loads the extension that gives the derivatives of the line parameters. The
data model and the problem then take dual numbers, such as a dimension, a material property
or an earth property. The `Z` and `Y` of the computation have dual real and imaginary parts. The
[uncertainty quantification guide](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) describes the extension.

### IntervalArithmetic.jl

`using IntervalArithmetic, Arblib` loads the extension for interval inputs. It encloses
the Bessel functions on an interval argument with the ball arithmetic of Arblib.jl. The
[uncertainty quantification guide](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) describes the branches and the breakpoints
that a computation with interval inputs takes.

### Makie.jl

A Makie backend, such as `using CairoMakie`, loads the extension that draws the cross-section.
It adds methods of `plot` for designs, blueprints and systems. The
[gallery](https://electa-git.github.io/LineCableModels.jl/dev/gallery/) draws each of its designs with them.

## Documentation

See the [full documentation](https://electa-git.github.io/LineCableModels.jl) for detailed
usage instructions, technical background and examples.

## Contributing

Contributions are welcome. [CONTRIBUTING.md](CONTRIBUTING.md) gives the principles, the
checks and the form of a pull request, and the developer section of the documentation
describes the architecture, the rules and the conventions.

## License

The source code is provided under the [BSD 3-Clause License](LICENSE).

## Acknowledgements

This work is supported by the Etch Competence Hub of EnergyVille, financed by the Flemish Government. The primary developer is Amauri Martins ([@amaurigmartins](https://github.com/amaurigmartins)).

<p align = "left">
  <p><br><img src="docs/src/assets/img/ETCH_LOGO_RGB_COLOR.svg" width="150" alt="Etch logo"></p>
  <p><img src="docs/src/assets/img/ENERGYVILLE-LOGO.svg" width="150" alt="EV logo"></p>
  <p><img src="docs/src/assets/img/kul_logo.svg" width="150" alt="KUL logo"></p>
</p>
