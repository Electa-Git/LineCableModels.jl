# LineCableModels.jl

[`LineCableModels.jl`](https://github.com/Electa-Git/LineCableModels.jl) is a Julia package
for computing the series impedances and shunt admittances per unit length of arbitrary
arrangements of underground and overhead power cables, with uncertainty propagation. A
computation is defined by a problem, made of the cables, the earth, the operating temperature
and the frequencies of interest, and by a formulation, the choice of the formula for each
physical contribution. The computation is carried out either by the coaxial analytical backend
of the package or by the finite-element backend of the Gmsh extension.

## Documentation outline

- [Examples](examples.md): construction of five cable systems and computation of their line
  parameters.
- [Cable data model](data-model.md): materials, shapes, cable parts, designs and systems.
- [Line parameters](computing.md): problems, formulations, computations and results.
- [Finite element solver](fem.md): finite-element backend of the Gmsh extension and its options.
- [Uncertainty quantification](uncertainty.md): propagation of input uncertainties to the line parameters.
- [Theory](theory/contents.md): matrix formulation and formulas of each physical
  contribution.
- [API reference](reference.md): public names of the package.
- [Developers](developers/design.md): design, guards and conventions of the package.

## Main features

- **High-fidelity cable modeling.** Detailed representation of solid and stranded conductors,
  with round wires or rectangular strands laid on helices, semicon screens, insulation layers,
  sheaths, beddings, armors of round wires, jackets and fillers. Any number of cables can be
  placed in the same cross-section to form a cable system. The round wires of a strand can be
  pressed into their container, with the area of each wire preserved.
- **Equivalent tubular representation.** Each terminal of a cable is represented by an
  equivalent tubular conductor with the DC resistance and the geometric mean radius of its
  regions, including the overlength of the round wires and rectangular strands laid on
  helices. The relative permeability of the insulation layers is corrected for the solenoid
  effect of the helical path of the current in stranded conductors.
- **Internal impedances and admittances.** Internal impedances of multilayered coaxial cables
  by the general formulation of Ametani [Ametani1980](@cite). The surface impedances of the
  conductors follow Schelkunoff [Schelkunoff1934](@cite) or Wedepohl and Wilcox
  [Wedepohl1973](@cite), and their resistivities depend on the operating temperature.
- **Lossy dielectrics.** The admittivity of an insulation or semicon layer includes its
  conduction and polarization loss when the lossy law is selected in the formulation.
- **Earth-return impedances and admittances.** Earth-return impedances and potential
  coefficients of underground, overhead and mixed systems, computed by a unified formulation
  with a prescribed longitudinal wavenumber. The formulation includes the solutions of the
  underground case [5437464](@cite) and of the mixed overhead and underground case
  [MartinsBritto2024](@cite).
- **Classical earth-return formulas.** Carson, Pollaczek, Wise, Gary, Wedepohl and Wilcox,
  Saad, Papadopoulos, Xue, Lucca and Ametani, selected separately for the pairs of cables in the
  air, in the earth and across the interface. Such a selection can be written as a block with
  the macro `@formulation`.
- **Earth models.** Layered earth models, with nine soil laws for the frequency dependence of
  each layer and two models of an equivalent homogeneous earth
  [MartinsBritto2020, Xue2021](@cite).
- **Phase-domain matrices.** Series impedance and shunt admittance matrices of polyphase
  systems with any number of conductors per phase, with bundling of bonded conductors, Kron
  elimination of grounded conductors and ideal transposition.
- **Modes of propagation.** With a formula in the slot `modes`, the computation returns the
  propagation constant and the current eigenvectors of each mode. It also returns the
  characteristic admittance and the propagation of the currents along the line. Where the
  earth formulas prescribe no wavenumber, the modal equation is solved for the Γ of each mode.
- **Analytical and FEM solutions.** The same problem is solved by the analytical coaxial
  formulation of the package, in which the closed-form internal impedances of the tubular
  conductors are combined with the earth-return integrals, or by the finite-element backend,
  which solves the field equations on a mesh of the actual cross-section of the cables with
  Gmsh and GetDP. Both computations return a `LineParameters` record.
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

## Extension modules

Each extension below is loaded by Julia when its trigger packages are loaded in the same
session as LineCableModels.

### Gmsh.jl

`using Gmsh, GetDP_jll` loads the finite-element extension, which defines the methods of
`compute` for the backend `GmshBackend` and the formulation `FEM`. Its other triggers,
`OpenBLAS32_jll` and `OpenBLAS_jll`, are loaded automatically. The cross-section is meshed with
the Gmsh library of Gmsh.jl, and the field equations are solved in complex arithmetic with the
GetDP executable of `GetDP_jll`. A build of your own is selected through the `getdp_path`
preference of `GetDP_jll`. The problem is then computed by `compute(problem, FEM())`. The
options of the backend, its run directory and its reference systems are described in the
[finite-element guide](fem.md).

### Measurements.jl

`using Measurements` loads the extension for uncertain inputs, which defines the methods of the
Bessel functions of SpecialFunctions on an uncertain complex argument. Any input of the problem
can then be given as an uncertain value, such as `Circular(4.0e-3 ± 1.0e-5)`. The computation
returns `Z` and `Y` with uncertain real and imaginary parts, propagated linearly through every
formula. The propagation and its tests are described in the
[uncertainty quantification guide](uncertainty.md).

### ForwardDiff.jl

`using ForwardDiff` loads the extension for dual numbers, which defines the methods of the
Bessel functions of SpecialFunctions on a complex dual argument. A dimension, a material
property or an earth property can then be given as a dual number. The computation returns `Z`
and `Y` with dual real and imaginary parts, which contain the derivatives of the line parameters.
The extension is described in the [uncertainty quantification guide](uncertainty.md).

### IntervalArithmetic.jl

`using IntervalArithmetic, Arblib` loads the extension for interval inputs, which defines the
methods of the Bessel functions of SpecialFunctions on an interval argument, enclosed with the
ball arithmetic of Arblib.jl. The selection of the branches and of the breakpoints of a
computation with interval inputs is described in the
[uncertainty quantification guide](uncertainty.md).

### Makie.jl

A backend of Makie, such as `using CairoMakie`, loads the plotting extension, which defines the
methods of `plot` for a design, a blueprint and a system. `plot` draws the cross-section as
filled polygons in the colors of its materials. The designs of the [gallery](gallery.md) are
drawn with these methods.

## User statistics

![Top Julia package-server regions observed for LineCableModels.jl](assets/user-statistics.svg)

## License

The source code is provided under the
[BSD 3-Clause License](https://github.com/Electa-Git/LineCableModels.jl/blob/main/LICENSE).

---

```@raw html
<p align="left">Documentation generated using <a target="_blank" href="https://github.com/JuliaDocs/Documenter.jl">Documenter.jl</a> and <a target="_blank" href="https://github.com/fredrikekre/Literate.jl">Literate.jl</a>.</p>
```
