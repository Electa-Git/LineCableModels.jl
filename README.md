# LineCableModels.jl

<img src="docs/src/assets/logo.svg" align="left" width="150" alt="LineCableModels.jl logo" />

[![Coverage](https://codecov.io/github/Electa-Git/LineCableModels.jl/branch/main/graph/badge.svg)](https://app.codecov.io/github/Electa-Git/LineCableModels.jl)
[![Aqua QA](https://juliatesting.github.io/Aqua.jl/dev/assets/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://electa-git.github.io/LineCableModels.jl/stable/)
[![CI](https://github.com/Electa-Git/LineCableModels.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Electa-Git/LineCableModels.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![License: BSD 3-Clause](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25867956.svg)](https://doi.org/10.5281/zenodo.25867956)

`LineCableModels.jl` is a Julia package for computing the series impedances and shunt
admittances per unit length of arbitrary arrangements of underground, overhead and mixed power
cables, with uncertainty propagation. These line parameters are the input of electromagnetic
transient, harmonic and interference studies. They depend on the construction of the cables,
such as stranded conductors and armor wires laid on helices and lossy dielectrics. They also
depend on the frequency-dependent properties of the layers of the earth and on the coupling
between conductors in the air and in the earth. Each of these effects is represented in the
model of the cables and of the earth, with a selectable formula for each physical contribution,
and the same problem is computed either analytically or by the finite-element method on the
actual cross-section of the cables.

## Main features

### Problems, formulations and backends

A computation is defined by three independent objects. The problem contains the cables, the
earth, the operating temperature and the frequencies of interest. The formulation is the
selection of one formula for each physical contribution, from the internal impedance of a
conductor to the earth-return impedance and potential coefficients of a pair of conductors and
the modes of propagation. The backend is the implementation by which the computation is
executed.

In process, the coaxial formulation is computed analytically, with the closed-form internal
impedances of tubular conductors combined with the earth-return integrals. With Gmsh and GetDP,
the field equations of the formulation `FEM` are solved by the finite-element method on a mesh
of the actual cross-section. Both computations return the same record, `LineParameters`, or
`PropagationParameters` where the modes are computed, so two formulas, two formulations or two
backends are compared on one problem by changing one argument of `compute`.

### Formulas

The internal impedances of multilayered coaxial cables follow the general formulation of
Ametani, with the surface impedances of Schelkunoff or of Wedepohl and Wilcox and
resistivities that follow the operating temperature. The admittivity of an insulation or
semicon layer includes its conduction and polarization loss when the lossy relation is
selected. The classical earth-return formulas of Carson, Pollaczek, Wise, Gary, Wedepohl and
Wilcox, Saad, Papadopoulos, Pettersson, Xue, Lucca and Ametani are selected separately for
the pairs of cables in the air, in the earth and across the interface. Such a selection is
written as a block with the macro `@formulation`.

Underground, overhead and mixed systems are also computed by one unified formulation of the
earth-return impedances and potential coefficients, at a prescribed longitudinal wavenumber.
Where no wavenumber is prescribed, the modal equation is solved for the propagation constant
of each mode, with its current eigenvector, the characteristic admittance and the
propagation of the currents along the line. The earth is a stack of layers, with a
constitutive relation for the frequency-dependent properties of each layer. The homogeneous
equivalent earth is the deepest layer, or is computed from all layers by one of two models.

### Cable geometry

A cable is written in code as it is described in a datasheet, from the inside out, with the
macro `@design` and the builders of its parts: `core`, `stranded`, `screen`, `insulation`,
`wires`, `tape`, `sheath`, `bedding`, `jacket`, `filler`, `rope`, `cores` and `duct`, with
`solid` and `shell` for a piece and a layer of any material. The declaration of a layer is its
material and thickness, and that of a course of wires is their number, diameter and lay. The
radius of each part follows from the outline of the part inside it. Solid, sector-shaped and
segmented conductors, round wires and rectangular strands laid on helices, semicon screens,
insulation layers, sheaths, beddings, armors of round wires, tapes, jackets and fillers are
declared in this way. The round wires of a strand can be pressed into their container, with the
area of each wire preserved. A design with overlapping regions, or with wires that do not fit
on their course, is refused with an error.

In a block of `@system`, the cables of a line are placed with `@at`, `@trefoil` or `@flat`,
with the conductor index of each terminal. Conductors with the same index are bundled. The
length of the line, the grounding of its sheaths and earth wires and the transposition of its
phases are given to its π circuit.

The declared cross-section is meshed for the finite-element formulation. For the coaxial
formulation, each terminal is represented by an equivalent tubular conductor with the DC
resistance and the geometric mean radius of its regions, including the overlength of the round
wires and rectangular strands laid on helices. The axial magnetic field of the helical current
is included in the self and mutual impedances of the laid conductors. With a Makie backend
loaded, designs, their equivalents and systems are drawn by `plot`.

### Parametric studies

A study of several cases is written as one problem. In a block of the macro `@parametric`, a value is
followed by its limits, as in `t = 8.0e-3 in percent(-5, 10)`, or replaced by a list, as in
`rho in [10, 100, 1000]`. The formulas are varied in the same way in a block of `@formulation`.
The call of `compute` is that of one problem. It computes the combinations of the values, random
values between the limits, or the standard deviation that follows from the limits. The results
are an array with the inputs and the formulas of each result. The share of each input in the
variance of a result is returned by `sobol`.

### Extension of the engine

A formula is a type of its family, such as `EarthReturn.Formula{:carson1926}`, with its options
and the methods of its physics, and its equations are given in its docstring. A new formula is
added as a new identifier of its family with these methods, and a new backend as a singleton
type with its methods of `compute`. The problems, the formulations, the results and the other
formulas are used as they are. The interval of validity of the inputs of each formula is given
by its method `domain`, and a warning is issued for a problem outside it. Before a computation
runs, a formula not implemented on the backend and an option not applicable on it are refused
with an error.

### Performance

The type of the options record of a computation does not depend on which options are given, so
one computation is compiled as one specialization. The arrays of a computation are allocated
once, before the frequency loop, and a formula selected in several slots is evaluated for all
of them at once. After the first call, the frequency loop of the line parameters in `Float64`
does not allocate, which is measured in the tests. The computations of stranded-core, armored,
sector-shaped, segmented and pipe-type cables are precompiled when the package is installed.
The samples of a finite-element computation are meshed and solved in parallel processes, whose
number is set by the option `workers`.

### Uncertainty, derivatives and enclosures

The number type of the inputs is preserved through the data model and the engine. With
[Measurements.jl](https://github.com/JuliaPhysics/Measurements.jl), the uncertainties of
materials, dimensions, positions, earth properties and temperature are propagated linearly to
the line parameters. With [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl), the
derivatives of the line parameters with respect to any of these inputs are computed with dual
numbers. With [IntervalArithmetic.jl](https://github.com/JuliaIntervals/IntervalArithmetic.jl),
the Bessel functions on an interval argument are enclosed with the ball arithmetic of
[Arblib.jl](https://github.com/kalmarek/Arblib.jl). With Arblib.jl alone, the line parameters
of a problem in `BigFloat` are computed in extended precision.

### Validation

The reference systems of the test suite range from two bare wires to coaxial cables with
stranded cores and armors, sector-shaped and segmented cores and a pipe-type cable of three
cores. They include single-core cables of 18 kV to 640 kV in trefoil, flat and bipole
arrangements. Their line parameters are computed by the analytical and finite-element
formulations, and the results of each formulation and of each earth-return formula on the
systems that it treats are documented with the
[reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).
The surface impedances are checked against their values in arbitrary precision, and the
interval enclosures against the definition in Arb. The propagated uncertainties and derivatives
are checked against finite differences. In continuous integration, the eleven smaller reference
systems are meshed and solved with the finite-element backend.

## Installation

Add the registered package to the Julia environment:

```julia-repl
pkg> add LineCableModels
```

Then, in your Julia code, import the package:

```julia
using LineCableModels
```

The capabilities below are loaded with their packages, in the same session:

| Packages | Capability | Guide |
| --- | --- | --- |
| `using Gmsh, GetDP_jll` | finite-element backend, `compute(problem, FEM())` | [finite-element solver](https://electa-git.github.io/LineCableModels.jl/dev/fem/) |
| `using Measurements` | linear propagation of input uncertainties | [uncertainty quantification](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) |
| `using ForwardDiff` | derivatives of the line parameters | [uncertainty quantification](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) |
| `using IntervalArithmetic, Arblib` | enclosures of the Bessel functions on interval arguments | [uncertainty quantification](https://electa-git.github.io/LineCableModels.jl/dev/uncertainty/) |
| `using Arblib` | extended precision, with inputs in `BigFloat` | [line parameters](https://electa-git.github.io/LineCableModels.jl/dev/computing/) |
| `using HarmonicPowerModels` | lines and cables of a harmonic study | [harmonic studies](https://electa-git.github.io/LineCableModels.jl/dev/harmonics/) |
| `using PowerDynamics` | lines and cables of a network in PowerDynamics | [power-system dynamics](https://electa-git.github.io/LineCableModels.jl/dev/dynamics/) |
| `using PowerImpedance` | lines and cables of a network in PowerImpedance | [impedance-based stability](https://electa-git.github.io/LineCableModels.jl/dev/stability/) |
| a Makie backend, such as `using CairoMakie` | `plot` of designs, their equivalents and systems | [cable gallery](https://electa-git.github.io/LineCableModels.jl/dev/gallery/) |

## Example

In the example below, a 132 kV single-core cable is declared as it is described in a datasheet,
from the inside out. The conductor is given by the number, the diameter and the lay of its
wires and by its diameter after compaction, and each layer around it by its material and
thickness. The radius of each layer, up to the outer radius of the cable, follows from the
outline of the part inside it. The 61 wires of the conductor are pressed into the diameter
after compaction, with the area of each wire preserved.

The cables of the line are placed with `@at` in a flat formation, 0.25 m apart at 1 m depth,
each with the conductor index of its terminals. The cores are the phases 1 to 3. The screen and
the laminate of a cable are bonded and have the same index. The line parameters are computed by
the default formulation and with Pollaczek's earth-return impedance. The π circuit is that of
10 km of this line, with the screens and the laminates grounded at both ends:

```julia
using LineCableModels

copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
polyethylene = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))

cable = @design "132kV_1x630Cu" begin
    @terminal :core begin # 61 wires of 3.66 mm, compacted to 30 mm
        stranded(copper; shape = Circular(1.83e-3), n = (1, 6, 12, 18, 24),
            lay = LayRatio(13), boundary = Circular(15.0e-3), packing = PowerDiagram()) # [m]
    end
    screen(below, semicon; t = 1.0e-3) # conductor screen [m]
    insulation(below, xlpe; t = 16.0e-3) # [m]
    screen(below, semicon; t = 1.0e-3) # insulation screen [m]
    @terminal :screen begin # 40 copper wires of 1.3 mm
        wires(below, copper; shape = Circular(0.65e-3), n = 40, lay = LayRatio(10)) # [m]
    end
    screen(below, semicon; t = 1.0e-3) # water-blocking tape [m]
    @terminal :laminate begin
        sheath(below, aluminum; t = 0.2e-3) # [m]
    end
    jacket(below, polyethylene; t = 4.0e-3) # [m]
end
r_ex(boundary(cable)) # [m]

system = @system "132kV_flat" begin
    @at cable (-0.25, -1.0) core = 1 screen = 4 laminate = 4 # [m]
    @at cable (0.0, -1.0) core = 2 screen = 5 laminate = 5 # [m]
    @at cable (0.25, -1.0) core = 3 screen = 6 laminate = 6 # [m]
end
problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100.0));
    frequencies = [50.0, 1e3, 1e5]) # [Hz]

result = compute(problem, CoaxialFormulation())
result.Z[:, :, 1] # [Ω/m] at 50 Hz
pollaczek = compute(problem,
    CoaxialFormulation(earth_impedance = :pollaczek1926, earth_admittance = :ideal))

circuit = ExactPi(bothends(result, 10e3, :screen)) # [m]
impedance(circuit).first[:, :, 1] # [Ω] at 50 Hz, between the two ends of the cores
```

## Documentation

See the [full documentation](https://electa-git.github.io/LineCableModels.jl) for detailed
usage instructions, technical background and examples.

## Contributing

Contributions are welcome. The principles, the checks and the form of a pull request are
given in [CONTRIBUTING.md](CONTRIBUTING.md), and the architecture, the rules and the
conventions in the developer section of the documentation.

## License

The source code is provided under the [BSD 3-Clause License](LICENSE).

## Acknowledgements

This work is supported by the Etch Competence Hub of EnergyVille, financed by the Flemish Government. The primary developer is Amauri Martins ([@amaurigmartins](https://github.com/amaurigmartins)).

<p align = "left">
  <p><br><img src="docs/src/assets/img/ETCH_LOGO_RGB_COLOR.svg" width="150" alt="Etch logo"></p>
  <p><img src="docs/src/assets/img/ENERGYVILLE-LOGO.svg" width="150" alt="EV logo"></p>
  <p><img src="docs/src/assets/img/kul_logo.svg" width="150" alt="KUL logo"></p>
</p>
