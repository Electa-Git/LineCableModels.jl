# Changelog

This file lists the changes of each release of LineCableModels.jl that a user of the package
meets. The version numbers follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.1.1 (2026-12-09)

This release repairs the mesh of the finite-element computation. The page
[Finite element solver](docs/src/fem.md) describes the computation, and
[test/references/README.md](test/references/README.md) gives its results against the
analytical formulas.

### Fixed

- The elements of the mesh are of the second order, and their edges follow the curves of the
  geometry. In 0.1.0 the edges were straight.
- A circular arc of a conductor has enough elements to keep its sagitta within the first layer
  of elements along the contour. The internal impedance of a thin magnetic wire is then
  resolved at high frequencies.
- The voltage of a terminal is the integral of the transverse field along its measurement
  line. GetDP first corrects that field for its residual of Gauss's law. The mesh has no
  voltage sampling nodes.
- The admittance matrix of the reference cable with a sheath and an armor is symmetric. In 0.1.0
  two of its entries differed.

### Added

- The native control `VoltageReadout` of `overrides` selects the form of the voltage integral
  of every terminal. By default, the rule of the page selects the form of each terminal.

### Changed

- The FEM rows of the eleven systems of `test/references/problems.jl` are computed with this
  release. The admittances of the cables with stranded cores, sectors or armor wires differ most
  from those of 0.1.0.
