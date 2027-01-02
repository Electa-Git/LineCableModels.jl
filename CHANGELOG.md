# Changelog

This file lists the changes of each release of LineCableModels.jl that a user of the package
meets. The version numbers follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.2.0

A cable is declared by functions that act on its cross-sections and parts, and the mesh of the
finite-element computation has curved elements of the second order. The entries compare this
release with 0.1.0. The page [Finite element solver](docs/src/fem.md) describes the
computation, and [test/references/README.md](test/references/README.md) gives its results
against the analytical formulas.

### Added

- A block of `@parametric` declares a parametric study beside the values of one problem.
  `t = 8.0e-3 in percent(-5, 10)` or `rho = 100.0 in limits(10, 1000; scale = :log)` gives the
  limits of a value, and `rho in [10, 100, 1000]` gives a list of values.
  `(rho, eps_r) in [(10, 30), (100, 10)]` gives pairs of values that change together.
  `earth_impedance in (:martins2026, :saad1996)` in a block of `@formulation` gives several
  formulas. `compute(problem, formulation, study)` returns an array of results with their inputs
  and formulas, for the study `Combinatorial`, `MonteCarlo` or `LinearError`.
  `sobol(quantity, results)` gives the share of each input in the variance of a quantity,
  `cor(quantity, results)` their correlation, and `draws(quantity, results)` the random values, of
  which Statistics gives the mean, the standard deviation and the quantiles. The page
  [Parametric studies](docs/src/parametric.md) describes it.
- `MonteCarlo(1000; max_rejections = 5000)` rejects the draws with which the wires of an armor or of a
  screen do not fit on the layer inside them, and draws all inputs again until 1000 cables are accepted.
  The field `rejections` of the results contains the number of rejected draws.
- The keyword `gap_frac` of `wires` and `tape` declares the smallest clearance between neighboring wires or
  strips, as a fraction of their width. With `gap_frac = overlength(lay, r) - 1`, they fit as helices.
- `distance(x, m)` and `far(x, m)` of a shape, a contour or a curve `x` give the radius of
  the largest circle about the point `m` that does not overlap `x`, and of the smallest
  circle about `m` that contains it. The point `m` defaults to the origin.
- `centroid(region)` of a region of a cable gives the centroid of its cross-section.
- `regions(x)` of a part, a design, a system or the data of a cable returns its regions, and
  `terminals(design)` returns the terminals of a design, each with its name and its part.
- `solid(material, shape; tag)` and `shell(inner, material; t, tag)` declare one piece and one
  layer of a material of any class.
- A `Stranded` of dielectric regions can have a container of any outline, such as a tape and its
  fill around a sector core.
- A problem in `BigFloat` is computed by the coaxial formulation once Arblib is loaded, in the
  precision of `setprecision`. In 0.1.0 it threw a `MethodError`.
- `ExactPi(line; line_length)` and `NominalPi(line; line_length)` give the exact and the nominal π
  circuit of a line at each frequency, by the admittances `Yseries` and `Yshunt` in S. `impedance`,
  `resistance` and `reactance` return the series elements of the circuit in Ω, and `admittance`,
  `conductance` and `susceptance` the shunt elements in S. Each has a matrix for the `first` and for the
  `last` end, as in `impedance(circuit).first[2, 2, :]`.
- `ExactPi(route)` and `NominalPi(route)` give the circuit of a route of sections with unlike line
  parameters, lengths and connections. `bothends(line, 12e3, :sheath)` grounds the sheaths at the two
  ends, `singlepoint` at one end, and `crossbonded(line, (500, 500, 500), :sheath)` exchanges them at
  the joints. `transposed` exchanges the phases. A `Section` contains the node of each conductor at
  its two ends, for any other connection.
- `fortescue(circuit)` transforms a π circuit of any number of phases to its symmetrical components.
  For three phases they are the zero, the positive and the negative sequence.
  `fortescue(circuit, [[1, 2, 3], [4, 5, 6]])` transforms two circuits of three phases. The result
  contains the couplings between the sequences.
- The lines and cables of a harmonic study in HarmonicPowerModels are computed by the extension that
  `using HarmonicPowerModels` loads. `UncertainLines(branches, formulation, box)` takes the problem, the
  route and the impedance base of each branch, so a cable of the study has the bonding of its sheaths.
  It replaces the extension in HarmonicPowerModels 0.4.0, which takes a length in place of the route.
  That release can be installed with version 0.1 of this package only, and the extension requires a
  later one.
- The extension that `using PowerDynamics` loads converts a π circuit to a line of PowerDynamics.
  `compile_line(circuit; Vbase = 30.0, src = 1, dst = 2)` returns the line between two buses, and
  `Library.PiLine(circuit; name = :cable, Vbase = 30.0)` the component. `Vbase` is that of
  the buses in kV. With the circuits of the sections of a cable,
  `compile_line(fill(section, 4); Vbase = 30.0, src = 1, dst = 2)` returns a line whose resistance and
  inductance depend on the frequency, for the oscillations between a cable and a converter.
- The extension that `using PowerImpedance` loads computes a line of a PowerImpedance network at each
  frequency of the network. `cable(system, earth, formulation, route)` returns a cable, and
  `overhead_line(system, earth, formulation, route)` an overhead line. The function `route(line)`
  returns the route of the line, with its length and the grounding of its sheaths and earth wires. The
  laying can change along the route.
- `ATPDraw.write(path, line)` writes the matrices of a result to a file that ATPDraw imports, for a
  cable of any construction and for both backends. `ATPDraw.write(path, problem, formulation;
  line_length)` writes coaxial cables, side by side or in one pipe, as the line and cable component of
  an ATPDraw project. The page [Electromagnetic transients](docs/src/transients.md) describes both.
- The relation `:lossy` of the slot `earth_properties` adds the polarization loss of a soil, given
  by its loss tangent, to its conductivity. The default, `:constant`, leaves the loss out.
- `meshreport(path)` counts the elements of a mesh that a run of the FEM backend kept, and gives
  their quality.

### Changed

- A cable is declared by functions that act on its cross-sections and parts, in place of types
  that described the operation:

  | 0.1.0 | 0.2.0 |
  | --- | --- |
  | `Region(tag, shape, material)` | `Solid(tag, shape, material)` |
  | `Region(tag, Offset(t), material)` | `Solid(tag, offset(inner, t), material)` |
  | `Stack(parts...)` | `Group(parts...)` |
  | `Assembly(parts...)` | `Group(parts...)` |
  | `Repeat(pattern, part)` | `repeat(part, pattern)` |
  | `Lay(Helix(lay; dir), part)` | `helical(part, lay, r; dir, axis)`, with the radius `r` of the course |
  | `Packing(part)` and `Packing(layout, part)` | `pack(layout, container, wires)` |
  | `Group(Region(tag, shape, material), content)` | `Stranded(tag, shape, material, parts)`, with a vector of parts |
  | `Enclosure(Region(tag, shape, material), components...)` | `Enclosure(tag, shape, material, parts)`, with a vector of parts |
  | `solid(material; shape)` | `core(material, shape)` |
  | `filler(material; shape)` | `filler(material, shape)` |
  | `make_blueprint(design)`, a `CableBlueprint` | `CableData(design)` |
  | `DataModel.equivalent_rlcg` | `DataModel.equivalent_circuit` |

  The functions that build a layer, `insulation`, `screen`, `sheath`, `bedding`, `jacket`,
  `wires` and `tape`, take the part inside the layer as their first argument, as in
  `insulation(conductor, xlpe; t = 8.0e-3)`. In a block of `@design` or `@terminal`, that part
  is `below`. The function `cores(core, names; r)` takes the `names` after the part that it repeats,
  in place of the keyword `names`, and the part can have its insulation. The function
  `cores(members; r)` takes a list of different parts.
- A material and an earth layer have their electrical and their thermal properties in the two
  records `electric` and `thermal`, and are declared by them:

  | 0.1.0 | 0.2.0 |
  | --- | --- |
  | `Material(:conductor, 1.72e-8, 1, 1, 20, 0.00393)` | `Material(:conductor; electric = (; rho = 1.72e-8, alpha = 0.00393))` |
  | `material(kind = :insulator, rho = 1e14, eps_r = 2.3)` | `Material(:insulator; electric = (; rho = 1e14, eps_r = 2.3))` |
  | the keywords `rho_thermal` and `sigma_solar` | `thermal = (; rho, sigma)` |
  | `EarthLayer(100, 10, 1, 5)` | `EarthLayer(electric = (; rho = 100, eps_r = 10), thickness = 5)` |
  | `homogeneous(rho = 100, eps_r = 10)` | `homogeneous(electric = (; rho = 100, eps_r = 10))` |
  | `copper.rho`, `copper.rho_thermal` | `resistivity(copper.electric)`, `resistivity(copper.thermal)` |
  | `layer.rho`, `layer.eps_r`, `layer.mu_r` | `layer.electric.ρ`, `layer.electric.εᵣ`, `layer.electric.μᵣ` |

  The names of `electric` are those of 0.1.0, with the same defaults: `rho`, `eps_r`, `mu_r`, `T0`,
  `alpha` and `tan_delta`. A thermal property that is not given is `nothing`. In 0.1.0 it was 0. The
  property `theta_max`, which no computation read, is removed.
- The builders of a role accept only the material classes of that role, and throw `MethodError`
  for another: a conductor for `core`, `stranded`, `wires` and `sheath`, an insulator for
  `insulation`, `bedding`, `jacket` and `filler`, a semicon or a conductor for `screen`. In
  0.1.0 `core` accepted polyethylene and `insulation` accepted copper.
- A design and a system store the parts of the cables, and what follows from them is computed
  when it is asked for:

  | 0.1.0 | 0.2.0 |
  | --- | --- |
  | `design.regions`, `system.regions` | `regions(design)`, `regions(system)` |
  | `design.outer` | `boundary(design)` |
  | `design.terminals` | `terminals(design)`, a vector of `Terminal` |

  A row of `system.terminals` contains the cable, the label and the conductor index.
- `LineParameters` contains all conductors of the cross-section, sheaths and earth wires included, and a
  bundle is one conductor. The grounding, the transposition and the length are given to the line model:

  | 0.1.0 | 0.2.0 |
  | --- | --- |
  | `[:core => 1, :sheath => 0]` | `[:core => 1, :sheath => 2]` and `ExactPi(bothends(line, line_length, :sheath))` |
  | `CoaxialFormulation(transposition = true)` | `ExactPi(transposed(line, lengths, :phase))` |
  | `CoaxialFormulation(kron = false)` | the default |
  | `CoaxialFormulation(bundle = false)` | an index of its own for each conductor |
  | the keyword `line_length` of `build(CableSystem, ...)` and of `@system` | an argument of the line model |

  A conductor index below 1 throws `DomainError`. In 0.1.0 the voltage of a conductor with the index 0
  was zero along the whole line, and its impedances per unit length are those of
  `NominalPi(bothends(line, 1, :sheath))`.
- `Terminal` throws `ArgumentError` for a name with a colon, as `Symbol("drain:core")`, because the
  label of a conductor, `cable:1:core`, separates the cable and the name by a colon.
- Wires, strands and strips that do not fit on their circle throw `DataModel.OverlapError`. In 0.1.0
  they threw `DomainError`.
- An option outside its range throws `DomainError` with the name of the option and its
  range. In 0.1.0 some options threw `ArgumentError`. The exponent of the soil relations
  `:alipio2014` and `:portela1999` lies in [0, 1).
- `EarthModel` throws `DomainError` when the relative permittivity of a layer is below 1. In
  0.1.0 it threw `ArgumentError`.
- The functions `root` and `objective` of the module `Engine` are `root!` and `objective!`,
  because they write into the buffers of the computation. Their docstrings give their
  arguments, which differ from those of 0.1.0.
- `support(x)` of a shape, a contour or a curve, the distance of its farthest point from the
  origin, is `far(x)`. `support(x, φ)`, the support function in the direction `φ`, is
  unchanged.
- `centroid(x)` returns the complex number `x + iy`. In 0.1.0 it returned the tuple
  `(x, y)`.
- `==`, `isequal` and `hash` read shapes, materials, parts, designs, systems, earth models
  and problems field by field. In 0.1.0 `==` returned `false` for equal circles in `BigFloat`
  and for two designs built from the same parts.
- The current of laid wires follows their helices, and its axial field adds to `Z` in the
  coaxial formulation. The field of each course of wires fills the circle on which the course
  winds, and it links that course with the other laid conductors of the cable. In 0.1.0 the
  relative permeability of the insulation around the conductor was changed instead, by the sum
  of the turns of all courses. The `Z` of the nine reference cables with laid wires changes by
  1.9 % to 7.6 % of its largest diagonal entry at 10 MHz, and by 0.6 % to 2.4 % at 50 Hz.
- In the coaxial formulation, the distances between the conductors of a cable and the materials
  between them determine the number of harmonic orders of each round conductor. In 0.1.0 the default
  was `order = 0`, with the current and the charge of each core on its axis. The option `order` gives
  every round conductor the same number, as in 0.1.0. For three cores in a steel pipe,
  `three_cores_steel_pipe`, the positive-sequence inductance at 1 kHz is
  147 nH/m, for 226 nH/m at order 0, and the positive-sequence capacitance is 250 pF/m, for
  132 pF/m.
- In the coaxial formulation, the current and the charge of a flat bar, a sector-shaped core or
  another conductor whose outline is not a circle are computed on segments of that outline, where
  other conductors lie beside it in one cable. In 0.1.0 a circle replaced the outline.
- In the coaxial formulation, a cable without metal around its cores, such as a three-core
  low-voltage cable, has its filler and its jacket in `Y`. In 0.1.0 each core lay alone in the
  earth, in the air or in the fill of the pipe around the cable. The positive-sequence capacitance
  of three cores of 2 mm radius in a PVC cable of 8.8 mm radius in the earth was 686 pF/m. It is now
  355 pF/m, as in the FEM backend. The earth begins at the outer surface of the cable, which changes
  `Z` at order 0 by 3e-7 of its largest entry at 50 Hz and by 8e-5 at 1 MHz. In the trace, `Zg` has
  one row for each core of such a cable and `Pg` one row for the cable.
- The formula `:ametani1980` of the slot `insulation_impedance` has no option `order`. That of
  `internal_impedance` applies to all the impedances of a cable.
- The models of the equivalent earth, `:bottommost`, `:martins2020` and `:xue2021`, are the
  formulas of the module `Engine.EquivalentEarth`, and the slot `equivalent_earth`
  takes no other. A model built as `EarthProperties.Formula(Val(:xue2021))` is built as
  `EquivalentEarth.Formula(Val(:xue2021))`. A selection by identifier,
  `equivalent_earth = :xue2021`, is unchanged.
- The module `EarthProperties` holds the relations for the frequency-dependent earth
  properties alone. A method that took the models through `AbstractEarthProperties`
  dispatches on `EquivalentEarth.Formula`.
- An identifier that a family of formulas does not have, with or without options, throws
  `ArgumentError` with the message `unknown <family> formula :id; the formulas are (...)`,
  where `<family>` is the name of the module of the family. The identifier of a relation in
  the slot `equivalent_earth`, or of a model in the slot `earth_properties`, is such an
  identifier. In 0.1.0 it threw `DomainError`.
- A built relation in the slot `equivalent_earth`, or a built model in the slot
  `earth_properties`, throws `MethodError`, because the type of the slot does not admit a
  formula of the other family. In 0.1.0 it threw `DomainError`.
- A formula writes its constants at a sample in a method of `evaluate!`, in place of
  `to_buffer!` and `from_buffer`. The functions `bundle!` and `eliminate!` are
  `evaluate!(reduction, M)`, where `reduction` is a `BundleReduction` or a `KronReduction`. These
  two types replace the function `reductions`.
- `GetDP_jll` 3.5.2 is required for the FEM backend. With 3.5.1, each GetDP process left a file
  of 1 MB in `/dev/shm`, the shared memory of Linux, until the next restart of the computer.
- In the FEM backend, the elements of the mesh are of the second order, and their edges follow
  the curves of the geometry. In 0.1.0 the edges were straight. A circular arc ends in a chord
  where it touches another, because a curved element at the tip of the cusp between two arcs is
  not valid.
- In the FEM backend, Gmsh takes every size of the mesh from its size fields, with one
  relation for each size. The cross-section of a region alone determines its size `h`, and
  half the thickness is the size of an insulation, a semiconducting layer or a jacket. A
  curve has the smallest size of the regions that it bounds.
- In the FEM backend, a film of the medium around the cables separates the outlines of cables
  in contact. Its thickness is 1e-3 of the sum of their radii. In 0.1.0 the outlines shared
  their points of contact.
- The FEM backend computes a cable that touches the ground surface, with a film of 1e-3 of its
  radius between them. In 0.1.0 it threw `DomainError`.
- The FEM rows of the reference systems are computed with this release. Except for
  `milliken_solid_segments`, whose screen now has a copper tape, they differ from those of 0.1.0
  by at most 0.16 % of the largest diagonal entry in `Z` and 3.3 % in `Y`.

### Fixed

- In the FEM backend, the voltage of a terminal is the integral of the transverse field along its
  measurement line. GetDP first corrects that field for its residual of Gauss's law. Outside the
  cables, the line is the vertical under the middle of the cable of the terminal. Inside the
  cables, it is the shortest chain of curves of the cross-section through them, up to the metal of
  the terminal. The whole line is a chain of edges of the mesh, and GetDP integrates the field
  along those edges. In 0.1.0 the line crossed the elements.
- The FEM `Y` of the reference cable with a sheath and an armor is symmetric. In 0.1.0 two of its
  entries differed.
- In the FEM backend, a wire that touches a horizontal or vertical side of an insulation divides
  that side in both regions beside it. In 0.1.0 the mutual entry of `Y` between a bare wire and an
  insulated bar was wrong, without an error, where the wire was declared after the bar. Between a
  wire of 1 mm radius and a bar of 20 mm by 5 mm in 0.3 mm of polyethylene, it gave a capacitance
  of −8.1e5 pF/m at 50 Hz. The capacitance is now 108 pF/m in both orders.
- In the FEM backend, a circular arc of a conductor has enough elements to keep its sagitta within
  the first layer of elements along the contour. The internal impedance of a thin magnetic wire is
  then resolved at high frequencies.
- Both backends compute a half-round conductor, a `SectorShaped` with a span of 180° and rounded
  corners. In 0.1.0 it threw `DomainError`.
- A cable whose declared distance from the ground surface equals its outer radius within
  rounding touches the ground. In 0.1.0 `LineParametersProblem` could refuse it with an
  `ArgumentError`.
- The warning of a conductor whose metals have different relative permeabilities, such as aluminum on
  a steel core, is printed once for each name of a terminal. In 0.1.0 every computation printed it.

### Removed

- The type `CablePart` of the entries of `design.regions`. A region is a `Solid` with the fields
  `tag`, `shape` and `material`. In 0.1.0 the tag and the material were those of `region.source`.
- The type `EquivalentEarthLayer`. The equivalent earth is a `Medium`.
- The warning of `LineParameters` for a series impedance that is not passive.
- The field `H` of `PropagationParameters`, the propagation of the currents over the length of the
  system. The record contains the quantities per unit length, and the roots `Γ` and the vectors `Ti`
  give `H` for any length.
- The overrides `ExteriorMeshSizeFactor` and `ThinLayerStrips` of the FEM backend. The first left
  the mesh unchanged, and the second selected a structured mesh of round layers.
- The values 5 and 7 of the override `MumpsOrdering`. GetDP ended with a memory fault at both.
- `centroid(shapes)` of a vector of shapes. The centroid of their union, when they do not
  overlap, is `sum(area.(shapes) .* centroid.(shapes)) / sum(area.(shapes))`.
- `clearance`, `overlap`, `vertex` and `lowest` of the module `BaseGeometry`. The nearest points
  of two curves are among those of `BaseGeometry.stationary`.
- `CoaxialInput`, `solve`, `roots`, `secant`, `newton` and `source_wavenumber` of the module
  `Engine`. `solve!(init(problem, formulation, options))` computes a problem in two steps.
- The abstract types of the families of formulas: `AbstractInternalImpedance`,
  `AbstractInsulationImpedance`, `AbstractInsulationAdmittance`, `AbstractSemiconAdmittance`,
  `AbstractEarthReturn`, `AbstractShunt`, `AbstractResistivity` and `AbstractEarthProperties`.
  Each had one subtype, the `Formula` of its family, and a method of one family dispatches on
  it, as `EarthReturn.Formula`. A method of every formula dispatches on `AbstractFormula`,
  the supertype of the formulas of every family, whose parameter is the identifier of the
  formula.
