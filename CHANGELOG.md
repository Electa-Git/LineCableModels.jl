# Changelog

This file lists the changes of each release of LineCableModels.jl that a user of the package
meets. The version numbers follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- `distance(x, m)` and `far(x, m)` of a shape, a contour or a curve `x` give the radius of
  the largest circle about the point `m` that does not overlap `x`, and of the smallest
  circle about `m` that contains it. The point `m` defaults to the origin.
- `centroid(part)` of a part of a cable gives the centroid of the cross-section of a region,
  or that of the outline of any other part.
- `regions(x)` of a part, a design, a system or the data of a cable returns its regions, and
  `terminals(design)` returns the terminals of a design, each with its name and its part.
- `solid(material, shape; tag)` and `shell(inner, material; t, tag)` declare one piece and one
  layer of a material of any class.
- A `Stranded` of dielectric regions can have a container of any outline, such as a tape and its
  fill around a sector core. In 0.1.1 the coaxial formulation threw `ArgumentError` for a
  container other than a circle or an annulus.

### Changed

- A cable is declared by functions that act on its cross-sections and parts, in place of types
  that described the operation:

  | 0.1.1 | Now |
  | --- | --- |
  | `Region(tag, shape, material)` | `Solid(tag, shape, material)` |
  | `Region(tag, Offset(t), material)` | `Solid(tag, offset(inner, t), material)` |
  | `Repeat(pattern, part)` | `repeat(part, pattern)` |
  | `Lay(Helix(lay; dir), part)` | `helical(part, lay, r; dir, axis)`, with the radius `r` of the course |
  | `Packing(part)` and `Packing(layout, part)` | `pack(layout, container, wires)` |
  | `Group(Region(tag, shape, material), content)` | `Stranded(tag, shape, material, parts)`, with a vector of parts |
  | `Enclosure(Region(tag, shape, material), components...)` | `Enclosure(tag, shape, material, parts)`, with a vector of parts |
  | `Assembly(parts...)` | `Group(parts...)` |
  | `solid(material; shape)` | `core(material, shape)` |
  | `filler(material; shape)` | `filler(material, shape)` |
  | `make_blueprint(design)` | `CableData(design)` |

  The functions that build a layer, `insulation`, `screen`, `sheath`, `bedding`, `jacket`,
  `wires` and `tape`, take the part inside the layer as their first argument, as in
  `insulation(conductor, xlpe; t = 8.0e-3)`. In a block of `@design` or `@terminal`, that part
  is `below`. The function `cores(members; r)` takes the parts that it places, where it took one
  part and their `names`.
- The builders of a role accept only the material classes of that role, and throw `MethodError`
  for another: a conductor for `core`, `stranded`, `wires` and `sheath`, an insulator for
  `insulation`, `bedding`, `jacket` and `filler`, a semicon or a conductor for `screen`. In
  0.1.1 `core` accepted polyethylene and `insulation` accepted copper.
- A design and a system store the parts of the cables, and what follows from them is computed
  when it is asked for:

  | 0.1.1 | Now |
  | --- | --- |
  | `design.regions`, `system.regions` | `regions(design)`, `regions(system)` |
  | `design.outer` | `boundary(design)` |
  | `design.terminals` | `terminals(design)`, a vector of `Terminal` |

  A row of `system.terminals` contains the cable, the label and the conductor index.
- An option outside its range throws `DomainError` with the name of the option and its range.
  In 0.1.1 some options threw `ArgumentError`. The exponent of the soil laws `:alipio2014` and
  `:portela1999` lies in [0, 1).
- `GetDP_jll` 3.5.2 is required for the FEM backend. With 3.5.1, each GetDP process left a file
  of 1 MB in `/dev/shm`, the shared memory of Linux, until the next restart of the computer.
- `support(x)` of a shape, a contour or a curve, the distance of its farthest point from the
  origin, is `far(x)`. `support(x, φ)`, the support function in the direction `φ`, is
  unchanged.
- `centroid(x)` returns the complex number `x + iy`. In 0.1.1 it returned the tuple
  `(x, y)`.
- `==`, `isequal` and `hash` read shapes, materials, parts, designs, systems, earth models
  and problems field by field. In 0.1.1 `==` returned `false` for equal circles in `BigFloat`
  and for two designs built from the same parts.
- In the FEM backend, a film of the medium around the cables separates the outlines of cables
  in contact. Its thickness is 1e-3 of the sum of their radii. In 0.1.1 the outlines shared
  their points of contact, and those around a pocket of earth had one potential, which left out
  the impedance of the earth between the cables. The `Y` of three 18/30 kV cables in a touching
  trefoil changes by 38 % of its largest diagonal entry at 10 MHz, and by less than 1 % at
  6.3 kHz.
- The current of laid wires follows their helices, and its axial field adds to `Z` in the
  coaxial formulation. The field of each course of wires fills the circle on which the course
  winds, and it links that course with the other laid conductors of the cable. In 0.1.1 the
  relative permeability of the insulation around the conductor was changed instead, by the sum
  of the turns of all courses. The `Z` of the nine reference cables with laid wires changes by
  1.9 % to 7.6 % of its largest diagonal entry at 10 MHz, and by 0.6 % to 2.4 % at 50 Hz.
- In the coaxial formulation, a cable without metal around its cores, such as a three-core
  low-voltage cable, has its filler and its jacket in `Y`. The option `order` applies between
  its cores. In 0.1.1 each core lay alone in the earth, in the air or in the fill of the pipe
  around the cable. The positive-sequence capacitance of three cores of 2 mm radius in a PVC
  cable of 8.8 mm radius in the earth was 686 pF/m. It is now 355 pF/m at order 10, as in the
  FEM backend, and 251 pF/m at order 0, the default. The earth begins at the outer surface of
  the cable, which changes `Z` at order 0 by 3e-7 of its largest entry at 50 Hz and by 8e-5 at
  1 MHz. In the trace, `Zg` has one row for each core of such a cable and `Pg` one row for the
  cable. Sector cores in such a cable are computed at order 0 alone, as in a cable with a screen
  around them. Above it, an `ArgumentError` names the two cores.
- The FEM backend computes a cable that touches the ground surface, with a film of 1e-3 of its
  radius between them. In 0.1.1 it threw `DomainError`.
- In the FEM backend, the cross-section of a region alone determines its size `h`: that of the
  elements of a passive region, of the outline of a conductor and of the medium next to it. In
  0.1.1 `h` was 2.5 to 5 times smaller for a circle, an ellipse, a sector, a rectangle or a
  polygon, except in a conductor of several regions. The elements in the interior of a
  conductor have the size that they had.
- In the FEM backend, a curve of the mesh has the smallest size of the regions that it bounds,
  and the size of an insulation, a semiconducting layer or a jacket is half its thickness. In
  0.1.1 the elements of a round layer were as long as 1/96 of its circumference where that is
  more, and those along a flat side of a conductor had the size of the metal alone. Both are
  too long for the field between two conductors whose distance is about the thickness of the
  layer.
- In the FEM backend, every circular arc ends in a chord where it touches another, and the
  elements along the arcs grow with the distance from the contact. In 0.1.1 a chord replaced
  only a piece of an arc that was too short for a curved element, and Gmsh could refuse the mesh
  of a cable whose wires or rounded segments touch.
- In the FEM backend, a wire that touches a horizontal or vertical side of an insulation divides
  that side in both regions beside it. In 0.1.1 it divided the side in one of them alone where
  the wire was declared after the insulation. The mutual entry of `Y` between a bare wire and an
  insulated bar was then 20 to 60 times too small, without an error.
- A cable whose declared distance from the ground surface equals its outer radius within
  rounding touches the ground. In 0.1.1 `LineParametersProblem` could refuse it with an
  `ArgumentError`.
- The models of the equivalent earth, `:bottommost`, `:martins2020` and `:xue2021`, are the
  formulas of the module `Engine.EquivalentEarth`, and the slot `equivalent_earth`
  takes no other. A model built as `EarthProperties.Formula(Val(:xue2021))` is built as
  `EquivalentEarth.Formula(Val(:xue2021))`. A selection by identifier,
  `equivalent_earth = :xue2021`, is unchanged.
- The module `EarthProperties` holds the soil laws alone. A method that took the models
  through `AbstractEarthProperties` dispatches on `EquivalentEarth.Formula`.
- An identifier that a family of formulas does not have, with or without options, throws
  `ArgumentError` with the message `unknown <family> formula :id; the formulas are (...)`,
  where `<family>` is the name of the module of the family. The identifier of a law in the
  slot `equivalent_earth`, or of a model in the slot `earth_properties`, is such an
  identifier. In 0.1.1 it threw `DomainError`.
- A built law in the slot `equivalent_earth`, or a built model in the slot
  `earth_properties`, throws `MethodError`, because the type of the slot does not admit a
  formula of the other family. In 0.1.1 it threw `DomainError`.

### Removed

- The type `EquivalentEarthLayer`. The equivalent earth is a `Medium`.
- The warning of `LineParameters` for a series impedance that is not passive.
- The override `ThinLayerStrips` of the FEM backend, and the structured mesh of round layers
  that it selected.
- `centroid(shapes)` of a vector of shapes. The centroid of their union, when they do not
  overlap, is `sum(area.(shapes) .* centroid.(shapes)) / sum(area.(shapes))`.
- The abstract types of the families of formulas: `AbstractInternalImpedance`,
  `AbstractInsulationImpedance`, `AbstractInsulationAdmittance`, `AbstractSemiconAdmittance`,
  `AbstractEarthReturn`, `AbstractShunt`, `AbstractResistivity` and `AbstractEarthProperties`.
  Each had one subtype, the `Formula` of its family, and a method of one family dispatches on
  it, as `EarthReturn.Formula`. A method of every formula dispatches on `AbstractFormula`,
  the supertype of the formulas of every family, whose parameter is the identifier of the
  formula.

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
- Where two circular arcs touch, a piece of an arc too short for Gmsh to place its midside
  node is drawn as its chord. The curved element at the tip of the cusp between the two arcs
  is then valid, as in a core of segments whose rounded corners touch.
- A circle of the geometry is divided only where an arc of another circle meets it. The part
  of a circle that pressing removes from a round wire divides no other circle. Pieces of some
  nanometers between such divisions left curved elements that Gmsh could not make valid.
- The voltage of a terminal is the integral of the transverse field along its measurement
  line. GetDP first corrects that field for its residual of Gauss's law. Outside the cables,
  the line is the vertical under the middle of the cable of the terminal. Inside the cables,
  it is the shortest chain of curves of the cross-section through them, up to the metal of the
  terminal. The whole line is a chain of edges of the mesh, and GetDP integrates the field
  along those edges.
- The admittance matrix of the reference cable with a sheath and an armor is symmetric. In 0.1.0
  two of its entries differed.

### Changed

- The outlines of buried cables in contact around a pocket of earth have one potential. The
  pocket joins the earth around the cables only at the contact points. In 0.1.0, the
  conductance of the screens of such cables to the earth grew with every refinement of the mesh.
- Gmsh takes every size of the mesh from its size fields, with one law for each size. It
  grades a conductor curve of a stranded core from the first layer at its corner to its uniform
  spacing. The mesh then has fewer elements at the same accuracy. The native option
  `ExteriorMeshSizeFactor` left the mesh unchanged, and the package drops it.
- The FEM rows of the eleven systems of `test/references/problems.jl` are computed with this
  release. The admittances of the cables with stranded cores, sectors or armor wires differ most
  from those of 0.1.0.
