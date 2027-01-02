# Cable data model

```@meta
CurrentModule = LineCableModels
```

The cross-section of each cable and the arrangement of the cables in a line are represented
by the data model. A cable is declared by its parts, from which [`build`](@ref) constructs a
[`CableDesign`](@ref). The design contains the parts, the regions of the cable and the table
that relates the conductive regions to the terminals. The designs placed in one cross-section, with a
conductor index assigned to each terminal, form a [`CableSystem`](@ref). A problem contains
the system, as described in [Line parameters](computing.md).

A design describes the geometry and the materials of a cable. Each region has its
cross-section, its material and the helices of its path. The equivalent electric parameters of a design
are computed by the constructor [`CableData`](@ref). Cables of several kinds, such as segmental and sector-shaped
conductors, ropes, cores in one jacket, pipes and ducts, are declared and drawn in the
[Cable gallery](gallery.md).

## Materials

A [`Material`](@ref) contains the electrical properties of one material in its field `electric`,
an [`Electric`](@ref), and the thermal ones in its field `thermal`, a [`Thermal`](@ref). The
class of the material, `:conductor`, `:insulator` or `:semicon`, is the type parameter `K`, so
that the methods of the constitutive relations and of the formulations are dispatched on it.

```@example material
using LineCableModels
copper = Material(:conductor; electric = (; rho = 1.72e-8, alpha = 0.00393),
    thermal = (; rho = 1 / 401))
nothing # hide
```

Each property has a symbol, the name of its field, and a keyword in plain letters. A function
returns the property by its name. The electrical properties are:

| Property | Field | Keyword | Default | Function | Unit |
| --- | --- | --- | --- | --- | --- |
| electrical resistivity at the reference temperature | `ρ` | `rho` | none | [`resistivity`](@ref) | Ω·m |
| relative permittivity | `εᵣ` | `eps_r` | 1 | [`permittivity`](@ref) | dimensionless |
| relative permeability | `μᵣ` | `mu_r` | 1 | [`permeability`](@ref) | dimensionless |
| reference temperature | `T₀` | `T0` | 20 | [`reference_temperature`](@ref) | °C |
| temperature coefficient of the resistivity | `α` | `alpha` | 0 | [`temperature_coefficient`](@ref) | 1/K |
| polarization loss tangent, apart from the conduction given by `ρ` | `tanδ` | `tan_delta` | 0 | [`loss_tangent`](@ref) | dimensionless |

The thermal properties are:

| Property | Field | Keyword | Function | Unit |
| --- | --- | --- | --- | --- |
| thermal resistivity | `ρ` | `rho` | [`resistivity`](@ref) | K·m/W |
| heat capacity per unit volume | `c` | `c` | [`heat_capacity`](@ref) | J/(m³·K) |
| emissivity | `ε` | `eps` | [`emissivity`](@ref) | dimensionless |
| absorptivity of the solar radiation | `σ` | `sigma` | [`absorptivity`](@ref) | dimensionless |
| kinematic viscosity | `ν` | `nu` | [`viscosity`](@ref) | m²/s |
| coefficient of thermal expansion | `β` | `beta` | [`expansion`](@ref) | 1/K |

A thermal property that is not given is `nothing`.

These functions take a record and not the material, because a material has two resistivities.
With the [resistivity relation](theory/conductors.md#Resistivity) of a formulation and a
temperature, [`resistivity`](@ref) returns the electrical resistivity at that temperature:

```@example material
relation = CoaxialFormulation().resistivity
(resistivity(copper.electric), resistivity(copper.thermal),
    resistivity(relation, copper.electric, 90)) # [Ω·m], [K·m/W], [Ω·m]
```

The record of a material can be given to another, as in `thermal = copper.thermal`.

## Shapes

The cross-section of a region is a primitive, a subtype of [`AbstractPrimitive`](@ref), or
a cross-section that a function returns from primitives. The primitives are:

- [`Circular`](@ref): circular cross-section, such as a solid conductor or a round wire.
- [`Tubular`](@ref): annular cross-section, such as a tubular conductor.
- [`Rectangular`](@ref): rectangular container, or rectangular strand bent onto its layer in a
  circular pattern. The width of a strand lies along the layer and its height across it.
- [`SectorShaped`](@ref): sector-shaped cross-section, such as a sector-shaped conductor or a
  segment of a Milliken conductor.
- [`Elliptic`](@ref): elliptical cross-section, such as an elliptical duct.
- [`Polygonal`](@ref): cross-section bounded by straight edges, such as a duct bank.
- [`ArcPolygon`](@ref): cross-section bounded by one closed path of segments and arcs, such
  as a rectangle with rounded corners.

The function [`offset`](@ref) returns the layer of thickness `t` around the outline of a
cross-section or of a part. Such a layer represents an insulation, a semicon screen, a
sheath or a jacket. Around a circle or an annulus, the layer is an annulus. Around another
outline, it lies between the outline and its parallel at the distance `t`, such as the wall
of an elliptical duct.

The primitives and the cross-sections that the functions return are subtypes of [`AbstractShape`](@ref). The function
[`boundary`](@ref) returns the outline of a cross-section. The functions [`r_in`](@ref) and
[`r_ex`](@ref) return the inner and outer radii of a circle, an annulus or a sector.

The functions of the section [Cable parts](@ref) also return the
[`SectorShaped`](@ref) of a bent rectangular strand, which has the area of the strand, and the
[`PerforatedShape`](@ref), which is a cross-section with holes, such as the filler between
the wires of a layer or a layer around an outline other than a circle. The cross-section of a
pressed wire is a [`PackedShape`](@ref): its pressed outline, which has the area of the wire,
with the round wire before it was pressed, at the centroid of the outline. A [`Placement`](@ref) is a translation and a rotation relative to a
parent frame.

The exact outline of a cross-section is its [`Contour`](@ref BaseGeometry.Contour): closed
paths of segments and of circular or elliptic arcs. The region lies to the left of each
path: the outer path runs counterclockwise and the path around a hole clockwise. An
elliptic arc moved along its outward normal by a distance is a piece of the parallel of an
ellipse. An [`ArcPolygon`](@ref) is the region inside one such path. The area, the centroid
and the [`perimeter`](@ref) of an arc polygon are computed from its outline, as are those of
a sector with fillets or with sides that meet off its center.

The parallel of a curve lies at a distance along its outward normal, positive outward and
negative into the region. The function [`parallel`](@ref BaseGeometry.parallel) returns the
parallel of a curve or of a whole contour. In the parallel of a contour, the parallels of two
adjacent curves are cut where they meet. At a corner that turns away from the side of the
parallel, an arc about the corner joins them. The distance across the metal of a cross-section,
[`dimension`](@ref BaseGeometry.dimension), is twice the depth at which the inward parallel of
its outline first degenerates. The function [`stationary`](@ref BaseGeometry.stationary)
returns the parameters of two curves at which their distance is stationary, with that distance.
The least of these distances is the distance of the two curves.
[`turn`](@ref BaseGeometry.turn) returns the turn of a curve as a fraction of a revolution, and
[`perimeter`](@ref) its length.

## Cable parts

A cable is made of parts, subtypes of [`AbstractCablePart`](@ref). A `Solid` is one piece.
A `Group`, a `Stranded` and an `Enclosure` are collections, which differ in how their parts
lie and act:

- [`Solid`](@ref): one solid piece, a region: one material in one cross-section, identified
  by a tag. A region follows the cable straight or on helices. Its `helices` are pairs
  `circle => lay` of the circle on which a helix winds and its lay there, negative for a
  left-hand helix. The wire of a stranded core that is laid with other cores has two: one about
  the axis of its core and one about the axis of the cable. A straight region has no helix.
  The call `overlength(region)` returns the length of the path per unit length of cable.
- [`Group`](@ref): parts around one another, from the inside out, such as an insulated core
  or the whole cable.
- [`Stranded`](@ref): parts side by side in a container that act as one, with the filler
  between them, such as the wires of a conductor, the segments of a Milliken core or the
  strips of a tape. One material stands for them.
- [`Enclosure`](@ref): cables side by side in a container, each on its own, with the filler
  between them, such as the cores inside a common covering or the cables of a pipe. Each
  keeps its conductors and its layers. The enclosure is the space inside the covering. The
  covering is the next part of the cable.
- [`Terminal`](@ref): the metal of a part as one conductor, which is one node of the
  circuit. It is no piece of the cable.

The parts are declared from the inside out, so that each part exists when the part around it
is declared. The following functions take cross-sections or parts and return cross-sections
or parts:

- [`offset`](@ref)`(inner, t)`: layer of thickness `t` around the cross-section or the part
  `inner`. The region of the layer is `Solid(tag, offset(inner, t), material)`.
- `repeat(x, pattern)`: copies of the cross-section or of the part `x` at the places of a
  pattern, as a vector. The circles of the helices of a part are moved with it. This function is the `repeat` of Julia, with methods for
  cross-sections and parts. With a [`CircularPattern`](@ref), `n` copies are evenly
  distributed on a circle about the center of their frame. The radius of the circle is
  declared, as in `CircularPattern(n; r)`, or it follows from the outline `inner` on which
  the copies of `shape` lie, as in `CircularPattern(n, inner, shape)`. In this pattern, a
  rectangular strand is bent into an annular sector of the same area. Copies that overlap on
  the circle throw an [`OverlapError`](@ref LineCableModels.DataModel.OverlapError). The
  overlap is that of the declared cross-sections: six equal wires around an equal wire touch
  each other, at any lay. The width of a wire or of a strip on a helix along the circle is its
  declared width times its [`overlength`](@ref), 2.2 % more at a lay ratio of 15. A
  clearance for this width is declared with the keyword `gap_frac` of the pattern or of the
  builders [`wires`](@ref) and [`tape`](@ref), as in `gap_frac = overlength(lay, r) - 1`.
- [`helical`](@ref)`(x, lay, r)`: region or part `x` on a helix of radius `r` about the axis
  of its frame. The radius is that of the course of `x`, such as `pattern.r` of the pattern
  that places it. For a round wire beside the axis, it is the distance of its center from the
  axis. The lay is a [`LayRatio`](@ref), the ratio of the lay
  length to the mean diameter of the layer. It is otherwise a [`Pitch`](@ref), the lay
  length itself, or a [`LayAngle`](@ref), the angle between the helix and the axis of the
  cable. With `dir = -1`, the helix is left-handed. The call is broadcast over the copies of
  a layer, as in `helical.(repeat(wire, pattern), lay, pattern.r)`. The functions
  [`pitch`](@ref) and [`overlength`](@ref) return the lay length and the length of the helix
  per unit length of cable, respectively. One region about the axis represents a laid
  layer, such as a tube for helical tapes, with the mean radius of the layer as `r`. Tapes
  around an outline that is not round have the perimeter of the middle of their layer over
  ``2\pi`` as `r`. With `axis`, the helix winds about another point of the frame of `x`, such
  as `axis = centroid(layer)` for tapes wound around a sector.
- [`pack`](@ref)`(layout, container, wires)`: round wires of a strand placed inside a
  container. With the layout `Circular`, the radius of each wire is unchanged, and the wires
  are moved to new positions inside the container where one of them crosses it. With the
  layout [`PowerDiagram`](@ref)`()`, the wires are pressed into the container, and the area
  of each wire is preserved. The circles of the helices are moved with the wires, and the
  declared lay holds on the moved circle. `Stranded(tag, container, material, layout, wires)`
  returns the wires that `pack` places in the container, in their filler.

The core of the cable below has a central wire and six wires laid around it, in a container
that is a circle. An insulation lies around the core. The screen has 30 wires laid on the
insulation, in a container that is the layer that the wires occupy. Each
of the two conductors is a terminal, and a jacket lies around the screen:

```@example data-model
using LineCableModels
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
air = Material(:insulator; electric = (; rho = Inf))
wire = Solid(:core, Circular(1.0e-3), copper) # [m]
layer = helical.(repeat(wire, CircularPattern(6; r = 2.0e-3)), LayRatio(12), 2.0e-3) # [m]
conductor = Terminal(:core, Stranded(:core_fill, Circular(3.0e-3), air, [wire; layer])) # [m]
main = Solid(:insulation, offset(conductor, 4.0e-3), polyethylene) # [m]
strand = Solid(:screen, Circular(0.5e-3), copper) # [m]
pattern = CircularPattern(30, boundary(main), strand.shape)
laid = helical.(repeat(strand, pattern), LayRatio(10), pattern.r)
wire_screen = Terminal(:screen, Stranded(:screen_fill, offset(main, 1.0e-3), air, laid)) # [m]
declared = build(CableDesign, "screened_cable", conductor, main, wire_screen,
    Solid(:jacket, offset(wire_screen, 2.0e-3), polyethylene)) # [m]
r_ex(boundary(declared)) # [m]
```

Each part in a container lies at its own place. It is a copy that `repeat` returns, or a
part that [`@at`](@ref) places at its coordinates. A design is one group. Inside an
enclosure, each cable is a group among its parts, such as a cable of a pipe or a core of a
cable.

A terminal contains the parts of one conductor: a region, a stranded part such as the wires
of a core in their filler, or a group of conductive layers. In the group of the cable, a
dielectric layer lies beside the terminal. A stranded part contains no terminal: the terminal
of a conductor stands around its strands. The parts of an enclosure contain the terminals of
their cables, such as the cores inside a pipe.

In a [`LinearPattern`](@ref), `n` copies are placed on a line at a pitch, centered on the
center of the part that contains them. Both patterns are subtypes of [`AbstractLayoutPattern`](@ref),
and [`placements`](@ref) returns the placement of each copy.

## Builders

The call `build(CableDesign, id, parts...)` builds a design from its parts, from the inside
out. The conductive regions of the part of a [`Terminal`](@ref) are assigned to one terminal.
The builders below return the parts of the usual cables. The builder of a layer takes
the part inside it as its first argument.

The builders of a form accept a material of any class:

- [`solid`](@ref)`(material, shape)`: one piece in the cross-section `shape`.
- [`shell`](@ref)`(inner, material; t)`: one layer of thickness `t` around the part `inner`.

The builders of a role accept a material of the classes of that role. A call with another
class throws a `MethodError`:

| Builder | Part | Class of the material |
| --- | --- | --- |
| [`core`](@ref) | solid conductor, a circle of radius `r` or the cross-section `shape`, such as a sector or a tube around a filler | `:conductor` |
| [`filler`](@ref) | filler in the cross-section `shape`, such as the oil duct of a hollow conductor | `:insulator` |
| [`insulation`](@ref), [`bedding`](@ref), [`jacket`](@ref) | layer of thickness `t` | `:insulator` |
| [`screen`](@ref) | layer of thickness `t` | `:semicon` or `:conductor` |
| [`sheath`](@ref) | layer of thickness `t` | `:conductor` |
| [`stranded`](@ref) | layers of round wires or rectangular strands on helices, with the filler of the conductor | `:conductor` |
| [`wires`](@ref) | one layer of round wires on a helix, placed directly on the part inside them and completed by the filler of the layer | `:conductor` |
| [`tape`](@ref) | strips on a helix on the part inside them, each bent into an annular sector of its area | any |

A layer whose material is of another class than its role is a `shell` under the tag of that
role, such as a semiconducting bedding: `shell(below, semicon; t, tag = :bedding)`.

The last builders place parts that are already declared:

- [`rope`](@ref): layers of a stranded conductor or of another part on helices, with the
  filler between them.
- [`cores`](@ref): cores placed on a circle, each one with the terminals of its own, or copies of
  one core under the names of their terminals.
- [`duct`](@ref): container filled with a material around the components inside it, such
  as the inside of a pipe.

The function [`stranded`](@ref) accepts a lay and an angle of the first member for each layer,
or one value of each for all layers. In a conductor with no part inside, the first layer lies
about the center: one wire is the wire at the center, and the wires of a larger first layer
touch each other. In a conductor around a part, such as the channel of a hollow conductor, the
first layer lies on the outline of that part. Each next layer lies on the layer inside it. The
layer of a [`tape`](@ref) is completed by a filler.

The placement of the wires inside `boundary` is declared with the keyword `packing` of
[`stranded`](@ref), which is the layout of [`pack`](@ref). With the default, `Circular`, each wire is round. With `PowerDiagram()`,
the wires are pressed.

The cable below is the cable of the section [Cable parts](@ref), declared with the builders:

```@example data-model
using LineCableModels
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
conductor = Terminal(:core,
    stranded(copper; shape = Circular(1.0e-3), n = (1, 6), lay = LayRatio(12),
        boundary = Circular(3.0e-3), tag = :core)) # [m]
main = insulation(conductor, polyethylene; t = 4.0e-3) # [m]
wire_screen = Terminal(:screen,
    wires(main, copper; shape = Circular(0.5e-3), n = 30, lay = LayRatio(10),
        tag = :screen)) # [m]
cable = build(CableDesign, "screened_cable", conductor, main, wire_screen,
    jacket(wire_screen, polyethylene; t = 2.0e-3)) # [m]
cable
```

The REPL displays a design, and each part of one, as a tree. Each terminal contains the strands
of its conductor. The line of a `Stranded` contains the tag of its fill region, its container
with the wires as holes, and the fill material. The wires are the regions below that line.
Consecutive wires that differ only in their place share one line, with their number, such as
`6 × Solid`. The line of a laid wire ends with its overlength `ℓ` and the turns per unit length
`N` of each of its helices, and the center wire is straight. The insulation and the jacket are
the annuli that [`offset`](@ref) returns.

The cores of a three-core cable lie in a common filler. They are the components of a
[`duct`](@ref), and [`cores`](@ref) places them on a circle. Each core is a group of its
conductor, under a terminal with a name of its own, and its insulation:

```@example data-model
function phase(name)
    metal = Terminal(name, core(copper; r = 2.0e-3)) # [m]
    return Group(metal, insulation(metal, polyethylene; t = 1.0e-3)) # [m]
end
bundle = duct(polyethylene; shape = Circular(7.0e-3), tag = :filler,
    components = cores(phase.((:a, :b, :c)); r = 3.5e-3)) # [m]
three_cores = build(CableDesign, "three_cores", bundle,
    jacket(bundle, polyethylene; t = 1.5e-3)) # [m]
terminals(three_cores)
```

The cross-sections of further cables are drawn in the [Cable gallery](gallery.md), each with
its declaration.

## Cable designs

The call `build(CableDesign, id, parts...)` builds a [`CableDesign`](@ref) from the parts.
The design contains the parts as one group, each with its cross-section in the frame of the
cable. The function [`regions`](@ref) returns the regions from the inside out, each a
[`Solid`](@ref), [`terminals`](@ref) returns the terminals with their parts, and
[`boundary`](@ref) returns the outline. The values are stored in the floating-point type `T`
of the design. The numbers of the cross-sections and the materials are promoted to `T`
together with `Float64`.

Each terminal contains its conductor alone, and each conductive region of a design lies
inside a terminal. [`Terminal`](@ref) throws an `ArgumentError` for a group with a
dielectric layer, and `build` throws one for a conductive region outside every terminal.
The regions of a design cover its outline: `build` throws a `DomainError` when a part
overlaps the part inside it or leaves a gap around it. `Stranded` and `Enclosure` throw one when
two of their parts overlap or a part crosses the container.

## Equivalent coaxial representation

In the coaxial formulations, a cable is represented by a set of concentric tubes. The
constructor `CableData(design)` computes this representation, the [`CableData`](@ref) of the
cable. The design contains the parts and their geometry. The data contain the `tubes` of the
cable from the inside out, each with its radii, its material and the helices of its current.
Each helix is given by its circle and its turns per unit length. A tube is a conductor or a
dielectric layer. The cross-sections and the helices of the regions of the design are reduced
to these values.

The regions of the equivalent cable are listed in `regions`. Each conductor
is one region of one material, under the name of its terminal, and each dielectric layer is
one region. The region of a conductor that is not round has its declared cross-section, as
does the region of a layer around it. With Makie loaded, `plot(CableData(design))` draws these
regions as `plot(design)` draws those of the design. Several declarations of one cable result
in the same data.

In the data of the cable declared above, one circle represents the seven wires of the
core and their fill. One annulus represents the 30 wires of the screen. Each has the name of
its terminal and its equivalent material. The insulation and the jacket are the regions of
the design:

```@example data-model
CableData(cable)
```

The copper of the wires has the resistivity ``1.7241 \times 10^{-8}`` Ω·m and the relative
permeability 1. The circle `:core` has ``2.28 \times 10^{-8}`` Ω·m, because it includes the
fill and because the six laid wires are longer than the cable. With its relative permeability
of 1.29, the circle has the geometric mean radius of the seven wires. The annulus `:screen`
has ``3.61 \times 10^{-8}`` Ω·m and 1.20 for the same reasons.

Each terminal is one conductor. Its tube spans its conductive regions and the fillers between
them. With its material, the tube has the DC resistance and the geometric mean radius of those
regions. The function [`equivalent_circuit`](@ref DataModel.equivalent_circuit) returns these
two quantities for the regions in parallel, with the temperature coefficient of the resistance
and the helices of the current. The function
[`equivalent_material`](@ref DataModel.equivalent_material) returns the material with which the
cross-section of the conductor has them. A strand laid on a helix is longer than the cable by
its overlength, which increases the resistivity of the tube.

The tube has the outline declared for the conductor, such as the container of the fill
of a stranded conductor. Inside a round container it is a circle, or a tube that begins where
the part inside it ends. The fill lies inside the tube, between the wires and out to the
container, and has no tube of its own. A conductor that is not round is represented
by the equivalent cylinder of its area and its perimeter. The filler of a duct with an outline
other than a circle, such as a rectangular duct, ends at the circle of the duct's perimeter. A
layer around such a duct is the annulus of its thickness outside that circle.

The current of a laid conductor follows the helices of its wires and has an axial field, as
in a solenoid. The field of each helix fills the circle on which it winds. Two helices are
linked over the area that their circles share, whether they belong to one conductor or to two,
such as a stranded core and the wire screen around it. The function
[`solenoid_correction`](@ref DataModel.solenoid_correction) returns this linkage, with its
equation. In the coaxial formulation, it adds to the self and the mutual impedances of the
conductors.

The cores of a cable can be laid on a helix about its axis. Such cores are longer than the
cable by the overlength of the helix, which increases the resistivity of their conductors. The
helix is common to the cores, and its axial field links them. The field is zero where their
currents sum to zero.

A cable can contain other cables, such as three cores in a steel pipe. Each part of an
[`Enclosure`](@ref) that has a conductor is then reduced to a `CableData` of its own, about the
centroid of its first conductor. A part whose conductors are those of its own members, such as
three cores in one jacket, lies about the centroid of its outermost region. These data are the
`members` of the cable around them, and the first tube of that cable is the filler around the
members. The regions of a part without a conductor belong to the cable around it. So do the
regions and the members of a part whose filler and layers all have the material of the fill of
the enclosure, because no surface bounds that part. In the
coaxial formulation, each member is represented about its own axis inside the filler. In the
finite element model, each region is represented as declared.

The constructor `CableData(system)` computes the data of a system. Its members are the cables,
and it has no tubes. The coaxial formulation is computed from these data.

## Cable systems

The call `build(CableSystem, designs, placements; connections, id)` places each
design at its [`Placement`](@ref) in the frame of the system. With the connections of each
cable, a conductor index `k ≥ 1` is assigned to each terminal of its design. Terminals with the
same index are connected along the whole line and form one conductor, called a bundle. The
subconductors of a phase of an overhead line are a bundle, and so are a sheath and the armor in
contact with it.

A system describes one cross-section. What is connected at the ends and at the joints of the
line is given to the [line model](theory/line-models.md), and so is the length. A sheath or an
earth wire that is grounded there, as in `bothends(line, 12e3, :sheath)`, has an index of its
own in the system.

The index says which terminals form a conductor, and does not order the conductors. The rows of the line
parameters are the conductors in the order in which `connections` first names them.

The functions [`trefoil`](@ref) and [`flat`](@ref) return the placements of identical cables
in a formation. In a trefoil, three cables are placed on the vertices of an equilateral
triangle. In a flat formation, `n` cables are placed on a line in the direction `angle`. The keyword `spacing` is the
distance between the centers of neighbors, and cables touch when it equals their outer
diameter.

## Convenience macros

With the macros [`@design`](@ref), [`@terminal`](@ref), [`@at`](@ref), [`@duct`](@ref),
[`@system`](@ref), [`@trefoil`](@ref) and [`@flat`](@ref), the calls of the sections above
are written as blocks, with one part or one cable on each line.
Each macro expands to such a call, and `@macroexpand` returns it.

The parts of one terminal, such as an aluminum wire and its copper cladding, are listed,
from the inside out, in a block of `@terminal`. In
each line after the first, `below` is the part of the line before it, so the builder of a
layer takes `below` as the part inside it. The
block expands to a
[`Terminal`](@ref) of the [`Group`](@ref) of its parts:

```@example data-model
@macroexpand @terminal :core begin
    core(aluminum; r = 4.0e-3) # [m]
    sheath(below, copper; t = 0.4e-3, tag = :cladding) # [m]
end
```

The parts of a cable are listed, from the inside out, in a block of `@design`, in which
`below` has the same meaning. Inside it, `below` in the first line of a block of
`@terminal` is the part before the terminal. A line that is a name, such as a part
declared before the block, is one part as it is. The block
expands to
`build(CableDesign, id, parts...)`, and each block of `@terminal` in it expands in place:

```@example data-model
@macroexpand @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
    insulation(below, polyethylene; t = 1.0e-3) # [m]
end
```

With the macro `@at`, a part is placed at the coordinates `x` and `y`, turned by the angle
`φ`. The macro expands to the call of `resolve` with a [`Placement`](@ref) and the part, which
returns the part at that place, as an [`Enclosure`](@ref) accepts each of its parts:

```@example data-model
@macroexpand @at member (0.0, 5.0e-3, π / 2)
```

With the macro `@duct`, a duct is declared as a block of the parts placed in it. The macro
expands to
[`duct`](@ref) with the parts as its `components`:

```@example data-model
@macroexpand @duct polyethylene shape = Circular(7.0e-3) tag = :filler begin # [m]
    @at phase_a (-3.5e-3, 0.0) # [m]
    @at phase_b (3.5e-3, 0.0) # [m]
end
```

The cables of a line are listed in a block of `@system`. In each line of the block, one design
is placed with `@at`, and the conductor index of each of its terminals is given after the
coordinates.
The block expands to `build(CableSystem, designs, placements; connections, id)`, with one
design, one placement and one connection for each cable. The block
below and the call after it return the same system:

```@example data-model
wire = build(CableDesign, "bare_wire", Terminal(:core, core(copper; r = 4.0e-3))) # [m]
pair = @system "pair" begin
    @at wire (0.0, -1.0) core = 1 # [m]
    @at wire (0.1, -1.0) core = 2 # [m]
end
same = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(0.1, -1.0)];
    connections = [[:core => 1], [:core => 2]], id = "pair")
pair.terminals == same.terminals && pair.placements == same.placements
```

In a line of the block, the copies of one design can also be placed in a formation, with
`@trefoil` or `@flat`. In a formation, an index is one value for every copy or one value per copy. The
system below contains two circuits of the cable of the section [Builders](@ref), and the
label and the conductor index of each terminal are given in its table of terminals:

```@example data-model
circuits = @system "two_circuits" begin
    @trefoil cable (-0.5, -1.0) spacing = 2r_ex(boundary(cable)) core = (1, 2, 3) screen = (7, 8, 9) # [m]
    @trefoil cable (0.5, -1.0) spacing = 2r_ex(boundary(cable)) core = (4, 5, 6) screen = (10, 11, 12) # [m]
end
circuits.terminals
```

## Earth model

An [`EarthModel`](@ref) consists of a semi-infinite air layer above the layers of the earth.
Each layer is an [`EarthLayer`](@ref). It contains its electrical and its thermal properties in
the fields `electric` and `thermal`, as a [`Material`](@ref) does, and its thickness in the
field `thickness`. The last earth layer is semi-infinite, and each layer above it has a
finite thickness. The function [`homogeneous`](@ref) builds the model of an air layer, with
relative permittivity and permeability equal to 1, above a homogeneous earth:

```@example material
soil = homogeneous(electric = (; rho = 100, eps_r = 10), thermal = (; rho = 1.0))
layer = last(soil.layers)
(resistivity(layer.electric), resistivity(layer.thermal), layer.thickness) # [Ω·m], [K·m/W], [m]
```

The macro [`@layers`](@ref) builds a model from the layers of its block, from the top down. A
layer without `thickness` is semi-infinite.

The computation of the line parameters reads the electrical resistivity, the relative
permittivity and the relative permeability of a layer, and none of its other properties. The
loss tangent is read under the relation `:lossy` of the slot `earth_properties`, and for a
medium prescribed as the option `Γ`.

## Interface between air and earth

The earth surface corresponds to the line `y = 0` in the frame of the system. Cables above
this line are located in air, and cables below it in the earth. A cable can touch the
interface but cannot cross it. [`LineParametersProblem`](@ref) throws an `ArgumentError` for a
cable that crosses it. A computation with the earth-return formula `:martins2026` also rejects a
cable that touches the interface. In the finite-element model, a film of the medium separates
that cable from the interface, as described under [Finite element solver](@ref).
