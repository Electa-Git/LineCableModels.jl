# Cable data model

```@meta
CurrentModule = LineCableModels
```

The data model describes the cross-section of each cable and the arrangement of the cables
in a line. A cable is declared as a tree of parts, which [`build`](@ref) resolves into a
[`CableDesign`](@ref). The design contains the resolved tree, the placed regions of the cable
and the tables that relate them to terminals and repeats. The designs placed in one cross-section, with a
conductor index assigned to each terminal, form a [`CableSystem`](@ref). A problem contains
the system, as described in [Line parameters](computing.md).

A design is a declaration, and its resolution is geometric: the resolution determines where
each region lies and which part lies on which. The equivalent electric parameters of a design
are computed by the function [`make_blueprint`](@ref), which returns them as a
[`CableBlueprint`](@ref). The [Cable gallery](gallery.md) declares and draws cables of several
kinds, such as segmental and sector-shaped conductors, ropes, cores in one
jacket, pipes and ducts.

## Materials

A [`Material`](@ref) stores the properties of one material. The class of the material,
`:conductor`, `:insulator` or `:semicon`, is the type parameter `K`, so that the material
laws and the formulations dispatch on it. The properties of a material are, in order:

| Field | Meaning | Unit |
| --- | --- | --- |
| `rho` | electrical resistivity at the reference temperature `T0` | Ω·m |
| `eps_r` | relative permittivity | dimensionless |
| `mu_r` | relative permeability | dimensionless |
| `T0` | reference temperature | °C |
| `alpha` | temperature coefficient of the resistivity | 1/°C |
| `rho_thermal` | thermal resistivity | K·m/W |
| `theta_max` | maximum continuous operating temperature | °C |
| `tan_delta` | polarization loss tangent, apart from the conduction given by `rho` | dimensionless |
| `sigma_solar` | solar-absorption coefficient | dimensionless |

The constructor `Material(kind, rho, eps_r, mu_r, T0, alpha, …)` takes the properties by
position after the class, whereas [`material`](@ref) takes the same values as keywords, with
the same defaults.

## Shapes

The cross-section of a region is declared by a primitive, a subtype of
[`AbstractPrimitive`](@ref), or by an offset:

- [`Circular`](@ref): circular cross-section, such as a solid conductor or a round wire.
- [`Tubular`](@ref): annular cross-section, such as a tubular conductor.
- [`Rectangular`](@ref): rectangular container, or rectangular strand that a circular pattern
  bends onto its layer. The width of a strand lies along the layer and its height across it.
- [`SectorShaped`](@ref): sector-shaped cross-section, such as a sector-shaped conductor or a
  segment of a Milliken conductor.
- [`Elliptic`](@ref): elliptical cross-section, such as an elliptical duct.
- [`Polygonal`](@ref): cross-section bounded by straight edges, such as a duct bank.
- [`ArcPolygon`](@ref): cross-section bounded by one closed path of segments and arcs, such
  as a rectangle with rounded corners.
- [`Offset`](@ref): layer of thickness `t` around the outline of the part beneath it. An
  offset represents an insulation, a semicon screen, a sheath or a jacket, and is resolved
  against that outline when the design is built. Around a circle, the layer is an annulus.
  Around another outline, it lies between the outline and its parallel at the distance
  `t`, such as the wall of an elliptical duct.

The primitives and the resolved cross-sections are subtypes of [`AbstractShape`](@ref). The function
[`boundary`](@ref) returns the outline of a cross-section. The functions [`r_in`](@ref) and
[`r_ex`](@ref) return the inner and outer radii of a circle, an annulus or a sector.

The resolution also produces cross-sections that are not declared by any region, namely the
[`SectorShaped`](@ref) of a bent rectangular strand, which has the area of the strand, and the
[`PerforatedShape`](@ref), which is a cross-section with holes, such as the filler between
the wires of a layer or a layer around an outline other than a circle. The cross-section of a
pressed wire is an arc polygon with the area of the wire. A [`Placement`](@ref) is a translation and a rotation relative to a
parent frame.

The exact outline of a cross-section is its [`Contour`](@ref BaseGeometry.Contour): closed
paths of segments and of circular or elliptic arcs, each counterclockwise. An elliptic arc
moved along its outward normal by a distance is a piece of the parallel of an ellipse. An
[`ArcPolygon`](@ref) is the region inside one such path. The area, the centroid and the
[`perimeter`](@ref) of an arc polygon are computed from its outline, as are those of a sector
with fillets or with sides that meet off its center.

The parallel of a curve lies at a distance along its outward normal, positive outward and
negative into the region. The function [`parallel`](@ref BaseGeometry.parallel) gives the
parallel of a curve or of a whole contour. At the junction of two curves, it gives the ends
of their two parallels. The distance across the metal of a cross-section,
[`dimension`](@ref BaseGeometry.dimension), is twice the depth at which the inward parallel of
its outline first degenerates. The function [`clearance`](@ref BaseGeometry.clearance) gives
the nearest points of two curves, and [`turn`](@ref BaseGeometry.turn) the turn and length of
one.

## Cable parts

The parts are subtypes of [`AbstractCablePart`](@ref):

- [`Region`](@ref): one material in one cross-section, identified by a tag.
- [`Stack`](@ref): parts layered outward, each one resolved against the outline of the parts
  beneath it.
- [`Terminal`](@ref): conductive regions of a part assigned to one terminal, which is one
  node of the circuit.
- [`Repeat`](@ref): part repeated at the placements of a pattern. With a
  [`CircularPattern`](@ref), `n` copies are evenly distributed on a circle around the center
  of the enclosing part, either at a declared radius or at an [`Offset`](@ref) from the
  outline beneath them. The pattern bends a rectangular strand into an annular sector of the
  same area.
- [`Lay`](@ref): copies of a repeat laid along the cable on a [`Helix`](@ref), whose
  [`LayRatio`](@ref) is the ratio of the lay length to the mean diameter of the layer. The
  functions [`pitch`](@ref) and [`overlength`](@ref) return the lay length and the length of
  the helix per unit length of cable, respectively. A copy at the radius 0 lies straight
  along the axis, and its lay length is infinite.
- [`Group`](@ref): primitives of one conductor or one dielectric layer in a container, with
  the filler between them.
- [`Packing`](@ref): declaration that a group places the round wires of its strand inside
  its container.
- [`Enclosure`](@ref): filler of one material around the components placed in it, filling
  the container outside their outlines.
- [`Assembly`](@ref): one unit of cable, its parts from the inside out.

A component of an enclosure is a part at its placement, or a copy of a repeated part. Each design is one assembly. A
cable that lies apart from others inside an enclosure, such as a cable of a pipe, is an
assembly among its components. A core of a cable is a stack.

The terminal of a conductor contains its group, and a group contains no terminal. A
packing is the contents of its group and contains the wires. The radius of each wire is
unchanged, and the wires are moved to new positions inside the container where one of them
crosses it. With the layout [`PowerDiagram`](@ref), the wires are pressed into the container,
and the area of each wire is preserved. In a group without a packing, the contents are placed as
declared.

A [`Pitch`](@ref) declares the lay of a helix by the lay length itself. A
[`LayAngle`](@ref) declares it by the angle between the helix and the axis of the cable. A
lay over one region declares a laid conductor whose metal is represented by that region.

A [`LinearPattern`](@ref) places `n` copies on a line at a pitch, centered on the center of
the part that contains them. Both patterns are subtypes of [`AbstractLayoutPattern`](@ref),
and [`placements`](@ref) returns the placement of each copy and the cross-section that the
copies share.

## Builders

The call `build(CableDesign, id, parts...)` builds a design from its parts, from the inside
out. A [`Terminal`](@ref) assigns the conductive regions of its part to one terminal. A
[`Stack`](@ref) in a terminal can list the dielectric layers of the conductor after it.
The builders below return the parts of the usual cable layers:

- [`core`](@ref): solid conductor of radius `r`.
- [`solid`](@ref): solid conductor in the cross-section `shape`, such as a sector or a tube
  around a filler.
- [`filler`](@ref): filler in the cross-section `shape`, such as the oil duct of a hollow
  conductor.
- [`insulation`](@ref), [`screen`](@ref), [`sheath`](@ref), [`bedding`](@ref) and
  [`jacket`](@ref): layer of thickness `t` over the outline of the part beneath it.
- [`stranded`](@ref): layers of round wires or rectangular strands on helices, with the
  filler of the conductor.
- [`wires`](@ref): one layer of round wires on a helix, placed directly over the outline
  beneath them and completed by the filler of the layer.
- [`tape`](@ref): strips on a helix over the outline beneath them, each bent into an annular
  sector of its area.
- [`rope`](@ref): layers of a stranded conductor or of another part on helices, with the
  filler between them.
- [`cores`](@ref): equal cores on a circle, each one a terminal with a name of its own.
- [`duct`](@ref): container filled with a material around the components inside it, such
  as the inside of a pipe.

The function [`stranded`](@ref) accepts a lay and an angle of the first member for each layer,
or one value of each for all layers. The first layer lies on the part inside the conductor, such as
a central wire or a filler. With no part inside, a layer of one wire is the wire at the
center of the cable. A filler completes the layer of a [`tape`](@ref).

The keyword `packing` of [`stranded`](@ref) declares how the wires are placed inside
`boundary`. With the default, [`Packing`](@ref), each wire is round. With `PowerDiagram()`,
the wires are pressed, and with `identity` they are placed as declared.

The cable below has a core of seven wires and a screen of 30 wires, each in a terminal of
its own. An insulation lies between them, and a jacket around the screen:

```@example data-model
using LineCableModels
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
polyethylene = Material(:insulator, 1.0e14, 2.3)
cable = build(CableDesign, "screened_cable",
    Terminal(:core,
        stranded(copper; shape = Circular(1.0e-3), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3.0e-3), tag = :core)), # [m]
    insulation(polyethylene; t = 4.0e-3), # [m]
    Terminal(:screen,
        wires(copper; shape = Circular(0.5e-3), n = 30, lay = LayRatio(10),
            tag = :screen)), # [m]
    jacket(polyethylene; t = 2.0e-3)) # [m]
cable
```

The REPL displays a design, and each part of one, as its resolved tree. Each terminal
contains the group of its conductor. The line of a group gives the tag of its fill region,
its container with the wires as holes, and the fill material. The group of the core contains
a packing, which contains the stack of the center wire and the layer of six wires. Each layer, the
center wire included, is a lay around a repeat, with the number of its placements above the
region of one wire. The insulation and the jacket are the annuli that their offsets resolve
to.

The [Cable gallery](gallery.md) draws the cross-sections of further cables, each with its
declaration.

## Cable designs

The call `build(CableDesign, id, parts...)` resolves the parts into a [`CableDesign`](@ref).
The design stores the resolved tree, the placed regions from the inside out and the tables of
terminals and repeats. The lays, the repeats, the groups and the enclosures are nodes of the tree. Each placed region is a
[`CablePart`](@ref) containing its declaration and its resolved cross-section. The
resolved values are stored in the floating-point type `T` of the design. The numbers of the
cross-sections and the materials promote to `T` together with `Float64`.

The resolved tree has one form for the terminals of a cable, whichever way its parts declare
them. It is one assembly from the inside out, and each terminal in it contains its conductor
alone. The dielectric layers that a terminal lists lie beside it in the assembly.

## Equivalent coaxial representation

The coaxial formulations represent a cable as a set of concentric tubes. The function
`make_blueprint(design)` computes this representation and returns it as a
[`CableBlueprint`](@ref). The design contains the declaration and the geometry. The
blueprint contains the tube and the material of each conductor. It also contains the dielectric layers
of the insulation interval of the conductor and the relative permeability of that interval,
`mu_r_ins`. The function reduces the lays, the repeats, the offsets and the packings of the
design to these values.

The blueprint also lists the regions of the equivalent cable, in `regions`. Each conductor
is one region of one material, under the name of its terminal, and each dielectric layer is
one region. The region of a conductor that is not round has its declared cross-section, as
does the region of a layer around it. With Makie loaded, `plot(blueprint)` draws these regions
as `plot(design)` draws those of the design. Several declarations of one cable give the same
blueprint.

In the blueprint of the cable declared above, one circle represents the seven wires of the
core and their fill. One annulus represents the 30 wires of the screen. Each has the name of
its terminal and its equivalent material. The insulation and the jacket are the regions of
the design:

```@example data-model
make_blueprint(cable)
```

The copper of the wires has the resistivity ``1.7241 \times 10^{-8}`` Ω·m and the relative
permeability 1. The circle `:core` has ``2.28 \times 10^{-8}`` Ω·m, because it includes the
fill and because the six laid wires are longer than the cable. Its relative permeability of
1.29 gives the circle the geometric mean radius of the seven wires. The annulus `:screen`
has ``3.61 \times 10^{-8}`` Ω·m and 1.20 for the same reasons.

Each terminal is one conductor. Its tube spans its conductive regions and the fillers
between them. Its material reproduces the DC resistance and the geometric mean radius of
those regions. The function [`equivalent_rlcg`](@ref DataModel.equivalent_rlcg) gives these
two quantities for the regions in parallel. The function
[`equivalent_material`](@ref DataModel.equivalent_material) gives the material with which
the cross-section of the conductor has them. A strand laid on a helix is longer than the cable by its overlength,
which increases the resistivity of the tube.

The tube has the outline that the conductor declares, such as the container of the fill
of a stranded conductor. Inside a round container it is a circle, or a tube that begins where
the part inside it ends. The fill lies inside the tube, between the wires and out to the
container, and is not a layer of the interval. A conductor that is not round is represented
by the equivalent cylinder of its area and its perimeter. The filler of a duct with an outline
other than a circle, such as a rectangular duct, ends at the circle of the duct's perimeter. A
layer around such a duct is the annulus of its thickness outside that circle.

The helical path of the current of a laid conductor introduces a solenoid correction in the
relative permeability of its interval. Only a helix about the axis of the conductor adds
turns. The strand lay of a rope member off that axis only lengthens its wires. The cores of a
cable can be laid on a helix about its axis. Such cores are longer than the cable by the
overlength of the helix, which increases the resistivity of their conductors. The equations
are given in the docstring of [`make_blueprint`](@ref).

The numerical input of the coaxial formulation, `CoaxialInput`, is built from the blueprint
of each design of a system, with the placements and the connections of the system.

An [`Enclosure`](@ref), such as the inside of a pipe or of a duct, has no equivalent. Its
fill is a region of the blueprint as the design places it. Each of its components is reduced
to its own concentric stack of conductors about its axis. The blueprint lists the conductors
of each stack in `stacks`, the cable first, and the axis of each stack in `positions`. The
axis of a component is the centroid of its first conductor.

The stacks inside a stack are its members, which `members` lists. The regions of a stack around its
members, such as the fill inside a pipe, form its interior, whose
layers `interior_ranges` gives. The interior is a filler around the members, then the
annuli outside it. The members and the regions of a component without a conductor of its own, such as three
cores in one jacket, belong to the stack around it. The coaxial formulation computes each
member about its axis in the interior of that stack. The finite element model computes each
region as declared.

## Cable systems

The call `build(CableSystem, designs, placements; connections, id, line_length)` places each
design at its [`Placement`](@ref) in the frame of the system. The connections of each cable
assign a conductor index to each terminal of its design:

- An index `k ≥ 1` connects the terminal to conductor `k` of the circuit.
- Terminals with the same index are bonded and form one conductor, called a bundle.
- The index `0` grounds the terminal, which is then eliminated by the Kron reduction.

The functions [`trefoil`](@ref) and [`flat`](@ref) return the placements of identical cables
in a formation. A trefoil places three cables on the vertices of an equilateral triangle. A
flat formation places `n` cables on a line in the direction `angle`. The keyword `spacing` is the
distance between the centers of neighbors, and cables touch when it equals their outer
diameter.

## Convenience macros

The macros [`@design`](@ref), [`@terminal`](@ref), [`@at`](@ref), [`@duct`](@ref),
[`@system`](@ref), [`@trefoil`](@ref) and [`@flat`](@ref) write the calls of the sections
above as blocks, with one part or one cable on each line.
Each macro expands to such a call, and `@macroexpand` returns it.

A block of `@terminal` lists the parts of one terminal from the inside out. It expands to a
[`Terminal`](@ref) of the [`Stack`](@ref) of its parts:

```@example data-model
@macroexpand @terminal :core begin
    core(copper; r = 4.0e-3) # [m]
    insulation(polyethylene; t = 1.0e-3) # [m]
end
```

A block of `@design` lists the parts of a cable from the inside out. It expands to
`build(CableDesign, id, parts...)`, and each block of `@terminal` in it expands in place:

```@example data-model
@macroexpand @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3) # [m]
    end
    insulation(polyethylene; t = 1.0e-3) # [m]
end
```

The macro `@at` places a part at the coordinates `x` and `y`, turned by the angle `φ`. It
expands to the pair of a [`Placement`](@ref) and the part, the form in which an
[`Enclosure`](@ref) accepts each of its components:

```@example data-model
@macroexpand @at member (0.0, 5.0e-3, π / 2)
```

The macro `@duct` declares a duct as a block of the parts placed in it. It expands to
[`duct`](@ref) with the parts as its `components`:

```@example data-model
@macroexpand @duct polyethylene shape = Circular(7.0e-3) tag = :filler begin # [m]
    @at phase_a (-3.5e-3, 0.0) # [m]
    @at phase_b (3.5e-3, 0.0) # [m]
end
```

A block of `@system` lists the cables of a line. Each line of the block places one design
with `@at` and gives the conductor index of each of its terminals after the coordinates.
The block expands to `build(CableSystem, designs, placements; connections, id,
line_length)`, with one design, one placement and one connection for each cable. The block
below and the call after it build the same system:

```@example data-model
wire = build(CableDesign, "bare_wire", Terminal(:core, core(copper; r = 4.0e-3))) # [m]
pair = @system "pair" line_length = 1000.0 begin
    @at wire (0.0, -1.0) core = 1 # [m]
    @at wire (0.1, -1.0) core = 2 # [m]
end
same = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(0.1, -1.0)];
    connections = [[:core => 1], [:core => 2]], id = "pair", line_length = 1000.0) # [m]
pair.terminals == same.terminals && pair.placements == same.placements
```

A line of the block can also place the copies of one design in a formation, with `@trefoil`
or `@flat`. In a formation, an index is one value for every copy or one value per copy. The
system below contains two circuits of the cable of the section [Builders](@ref), and its
table of terminals gives the conductor index of each:

```@example data-model
circuits = @system "two_circuits" line_length = 1000.0 begin
    @trefoil cable (-0.5, -1.0) spacing = 2r_ex(cable.outer) core = (1, 2, 3) screen = 0 # [m]
    @trefoil cable (0.5, -1.0) spacing = 2r_ex(cable.outer) core = (4, 5, 6) screen = 0 # [m]
end
circuits.terminals
```

## Earth model

An [`EarthModel`](@ref) consists of a semi-infinite air layer above the layers of the earth.
Each layer is an [`EarthLayer`](@ref) with its resistivity, relative permittivity and
relative permeability. The last earth layer is semi-infinite, and each layer above it has a
finite thickness. The function [`homogeneous`](@ref) builds the model of an air layer, with relative permittivity
and permeability equal to 1, above a homogeneous earth. The macro [`@layers`](@ref) builds a
model from the layers of its block, from the top down.

## Interface between air and earth

The earth surface corresponds to the line `y = 0` in the frame of the system. Cables above
this line are located in air, and cables below it in the earth. A cable can touch the
interface but cannot cross it. [`LineParametersProblem`](@ref) throws an `ArgumentError` for a
cable that crosses it. The earth-return formula `:martins2026` and the
finite-element model also reject a cable that touches the interface.
