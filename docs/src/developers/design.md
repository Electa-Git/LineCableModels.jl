# Package design

The design of LineCableModels is described below. Its sections are the modules and their
dependencies, the grammar of the functions, the data model, the engine and the extensions.
The rules by which the code and its documentation are written are given in the
[conventions](conventions.md).

The package computes the series impedance and the shunt admittance of cable systems per unit
length. A problem contains the cables, the earth, the temperature and the frequencies. The
formulation is the selection of the formula of each step, and the backend executes the
computation.

## Axes of a computation

The problem, the formulation and the backend are orthogonal.

- **The problem defines what is computed.** `LineParametersProblem` combines a cable system,
  an earth model, the operating temperature and the frequencies of the scan.
- **The formulation defines how.** It is a methodology: one formula for each step, with the
  controls of the methodology. `CoaxialFormulation` is the methodology of concentric tubes.
  `FEM` is the methodology of a field solve with the constitutive relations.
- **The backend executes the computation.** `LCMBackend` is this package's own
  implementation, in process. `GmshBackend` runs the Gmsh and GetDP processes of the
  extension.

To solve a problem, a backend implements a formulation, a methodology with its own formula
for each step. A formulation is the same object on every backend. The result records that
same object. A backend implements a formulation by a `compute` method. It implements each
formula of the formulation by the methods of its own route. The trait `backend` returns the
default backend of a formulation type and nothing more.

```julia
result = compute(problem, CoaxialFormulation())               # on LCMBackend, the default
result = compute(problem, FEM(); workers = 4)                  # on GmshBackend, after `using Gmsh, GetDP_jll`
result = compute(LineCableModels.LCMBackend(), problem, CoaxialFormulation(); trace = true)
```

Before it runs, a backend throws an error for a formulation that it does not compute and for an
option that it does not declare. Its result contains only a computation that took place.

A control is an option of a formula, of a formulation or of a backend. A formula's numerical
controls belong to the formula. A methodology's controls belong to the formulation. A
backend's process controls belong to the backend. A control belongs to whoever makes the
approximation it controls.

The options of a backend are those of the formulation that it computes. The controls of the
loop of the modes are options of each backend on a formulation with modes, with the defaults
of that backend. On a formulation without modes they are unknown keys, and the backend
throws an error for them.

## Modules and ownership

The package is eight modules in one load order, and nine extensions.

| Module | Owns |
| --- | --- |
| `Commons` | the grammar: `validate`, `resolve`, `build`, `compute`, `defaults`, `select`, `integrate`, `initialize_buffers`, the abstract types `AbstractFormulation` and `AbstractBackend`, the option records |
| `ParametricInputs` | the inputs of a study with several values, `Grid` and `Gridspace`, the studies with their method of `points`, and `ParametricBuilder`, the function that builds an object at a point |
| `Materials` | `Material{T, K}`, a material of the class `K` with its properties in two records, `Electric` and `Thermal`, and the functions that return a property by its name |
| `Earth` | `EarthLayer`, `EarthModel`, `homogeneous`: the air and the earth as a stack of layers, each with an `Electric`, a `Thermal` and a thickness |
| `BaseGeometry` | the plane geometry of the placement, the segments, arcs and elliptic arcs, the contour and every method on them, and the verb `draw`, which draws each curve of a contour on a canvas |
| `DataModel` | the cross-sections with their contours, the parts of a cable, the cable design, the cable system, the equivalent of a cable in `CableData` and the builders of the surface syntax |
| `Engine` | the problem, the formulations, the backends, the formula families, `Medium`, the air or the equivalent earth at a frequency, the numerical input, the buffers, the loop, the reductions, the spectral tools, the result, the results of a study with the influence of its inputs, and the line models |
| `ATPDraw` | the files of a result and of a problem for the program ATPDraw |
| `LineCableModelsGmshExt` | the finite-element backend, with its model, geometry, meshes, run and result |
| `LineCableModelsMeasurementsExt` | the propagation of input uncertainty, and the points and the correlations of `LinearError`: methods only |
| `LineCableModelsForwardDiffExt` | the derivatives with respect to the inputs: methods only |
| `LineCableModelsIntervalArithmeticExt` | the enclosures of the Bessel functions on an interval argument: methods only |
| `LineCableModelsArblibExt` | the Bessel functions on a `BigFloat` argument: methods only |
| `LineCableModelsMakieExt` | the drawing of contours, shapes, designs and systems with Makie: methods only |
| `LineCableModelsHarmonicPowerModelsExt` | the branches of a harmonic study in HarmonicPowerModels, each with the π circuit of its route |
| `LineCableModelsPowerDynamicsExt` | the line of a π circuit in PowerDynamics: methods only |
| `LineCableModelsPowerImpedanceExt` | the line of a PowerImpedance network, computed at each frequency of the network |

The formula families are the ten child modules of `Engine`: `InternalImpedance`,
`InsulationImpedance`, `InsulationAdmittance`, `SemiconAdmittance`, `EarthReturn`, `Shunt`,
`Resistivity`, `EarthProperties`, `EquivalentEarth` and `Modes`.

The root module `LineCableModels` defines no public name. It includes the modules and imports
their names, and it exports or declares public the names that users see. Its file `map.jl`
contains the methods of `map`, `==`, `isequal` and `hash` for the types of all modules. A
module references the modules before it, its ancestors and its descendants. Each concept has
one owner, one name and one implementation, and each name has one meaning.

The test run checks the imports of each module with ExplicitImports.

## Grammar

`Commons` defines the verbs that the other modules extend with methods.

| Function | Meaning |
| --- | --- |
| `validate(subject, context...)` | reject an invalid input before its consumer uses it, and return `subject` unchanged |
| `resolve(at, x)` | place a curve, a cross-section, a part or the data of a cable at a `Placement` in the frame around it |
| `build(T, declarations...)` | construct one completed object of `T` from its declarations |
| `compute(problem, formulation; kw...)` | run one computation of a problem by a formulation on the backend that runs it |
| `defaults(owner)`, `defaults(B, F)` | the declared option keys and default values of a formula or a formulation, or of the backend `B` for the formulation type `F` |
| `select(default, value)` | convert an option to its declared type, or lift a formula selection into its slot |
| `integrate(integral, method, section, buffers)` | evaluate an integral by the method of a tag |
| `initialize_buffers(owner, data..., buffers)` | prepare once, before a loop of evaluations, what each evaluation reads |

The grammar belongs to `Commons` however many modules extend it. `Commons` also defines
`nominal`, the value of a number without its uncertainty or its derivatives, and `tolerance`,
the absolute tolerance of a comparison at the scale of the compared quantity, such as the length
within which two parts of a cable touch.

The options are stored in records of two types. `FormulationOptions{O, NT}` is the record of a
formula or a formulation `O`. `ComputationOptions{B, NT}` is the record of a backend `B`. The
record of a formula or a formulation is built once, at its construction, from `defaults(O)` and
the keywords given. That of a backend is built once for each call of `compute`, from
`defaults(B, F)`. An unknown key throws. `select` converts each value to the type of its
default, and a value outside the range declared for its option throws.

An option whose default is none, `()`, stores a number as a `ComplexF64`. The option `Γ` is
none, a number or the earth layer of a medium. Apart from such an option, the type of a record
does not depend on which keys the caller passed, so one computation compiles one
specialization.

## Data model

The data model has three layers. A cable is declared as a tree of parts, and each region of
the tree has its cross-section when it is made. The design describes that tree by its
regions and its terminals. The equivalents used by the formulations are computed from the
design. A physically valid design is never rejected for a missing formula. A formula
that cannot treat an input throws when it is called.

### Cross-sections

A cross-section is one type with its exact outline, `Contour`, its placement by `resolve`, and
its `boundary`. Its `area`, `centroid`, `perimeter`, `support`, `distance` and `far` are those
of its contour. The centroid of a `Circular`, a `Tubular`, a `Rectangular` or an `Elliptic` is
its center. `r_in` and `r_ex` exist on `Circular`, `Tubular` and `SectorShaped` only. The
functions `⊆` and `isdisjoint` compare two cross-sections, and `istangent` compares a
cross-section with a circle. The primitives are `Circular`, `Tubular`, `Rectangular`,
`SectorShaped`, `Elliptic`, `Polygonal`, `ArcPolygon` and `PackedShape`. An `ArcPolygon` is the
region inside a closed path of segments and of circular or elliptic arcs. A `PackedShape` is
the cross-section of a pressed wire: its pressed outline and `primary`, the wire before it was
pressed, at the centroid of the outline. The reduction of a conductor and the mesh of a pressed
wire read `primary`. `offset(inner, t)` returns the layer of thickness `t` around the outline
of `inner`. The layer is a `Tubular` around a circle or an annulus and a `PerforatedShape`
around another outline. `PerforatedShape` is the cross-section of a fill, a container without
the outlines of its contents, or of such a layer. `repeat(shape, pattern)` returns the copies
of a cross-section at the places of a pattern, and `repeat` bends a rectangle on a circle into
the `SectorShaped` of its area. A geometric operation is a function that takes cross-sections
and returns cross-sections. No type represents an operation. A new kind of cross-section is one
type and its methods. The structure above it does not change.

### Declaration

A cable is a tree of parts, and each kind of node has one meaning.

| Node | Meaning |
| --- | --- |
| `Solid(tag, shape, material, helices)` | one solid piece, a region: one material in one cross-section, named by its tag, with the helices of its path, each as `circle => lay`: the circle on which it winds, in the frame of the cross-section, and its lay there |
| `Group(parts...)` | parts around one another, from the inside out. A design is one, and so is each cable inside an enclosure |
| `Stranded(tag, container, material, parts)` | parts side by side that act as one, in a fill region, whose cross-section is the container without the outlines of the parts: the wires of one conductor or the inclusions of one dielectric layer. One material stands for them, and none of them contains a terminal |
| `Enclosure(tag, container, material, parts)` | cables side by side, each on its own, in a fill region of the same form: the cores inside a common covering, the cables of a pipe or of a duct. Each keeps its conductors and its layers |
| `Terminal(name, part)` | every conductive region of `part` belongs to the terminal `name` |

The geometry of a part exists when the part is made. Each function below takes
cross-sections or parts and returns cross-sections or parts, and its operands exist when it
is called.

| Function | Meaning |
| --- | --- |
| `offset(inner, t)` | the cross-section of the layer of thickness `t` around a cross-section or a part |
| `repeat(x, pattern)` | the copies of a cross-section or of a part at the places of a pattern, such as `CircularPattern`, as a vector: methods of `Base.repeat` |
| `helical(x, lay, r; dir, axis)` | `x` on a helix of a `LayRatio`, a `Pitch` or a `LayAngle` at the radius `r` of its course about `axis`, the origin of its frame by default: each region lists the circle and the lay of the helix after its own |
| `resolve(at, x)` | `x` at the `Placement` `at` in the frame around it: the cross-sections and the circles of the helices are moved. Each copy that `repeat` returns is one |
| `pack(layout, container, wires)` | the round wires of a strand inside a container, moved as round wires or pressed by a `PowerDiagram` |
| `Stranded(tag, container, material, layout, wires)` | the wires that `pack` places in the container, in its filler |

The material's class determines whether a region conducts. A conductive region lies in a
terminal. A region of an insulator or a semicon belongs to no terminal. A terminal name
is an identification and nothing else, and contains no colon. The circuit role of a terminal is set by the
connections of the system.

### Description

`build(CableDesign, id, parts...)` makes a `CableDesign` from the parts, which are one group.
The design stores its name and this tree. The functions `regions`, `terminals` and `boundary`
compute from it the regions from the inside out, the `Terminal` nodes and the outline.

The tree has one form for each cable. A group inside a group is merged into it. A
terminal contains its conductor alone: its conductive parts that follow one another.
`Terminal` throws for a part without a conductive region, for a terminal inside another and
for a group with a dielectric layer, which lies beside the terminal in the group of the
cable. `Stranded` throws for a part that contains a terminal or an enclosure. The type of a
part determines how `CableData` reduces it: each part of a group is a tube, a stranded part is
one region of its equivalent material, an enclosure keeps its cables, and a terminal is one
conductor.

The fills and the cables inside an enclosure are nodes of the tree. A region stores each helix
as declared, by its circle and its lay. `overlength(region)` and the turns per unit length are
computed from them. The circle of a helix lies in the frame of the region and is moved with it,
so a conductor that is moved, repeated, laid or named in any order has the same turns and the
same linkage. `pack` scales the circle with the strand, and the declared lay holds on the new
circle.

The design's number type `T` is the promotion of the number types of its cross-sections and
its materials. An uncertain material promotes `T` to its number type. `build` checks the
design once, when it makes it. The regions cover the outline without gaps or overlaps. Every
conductive region belongs to a terminal. `Stranded` and `Enclosure` check that every region of their parts lies
inside the container.

### Equivalence

`CableData(design)` reduces a design to its equivalent for the coaxial formulations, in one
walk of the tree. The design is the parts and their geometry. The data are a
cable again: its regions, its concentric tubes from the inside out, and its members, the
cables inside its first tube. A member is a `CableData`, so that a computation on a cable is
one method that calls itself on the members. `magnetic` returns the same data for the magnetic
field, which passes a member without metal in a filler of its own permeability.

Each terminal is reduced to one region of one material and one tube. A conductor that is not
round is represented by Ametani's cylinder. Each dielectric layer is one tube, and the filler
around the members is the first tube of the cable. The conductors of a cable are the rows of its
matrices, those of its members first, in their order.

A course of laid wires is reduced to a tube whose material has the direct-current
resistance and the geometric mean radius of the wires. The overlength of the helix is
included in the resistivity. The tube keeps the `helices` of its current, the turns of each
course on its circle. `solenoid_correction` computes from them the linkage of the axial fields
of each two conductors, which `impedance!` adds to the matrix inside the cables.

`CableData(system)` places the data of each design, computed once for a design placed several
times, and its cables are the members of data without a tube. The earth-return formulas do not depend on the lay correction.

### System

`build(CableSystem, designs, placements; connections, id)` places cables in one
cross-section. `connections` is one vector of pairs per cable, from each terminal name to its
index `k ≥ 1`. Conductors with one index are connected along the whole line, as a bundle. What is
connected at the ends and at the joints belongs to the [line model](#Line-models), and so does the
length. Every terminal name must appear once. `build` throws for overlapping cables,
and the system stores the declared placements. A cable may touch the interface between air and
earth and may never cross it. A computation with `:martins2026` throws for a cable that touches
it. In the finite-element model, a film of the medium lies between that cable and the
interface.

### Surface syntax

`@design`, `@terminal`, `@at` and `@duct` and the builders `core`, `solid`, `shell`, `filler`,
`insulation`, `screen`, `sheath`, `bedding`, `jacket`, `stranded`, `rope`, `wires`, `tape`,
`cores` and `duct` return the parts above. In a block of `@design` or `@terminal`, `below` in
each line after the first is the part of the line before it, the part on which its layer lies.
`trefoil` and `flat` return the placements of the cables of a system. `@system` lowers to its
`build`, and its lines place the cables with `@at`, `@trefoil` and `@flat`.

```julia
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
wire = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3)
    end
    insulation(below, polyethylene; t = 1.0e-3)
end
```

## Engine

### Formula families

A formula is one object per family: `Family.Formula{ID, O}`. The identifier `ID` is a
`Symbol` in the type. The options `O` are a `FormulationOptions{Formula{ID}}` record. The
family module is the namespace: `EarthReturn.Formula{:martins2026}` and
`InternalImpedance.Formula{:schelkunoff1934}` are types of two different modules. Each
family exports `Formula` and `FORMULAS`, the tuple of its identifiers. The
unknown-identifier error prints that tuple.

A new formula is its identifier in `FORMULAS`, a `defaults` method for its options and its
physics methods. An earth-return formula also declares, by methods of `validate`, the
quantities that it computes and the pairs of layers that it treats. A relation of `FEM` also
has its native file. `:default` is never an identifier: it is the one router symbol, which
`select` resolves at construction to the slot's default formula.

The physics of a formula is its callable. Each mathematical expression is a method of the
formula's own type. The expression is selected by a literal tag when the formula has more
than one. A
component of one expression is a field of the record it returns.

Each formula has a file of its own in the folder of its family. The equations of a formula
are given in one docstring, that of `Formula(::Val{:id})` at the top of its file, in the
form given in the [conventions](conventions.md).

The programmatic methods of a formula are `defaults` on its type, and `domain`, `validate`,
`initialize_buffers` and `evaluate!` on the formula. `evaluate!` writes the formula's constants
at a sample into its block of the buffers. It does nothing by default. The block is the field
of the buffers named by the formula's identifier, such as `buffers.martins2026`. An
earth-return formula with a term of its own in the modal equation, `:martins2026`, also defines
`modal!`, which writes that term. The matrices of a computation are assembled by `impedance!`
and `potential!`. Their methods on the formulas of the interior write `Zin` and `Pin`, and
their methods on the formulation write `Zg` and `Pg` from the terms that the earth-return
formulas return for each pair.

`domain` returns, by key, the closed interval of each quantity inside the formula's range of
validity. The fallback `(;)` in `Engine` is the domain of a formula that does not declare
bounds, and no computation warns for that formula.

The callables of a formula, with their arguments and returns, are listed in the section
"Callables" of its docstring. The formulas of each family are indexed on the
[theory pages](../theory/contents.md).

### Formulation

`CoaxialFormulation` is a struct of eleven typed slots and the tuple of its distinct formulas.
A slot accepts `:id`, `:id => (key = value, ...)`, a `Formula` of its family
or `:default`. The keyword constructor lifts each selection once, by `select`, and declares
the default of each slot there, as `Resistivity.Formula => :linear`. The slot `modes` has no default
formula: it accepts `()` for none, or a formula of `Modes`.

The formulation has no options of its own. A quantity of the computation that a formula depends on
is an option of that formula. The earth formulas that
depend on the longitudinal wavenumber have the option `Γ`. The formulas that compute at harmonic
orders have the option `order`, the number of orders of every circle in a cable. Its default is none,
`()`, and `orders` then returns a number for each circle. An outline that is not a circle has
segments, on which the option has no effect.

```julia
CoaxialFormulation(; internal_impedance = :default, insulation_impedance = :default,
    insulation_admittance = :default, semicon_admittance = :default,
    earth_impedance = :default, earth_admittance = :default, shunt = :default,
    resistivity = :default, earth_properties = :default, equivalent_earth = :default,
    modes = ())
```

Both earth slots are typed by one family, `EarthReturn`. Each contains three
formulas, one under each key:

- `air`: both conductors lie above the interface.
- `earth`: both conductors lie below the interface.
- `mixed`: one conductor lies above the interface and the other below it.

One selection is used under the three keys. With a selection by key,
`earth_impedance = (air = :martins2026,)`, the keys that it names have the formulas given,
and the other keys have the slot's default. A formula declares the pairs it treats. Before
it runs, the computation throws for a formula under a key whose pairs the formula does not
treat.

With `@formulation`, the keywords of a constructor are written as the lines of a block, and
with the tags `@air`, `@earth` and `@mixed`, a selection by key. They lower to the
constructor. The constructor throws for a line of a slot or an option that the formulation
lacks.

A formula of the family computes the impedance, the potential coefficients, or both, by the
methods it defines. A formula in a slot whose quantity it does not compute is refused at
construction. Formulas of one identifier among the six places must be equal, because a
formula that computes both quantities is one computation. The constructor stores each
distinct formula once in the field `formulas`, so `evaluate!` runs once per formula at each
sample. A formula that depends on the longitudinal wavenumber has the option `Γ`, the
prescribed one. The constructor throws for two earth formulas whose options `Γ` differ,
because a computation has one point.

The slot `earth_properties` contains a relation of `EarthProperties`, and the slot
`equivalent_earth` a model of `EquivalentEarth`. The relation takes the electrical properties
of a layer and returns those at a frequency. The described layers below the air, with their
thermal properties and thicknesses as declared, are then reduced by the model to the one medium
used by the earth-return formulas. The model applied to the earth model, the relation and a
frequency returns the air, as declared, and the equivalent earth. Each is a `Medium`, with its resistivity, relative permittivity, relative
permeability, admittivity, impedivity and `γ² = ẑ ŷ` at that frequency. Every step of both
backends takes the two media from that call, the halved steps of the loop of the modes
included. The constructor refuses a formula of the other family in either slot, because the
type parameter of each slot is bounded by the `Formula` of its family.

`FEM` is the formulation of the field solve. It has the five slots used by the field solve,
`insulation_admittance`, `semicon_admittance`, `resistivity`, `earth_properties` and
`equivalent_earth`, and the slot `modes`, with the tuple of those formulas. Its option is
`Γ`, the longitudinal wavenumber prescribed to the field solve: `()` for
none, a number or a medium, as the option `Γ` of an earth formula. Before it runs, the
computation validates the problem against each formula, as on the coaxial path. Every
control of the field solve belongs to the Gmsh backend.

### Parametric studies

A number of the data model or of the problem is a number in every constructor. No constructor
takes a range or a list of values for it. A study builds the ordinary problem at each point and
calls the ordinary `compute` on it.

`@parametric` and `@formulation` pass their code to `parametric` of `ParametricInputs`. Code without
an input is evaluated as it is written. In code with an input, each declaration by `in` is replaced
by the value of that input at a point `p`, a named tuple:

```julia
problem = @parametric begin
    rho = 100.0 in limits(10, 1000)
    LineParametersProblem(system, homogeneous(electric = (; rho)); frequencies)
end
# is lowered to
problem = ParametricBuilder(Gridspace(Grid((:rho,), 100.0, limits(10, 1000)))) do p
    rho = p.rho
    LineParametersProblem(system, homogeneous(electric = (; rho)); frequencies)
end
```

A `Grid` is one axis of the study, with the names of the inputs that vary along it. The declaration
`(rho, eps_r) in list` is one `Grid` with two names, and gives one point per pair of the list.

`name in list` is read as an input on a line of the block, after a semicolon, and among the arguments
of a function or a macro whose module is `LineCableModels` or one of its submodules. The functions
and the macros of Julia and of the user keep their tests of membership.

`points(problem.inputs, study)` returns the array of the points, and `compute` maps
`problem.build` and the ordinary `compute` over it, with the formulations of a `ParametricBuilder`
from `@formulation`. An option of the computation given as a function is evaluated at each point. A new study is a type of `AbstractStudy` with a method of `points`, and
`compute` takes it as it is.

With `MonteCarlo`, `compute` takes the points of one draw at a time. It builds their problems first, and
computes them when all are built. The draw is rejected when one of them throws an `OverlapError`, which
`repeat` throws for wires, strands and strips that do not fit on a `CircularPattern`. Every other error stops the
study.

`compute` returns a `ParametricResults` for every `ParametricBuilder`, also for one result, because
`sobol` and `cor` take the study, the inputs and their limits from it. `cor` has a method for the
draws of `MonteCarlo` and one for `LinearError`. The second is in the Measurements extension, because it
evaluates the derivatives that Measurements keeps with each result. `draws` returns vectors, and the
statistics of a vector are those of Statistics or of another package.

### Backends and dispatch

The backends are singletons of `AbstractBackend`. For one problem, `compute` has three methods in
`Engine`.

```julia
compute(problem, formulation; kw...)                       # the default backend of the formulation type
compute(backend, problem, formulation; kw...)              # a chosen backend, the options built once
compute(::LCMBackend, problem, ::CoaxialFormulation, options)  # the computation in process
```

The options of a computation are declared by `defaults(B, F)`, for the backend and the
formulation type. For a formulation with modes, the controls of the loop of the modes are
added. For a
formulation that the backend does not compute, the fallback of `defaults(B, F)` in `Commons`
throws.

`LCMBackend` computes a `CoaxialFormulation` in process. Without the Gmsh extension, a
computation on `GmshBackend` throws: `defaults(::Type{<:GmshBackend}, ::Type{<:FEM})` throws in
`Engine`. The Gmsh extension defines `defaults(::Type{GmshBackend}, ::Type{<:FEM})`, more
specific than the refusal, and the `compute` method of `GmshBackend` for `FEM`, each with a
second method for `FEM` with modes. Loading Gmsh and `GetDP_jll` replaces the error by a
computation without overwriting a method. A later backend is a singleton, a `defaults` method,
a `compute` method and its refusals. The formulation types are unchanged.

### One computation

The scalar `compute` of `LCMBackend` depends on nothing above it. A caller above it, such as
a parametric study, calls it per point, never the reverse. Its steps are fixed.

1. `validate(problem, formulation)`: `validate(problem, formula)` for each formula.
2. `CableData(problem.system)` gives the data of every cable, and `magnetic(data)` those for the
   magnetic field. The circles of the cables and of their outermost metals, with the earth layer
   at the center of each, follow from them, as the earth formulas take them.
3. `validate(cables, formulation)`: the formula of each earth place against the pairs of layers
   of the cables.
4. `validate(presented, formulation)`: one warning for each quantity of the problem and the
   input outside the `domain` of a formula.
5. `initialize_buffers(formulation, problem, input)`: every array once, before the loop, and
   the `BundleReduction` of the connections of the system. The
   `SurfaceCurrent` and the `BoundaryCharge` of each cable are built here, with their numbers of orders and
   their warnings.
6. `validate(media, formulation.equivalent_earth, problem.frequencies)`, with the media of
   every frequency: one warning if the equivalent earth has nonpositive resistivity at any
   frequency.
7. `Computation(problem, input, formulation, buffers, options)`: the state of the computation,
   with the destinations of its record. With modes, it also holds the tracking of the modes,
   the flags of the frequencies where they form the pair, and the arrays of the search of a
   root in its buffers.
8. `solve!(state)`: `step!(state)` at each frequency in order, then `LineParameters` from the
   filled arrays, validated once, or with modes a `PropagationParameters`.

`compute` of `LCMBackend` is `solve!(init(problem, formulation, options))`, and `init` runs
the steps 1 to 7. The functions `init`, `solve!` and `step!` are those of CommonSolve.jl.

At each frequency the step of a formulation without modes builds the sample of the prescribed
wave, a named tuple of the frequency, the air and the equivalent earth of the frequency, the longitudinal
wavenumber of the option `Γ` of the earth formulas, and no transverse wavenumber. It calls the
state at that sample, `state(Z, Y, sample)`, on the matrices of the frequency. That call runs
these steps in order.

1. When the frequency of the sample is not that of the state, `stepfrequency!(state, f,
   media)`, which sets the frequency and the media of the state.
2. In the same call, the series matrix inside the cables, by the loop recursion of the
   surface impedances. `assemble!` walks the tubes of each cable and computes the
   admittivity and the impedivity of a tube where a formula takes them.
3. In the same call, the potential matrix inside the cables, by the same walk with the shunt
   formula.
4. The transverse wavenumber of each medium, the principal root of `γ² − Γ²`, when the sample
   has none.
5. `evaluate!` of the formulation at the sample, then `impedance!` and `potential!`, which fill
   `Zg` and `Pg` pair by pair.
6. The conductor matrices `Z` and `P`. To the entry of two conductors in `Zin`, that of their
   outermost metals in `Zg` is added, and to the entry in `Pin`, that of their cables in `Pg`.
7. The bundle reduction.
8. `Y = s P⁻¹` from the reduced potential matrix.

After `init`, a computation of the coaxial formulation in `Float64` allocates in two places:
the record that `solve!` returns, and the tracking of the modes at each frequency. The loop
of the steps of each formula without modes, `stepfrequency!`, `atsheet`, `state(Z, Y, sample)`
and both methods of `modal!` write into the arrays that `init` allocated, and a test measures
zero bytes for each. Each LU
decomposition writes its row interchanges into the pivots of the buffers. `solve!` of every path, with modes or
without, is free of runtime dispatch, which `JET.@test_opt` tests.

### Loop of the modes

With a formula in the slot `modes`, the line is computed in its modes. A mode is a root
``\Gamma^2`` of the modal equation
``\det(\mathbf Z(\Gamma_x) - \Gamma^2 \mathbf Y(\Gamma_x)^{-1}) = 0``, with its current
vector. The loop runs over the frequencies in order, one `step!` for each with its halvings,
and `predictor` returns each mode at the next frequency from its accepted points.

- Under a prescribed ``\Gamma_x``, by the earth formulas of the coaxial formulation or by the
  option `Γ` of `FEM`, the modes of a frequency are the eigenpairs of ``\mathbf Y \mathbf Z``
  at that ``\Gamma_x``. The formula of the slot puts them in the order of those of the frequency
  before, and `Z` and `Y` are the matrices at that ``\Gamma_x``.
- Where none is prescribed, the root of each mode is a zero of the modal matrix of the
  formulation, which `modal!` writes. `root!` seeks it from the predictor of the mode by the
  secant method on the coaxial formulation. On `FEM` it uses the Newton method, because each
  run also returns the derivative in ``\Gamma^2``. The formula of the slot is `:fan2009`,
  the one that tracks the vectors.

Where no ``\Gamma_x`` is prescribed, each mode is continued on its own. A search ends at a root
where its last relative step and the residual of the modal equation, relative to its terms, are
at most `rtol`. It uses at most `max_evals` evaluations of the modal matrix. The root is
accepted where it and its vector lie within `step_rtol` of the predicted ones, and where its
vector is independent of those of the other modes on the same root. Otherwise the step of the
mode is halved, at most `max_halvings` times. At the frequencies where the accepted modes form
the line, `phase!` returns ``\mathbf Z`` and ``\mathbf Y`` from the roots, the vectors and
their residues, and `nothing` at a frequency where they do not.

The controls are options of the backend, with the defaults of each: `max_evals` 40 on both,
`rtol` ``10^{-10}`` in process and ``10^{-5}`` under Gmsh, `step_rtol` 0.25 on both,
and `max_halvings` 12 in process and 4 under Gmsh. Unlike the loop of a
formulation without modes, the loop of the modes allocates at each frequency. Its stops, each
eigendecomposition and its matching, each search and the test of acceptance build their
arrays.

### Buffers and tool levels

`initialize_buffers` is the one action that builds buffers. It builds the base keys and
folds over `formulation.formulas`, so that the arrays of each formula are added. A base key
is a value computed once and read again, or a value passed from one step to the next. A
value made and used inside one step is inline. One formula's scratch is never a base key.

A name is defined at the level whose every member uses it, and nowhere higher. The engine
defines two spectral tools. `SommerfeldIntegral` is an integral of one fixed expression in λ
with the coefficients of a formula, and its constructor builds the complex path from them.
`integrate` evaluates it by a method selected with a `Val` tag. It places the points where the
quadrature subdivides, maps the path and applies its Jacobian. Every spectral earth-return
formula uses them.

The engine also defines `i0m1`, the difference ``I_0(z) - 1`` without cancellation. `integrate`
and the family `EarthReturn` use it.

A family defines what every formula of the family declares. `EarthReturn` defines, for each
of its formulas, `Λ`, the mean of the direct and image fields, and a formula can override
it. Everything else is the formula's, in the bodies of its physics methods. The pair terms
of `:martins2026` are written in its method of `evaluate!` at a sample.

### Result

`LineParameters{T, F, N}` stores `Z` and `Y` as arrays indexed by row, column and frequency.
It also stores the frequencies, the label of each conductor, the formulation and the trace.
Every conductor of the system has a row, and a bundle is one conductor. The trace `N` has one
type on every backend: the conductor matrices `Z` and `P` before the bundle reduction, and the
stage matrices `Zin`, `Pin`, `Zg` and `Pg`, per frequency. `GmshBackend` stores `Z` and `P` alone. An array that the computation
did not store is empty, never `nothing`.

A formulation with modes returns a `PropagationParameters`. It contains the `LineParameters`
at the frequencies where the modes form the line, with an empty trace, and the frequencies
of the problem. Its roots are the modes, with ``\Gamma`` by mode and frequency and the
current vectors `Ti`. An entry is NaN where its search did not find a root. It also contains
the characteristic admittance `Yc` at the frequencies of its `parameters`. Its own trace contains the steps of the
loop by mode and frequency, under the option `trace`. `alpha`, `beta` and `velocity` return
the attenuation, the phase constant and the velocity of the modes.

### Line models

The child module `LineModels` derives the models of a line between its two ends. A `LineParameters`
contains what is the same at each cross-section of a line. The length, the connections at the joints
and the conditions at the ends belong to the line model.

A route is a vector of `Section`, and each section contains a `LineParameters`, a length and one node
per conductor at each of its two ends. Conductors with the same node at a joint are connected, and the
node 0 is the earth. `bothends`, `singlepoint`, `crossbonded` and `transposed` return routes. Each has
a method for a line with its lengths and one for a route, by which the connections of two terminals are
combined.

A model is one type. `PiModel{K, T, R}` is the π circuit, with the aliases `ExactPi` and `NominalPi` for
the two kinds `K`. The kind is in the type, and the type of the model is inferred from the types of
the arguments. `circuit` has the equations of each kind for one section, and `cascade` connects the
sections. The current into an end for equal voltages at the two ends is computed beside the nodal
admittances, because their difference loses the conductance of the insulation on a short line. The
circuit of equal sections is computed once per frequency.

The model stores its admittances, because the inverse of its series impedance loses the modes of low
attenuation on a long line. The series admittance is stored for each end. Between conductors the two are
transposes of each other, and between sequences they are not. `impedance`, `resistance` and `reactance`
compute the series elements when they are called, and `admittance`, `conductance` and `susceptance`
return the shunt elements. Each returns the matrices of the `first` and of the `last` end.

`fortescue` transforms a `PiModel` to the symmetrical components of its circuits. It is a change of
coordinates of the rows, and the result is a `PiModel` with full matrices. The parameter `R` is
`:conductors` before it and `:sequences` after it, because the matrices do not show which of the two
they are. A second transformation has no method.

### Numbers

The type of a `Measurement` input is preserved through the data model and the engine. So is
`BigFloat`, with the Bessel functions of `LineCableModelsArblibExt`. A formula takes a
mathematical constant in the number type `T` of the problem, as `2T(π)`, `sqrt(T(3))` or
`2 // 3`, because Julia rounds `2π`, `sqrt(3)` and `2 / 3` to `Float64`. `ε₀` and `μ₀` have their
`Float64` values in every number type. A decision on the geometry, such as whether two parts
touch, is made within `tolerance`, which has its `Float64` value in every number type. The modes
of a formulation are computed in `Float64` alone, because `EigenWs` of FastLapackInterface has
methods for the types of LAPACK only. `fortescue` and the line models have no eigenvalue
computation and are computed in every number type.

## ATPDraw

The module `ATPDraw` writes files for the program of that name and computes no matrix. Its function `write` has a
method for a `LineParameters` and one for a `LineParametersProblem` with its formulation. It is a function
of the module and not a method of `Base.write`, because the same result has another format in another program.

The second method reads the tubes of `CableData`, from which the coaxial formulation also computes, and the relations
of the formulation. A conductor of the file is one record with the names of the attributes in the format,
and `element` prints any such record. `insulation` reduces the layers between two conductors to one, and `axial`
gives the term of the helical conductors in its permeability.

## Extensions

Some packages accept only subtypes of an abstract type of their own. The extension for such a package
defines one private subtype, named as the [conventions](conventions.md#Symbols-and-identifiers) say:

| Extension | Abstract type | Subtype |
|---|---|---|
| `LineCableModelsHarmonicPowerModelsExt` | `AbstractLineModel` | `LineModel` |
| `LineCableModelsPowerImpedanceExt` | `Transmission_line` | `TransmissionLine` |

For a package that takes numbers or functions, such as PowerDynamics, the extension defines no type.

### Finite-element backend

`using Gmsh, GetDP_jll` loads `LineCableModelsGmshExt`. Its triggers are Gmsh, `GetDP_jll`,
`OpenBLAS32_jll` and `OpenBLAS_jll`, and both OpenBLAS packages are loaded automatically.
The methods of the extension read the engine's problem, the relations of `FEM` and the
bundle reduction that `initialize_buffers` returns. From the data model they read the regions,
their cross-sections and the curves of their outlines. It defines the methods of `defaults`
and `compute` of `GmshBackend` for `FEM` and for `FEM` with modes, the constructor of
`Computation` and the `solve!` of `FEM`, and the methods of `stepfrequency!` and `modal!`,
and the call of the state at a sample, for `FEM` that the loop of the modes calls.

Its files follow the steps of the computation. In `options.jl`, the table of native controls is
defined, each with its default and its range. In `model.jl`, the field model of a problem is
built: the material groups and the medium of each cable. In `geometry.jl`, the Gmsh geometry is
built through `draw`, and `physical.geo` is written. In `mesh.jl`, the native processes are
run, `options.workers` at once, and `meshreport` measures a mesh that a run kept. In
`getdp.jl`, the model data are written and the run directory of a computation is prepared. The
samples of the computation are run there: each sample is one mesh by Gmsh and one solve by
GetDP, whose primitive matrices are then read. In `result.jl`, the run directory of a problem
is named, and the state called on a batch of samples meshes, solves and reduces them.
`modal.jl` contains the `compute` of `FEM` with modes and the methods of the loop of the modes.
The result is built by `solve!`.

The native sources under `getdp/` are the library of the field problem: eleven GetDP files
and three Gmsh files. The folder `getdp/constitutive/` contains one file for each
constitutive relation of a material, named as the formula of the package. A run copies the
library as it is, and the library defines each native expression and relation once. Only the
model data are written from Julia: the numbers and lists of the model and the name of the
relation of each material group in `model_data.pro`, and the lists of entities of the
geometry in `physical.geo`. The native file `geometry.geo` declares the physical groups from
these lists. The numbers of each sample, the frequency, the wavenumbers and the equivalent
earth, are evaluated in Julia and passed on the command line of its process.

Before it runs, the backend throws an error for:

- A conductive region whose conductivity at the reference temperature is not finite and
  positive.
- A sample whose earth conductivity is negative or not finite.
- A platform without a build of GetDP, or a path of its executable of 256 bytes or more.

The files of a run are written under `.linecablemodels/fem/` of the working directory. They are
removed at the end of the run, unless the run throws or `keep_run_directory` is set. The result
is a `LineParameters{Float64, <:FEM}`, or with modes a `PropagationParameters` that contains
one. For any number type of the problem, the backend computes the nominal problem in `Float64`
and returns no uncertainty.

The extension is the owner of the native data. The string comparisons that decode Gmsh's and
GetDP's outputs are in it and nowhere else.

### Uncertainty propagation

`using Measurements` loads `LineCableModelsMeasurementsExt`. The extension is methods only. It
defines `nominal` on a `Measurement`, `points` of the study `LinearError` and four methods of the
SpecialFunctions Bessel functions on an uncertain complex argument, with their derivative
identities. It defines no name of its
own. Everything else is the parametric `T` of the package. The number of an option is
deterministic: a `Measurement` given as one throws a `MethodError`. The option `Γ` also takes
the `EarthLayer` of a medium, and the uncertainty of its properties is propagated. The tests
check the nominal parts against the deterministic engine and the sensitivities against finite
differences.

### Derivatives

`using ForwardDiff` loads `LineCableModelsForwardDiffExt`. The extension is methods only. It
defines `nominal` on a `Dual` and four methods of the SpecialFunctions Bessel functions on a
complex dual argument, with the derivative identities of the Measurements extension. It
defines no name of its own. For a real dual argument, ForwardDiff's own rules apply. The
tests check the partial derivatives of the Bessel functions and of the line parameters
against central differences.

### Rigorous enclosures

`using IntervalArithmetic, Arblib` loads `LineCableModelsIntervalArithmeticExt`. The extension
is methods only. It defines `nominal` on an `Interval`, its midpoint, and five methods of the
SpecialFunctions Bessel functions on an interval argument. Each method converts to and from
Arb with the conversions of IntervalArithmetic. It defines no name of its own. The tests
check each enclosure against the definition in Arb at 256 bits.

### Extended precision

`using Arblib` loads `LineCableModelsArblibExt`. The extension defines four methods of the
SpecialFunctions Bessel functions on a `Complex{BigFloat}` argument, evaluated in Arb, and no
public name. The tests check the relations between the four functions at 128 and at 512 bits,
and the line parameters against those of the `Float64` problem.

### Harmonic studies

`using HarmonicPowerModels` loads `LineCableModelsHarmonicPowerModelsExt`. The extension adds
methods to functions of HarmonicPowerModels. `UncertainLines(branches, formulation, box)` returns
the branches of a case, and `line_parameters` the per-unit π section of one branch at a harmonic
order and in a sequence. The latter is a method on `LineModel`, the subtype of
`AbstractLineModel` for a branch with a route. The branches of one design share a `LineFormulation`, which
contains the line parameters by point and frequency in a `Base.Lockable`, because HarmonicPowerModels
evaluates points on several threads. `RobustSetup` throws for lines computed by `FEM`, because Gmsh
has one session per process.

The tests of the extension are a project of their own, `test/harmonicpowermodels`, with a job in the
CI, because HarmonicPowerModels requires a later version of Julia than this package.

### Power-system dynamics

`using PowerDynamics` loads `LineCableModelsPowerDynamicsExt`. The extension adds a method to `PiLine` of
`PowerDynamics.Library` and two to `compile_line`, on a `PiModel` and on a vector of them. The voltage base is a keyword of
both. It is not read from the buses, because PowerDynamics solves the power flow with the models given
as `pf`, which do not receive the `Vbase` of their bus. `compile_line` stores the base in `src₊Vbase` and
`dst₊Vbase` too, from which PowerDynamics computes the voltages in kV and the currents in kA at the ends.

A vector of circuits is a line in sections, as a vector of `Section` is a route. Its states are the
voltages of the shunts and the currents of the RL branches that `branches` fits to the series
impedances. The impedance at the network frequency has a weight of 1000 in the fit, so that the power
flow is that of `PiLine`. The line begins and ends with a series impedance, and not with the capacitance
of a π circuit, because PowerDynamics cannot connect two capacitances of two lines at a bus. The
equations are written out in `sections`. The same line made of `DynamicSeriesRLBranch` and
`DynamicParallelRCShunt` of PowerDynamics takes four times as long to compile.

The tests of the extension are a project of their own, `test/powerdynamics`, with a job in the CI,
because PowerDynamics installs more than 200 packages.

### Impedance-based stability

`using PowerImpedance` loads `LineCableModelsPowerImpedanceExt`. The extension adds one method to `cable` and one
to `overhead_line` of PowerImpedance, both on a system, an earth, a formulation and a route. They return a
`TransmissionLine`, a subtype of `Transmission_line` of that package. The solvers of PowerImpedance call a line by
`eval_abcd(line, s)`, and choose `s` themselves. The method for a `TransmissionLine` computes the line parameters
at that frequency and returns the matrix of the `ExactPi` of their route. PowerImpedance takes the ports
of a line before the first frequency. The constructor calls `route` on line parameters with the labels of
the conductors and zero matrices, and counts the conductors that the route connects at both ends.

The tests of the extension are a project of their own, `test/powerimpedance`, with a job in the CI.

### Plots

Makie and GeometryBasics are the triggers of `LineCableModelsMakieExt`, and both are loaded
with a backend of Makie, such as CairoMakie. The extension is methods only, and it defines
no name of its own. Its methods of `draw` take Makie's plot type `Poly` as the canvas. On
that canvas, `draw` returns the vertices of a curve after its start, and for a contour a
polygon whose interiors are its holes.

`plot` calls the methods of the extension on Makie's `plottype`, `convert_arguments`,
`preferred_axis_attributes` and `to_color`. It draws a contour, an `AbstractShape`, a region, a
design, a `CableData` or a system as filled polygons, each region in the color of its material.
Both axes have equal scale.
