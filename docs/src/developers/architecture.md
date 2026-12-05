# Architecture

This page is the architectural specification of LineCableModels. It states the structure
that the code implements and that every change preserves. The [architectural
tests](architectural-tests.md) check that structure on every test run, and the
[conventions](conventions.md) say how the code and its documentation are written.

The package computes the series impedance and the shunt admittance of cable systems per unit
length. A problem describes the cables, the earth, the temperature and the frequencies. The
formulation selects the formula of each step, and the backend executes the computation.

## Three axes

The problem, the formulation and the backend answer three different questions. They are
orthogonal.

- **The problem says what is computed.** `LineParametersProblem` combines a cable system,
  an earth model, the operating temperature and the frequencies of the scan.
- **The formulation says how.** It is a methodology: one formula for each step, with the
  controls of the methodology. `CoaxialFormulation` is the methodology of concentric tubes.
  `FEM` is the methodology of a field solve with the material laws.
- **The backend says who computes.** `LCMBackend` is this package's own implementation, in
  process. `GmshBackend` runs the Gmsh and GetDP processes of the extension.

To solve a problem, a backend implements a formulation, a methodology with its own formula
for each step. A formulation is the same object on every backend. The result records that
same object. A backend implements a formulation by a `compute` method. It implements each
formula of the formulation by the methods of its own route. The trait `backend` gives the
default backend of a formulation type and nothing more.

```julia
result = compute(problem, CoaxialFormulation())               # on LCMBackend, the default
result = compute(problem, FEM(); workers = 4)                  # on GmshBackend, after `using Gmsh`
result = compute(LCMBackend(), problem, CoaxialFormulation(); trace = true)
```

A backend refuses before it runs what it cannot honor: a formula it has no route for, or an
option it cannot apply. Results never claim a computation that did not take place.

Controls live at three levels. A formula's numerical controls belong to the formula. A
methodology's controls belong to the formulation. A backend's process controls belong to the
backend. A control belongs to whoever makes the approximation it controls.

The options of a backend are those of the formulation that it computes. The controls of the
loop of the modes are options of each backend on a formulation with modes, with the defaults
of that backend. On a formulation without modes they are unknown keys, and the backend
refuses them.

## Modules and ownership

The package is six modules in one load order, and five extensions.

| Module | Owns |
| --- | --- |
| `Commons` | the grammar: `validate`, `resolve`, `build`, `compute`, `defaults`, `select`, the abstract types `AbstractFormulation` and `AbstractBackend`, the option records |
| `Materials` | `Material{T, K}`, the properties of a material with its class `K` as a type parameter |
| `Earth` | `EarthLayer`, `EarthModel`, `homogeneous`: the air and the earth as a stack of layers. `EquivalentEarthLayer` is the medium that a model computes for the layers at a frequency. |
| `BaseGeometry` | the plane geometry of the placement, the segments, arcs and elliptic arcs, the contour and every method on them, and the verb `draw`, which walks a contour to its curves on a target |
| `DataModel` | the cross-sections with their contours, the declared parts, the cable design, the cable system, the blueprint and the builders of the surface syntax |
| `Engine` | the problem, the formulations, the backends, the formula families, the numerical input, the buffers, the loop, the reductions, the spectral tools and the result |
| `LineCableModelsGmshExt` | the finite-element backend, with its model, geometry, meshes, run and result |
| `LineCableModelsMeasurementsExt` | the propagation of input uncertainty: methods only |
| `LineCableModelsForwardDiffExt` | the derivatives with respect to the inputs: methods only |
| `LineCableModelsIntervalArithmeticExt` | the enclosures of the Bessel functions on an interval argument: methods only |
| `LineCableModelsMakieExt` | the drawing of contours, shapes, designs and systems with Makie: methods only |

The formula families are the nine child modules of `Engine`: `InternalImpedance`,
`InsulationImpedance`, `InsulationAdmittance`, `SemiconAdmittance`, `EarthReturn`, `Shunt`,
`Resistivity`, `EarthProperties` and `Modes`.

The root module `LineCableModels` defines nothing. It includes the modules and imports
their names, and it exports or declares public the names that users see. A module references
the modules before it, its ancestors and its descendants. Each concept has one owner, one
name and one implementation, and each name has one meaning.

The [architectural tests](architectural-tests.md) `root module`, `direction`, `ownership`,
`placement`, `explicit imports` and `names` state what this structure asks of the code.

## Grammar

`Commons` defines the verbs that the other modules extend with methods.

| Function | Meaning |
| --- | --- |
| `validate(subject, context...)` | reject an invalid input before its consumer uses it, and return `subject` unchanged |
| `resolve(context, declaration)` | give a declared part or layer its geometry in its context, place a cross-section in a frame, or list the rows of a resolved part |
| `build(Target, declarations...)` | construct one completed object of `Target` from its declarations |
| `compute(problem, formulation; kw...)` | run one computation of a problem by a formulation on the backend that runs it |
| `defaults(owner)` | the declared option keys and default values of a formula, a formulation or a backend |
| `select(default, value)` | convert an option to its declared type, or lift a formula selection into its slot |

The grammar belongs to `Commons` however many modules extend it. The architectural test
`Commons admission` states what else `Commons` contains.

The options are stored in records of two types. `FormulationOptions{O, NT}` is the record of
a formula or a formulation `O`. `ComputationOptions{B, NT}` is the record of a backend `B`.
Each record is built once, at construction, from `defaults(O)` and the keywords given. An
unknown key throws. Each value takes the type of its default, and `validate` checks the
values.

An option whose default is none, `()`, takes the type of the value that the caller gives.
The option `Γ` is none, a number or the earth layer of a medium. Apart from such an option,
the type of a record does not depend on which keys the caller passed, so one computation
compiles one specialization.

## Data model

The data model has three layers. It encodes a cable as a declaration and describes the cable
as the tree of its resolved parts. From the description it draws the equivalences that the
formulations read. It never rejects a physically valid design for a missing formula. A
formula that cannot treat an input throws when it is called.

### Cross-sections

A cross-section is one type with the methods of one unary interface: `area`, `centroid`,
`support`, `distance`, `perimeter`, `boundary`, `resolve` and its exact outline, `Contour`.
`r_in` and `r_ex` exist on circular cross-sections only. No method takes two cross-sections.
The primitives are `Circular`, `Tubular`, `Rectangular`, `SectorShaped`, `Elliptic`, `Polygonal` and
`ArcPolygon`, the region inside a closed path of segments and of circular or elliptic
arcs. `Offset(t)` is an operator: a layer declared by
its thickness, resolved on the outline of the part inside it. The layer is a `Tubular`
around a circle and a `PerforatedShape` around another outline. `PerforatedShape` is the
cross-section of a fill, a container without the outlines of its contents, or of such a
layer. A new kind of
cross-section is one type and its methods. The structure above it does not change.

### Declaration

A cable is a tree of parts. Each node has one job.

| Node | Job |
| --- | --- |
| `Region(tag, primitive, material)` | one material in one cross-section, named by its tag |
| `Stack(parts...)` | outward layering: each part resolves against the outline of the part inside it |
| `Terminal(name, part)` | every conductive region of `part` belongs to the terminal `name` |
| `Repeat(pattern, part)` | copies of `part` at the placements of a pattern, such as `CircularPattern` |
| `Lay(helix, repeat)` | each copy follows a `Helix` of a `LayRatio` about the center of the repeat |
| `Group(fill, contents)` | the primitives of one conductor or of one dielectric layer, in a fill region whose primitive is their container |
| `Enclosure(fill, components...)` | a fill region, whose primitive is the container, around the parts placed in it, each as `Placement => part` |
| `Assembly(parts...)` | one unit of cable, its parts from the inside out. A design is one, and so is a cable that lies apart inside an enclosure |

The material's class tells whether a region conducts. A conductive region lies in a
terminal. A region of an insulator or a semicon belongs to no terminal. A terminal name
is an identification and nothing else. The circuit role of a terminal belongs to the
connections of the system.

### Description

`build(CableDesign, id, parts...)` resolves the tree into a `CableDesign`. Each node keeps
its type and takes its geometry. A region becomes a `CablePart`, and a repeat keeps one
copy in its own frame with the placements of the copies. The design stores this tree and
the outline.

The resolved tree has one form for each cable. A stack inside a stack gives its parts to
it. A terminal contains its conductor alone: its conductive parts that follow one another.
The dielectric layers that the terminal lists lie beside it in the stack. A group contains
no terminal, and `build` refuses a terminal without a conductive region. The type of a
resolved part then says how `make_blueprint` reduces it.

One walk of the tree gives the placed regions from the inside out and the tables of
terminals and repeats. A table has a row only for a fact that exists, and the lays, the
fills and the sub-cables stay nodes of the tree.

The design's
number type `T` is the promotion of the number types of its cross-sections and its
materials. An uncertain material widens `T`. The design validates itself at construction.
The regions cover the outline without gaps or overlaps. Every region of a group or an
enclosure lies inside its container. Every conductive region belongs to a terminal.

### Equivalence

`make_blueprint(design)` reduces a design to its `CableBlueprint` for the coaxial formulations.
The design is the declaration and its geometry, and the blueprint is the equivalent that
`make_blueprint` computes from them, in one walk of the resolved tree. The blueprint lists the
regions of the equivalent cable and the rows that the coaxial formulations read.

Each terminal becomes one region of one material and one tube. A conductor that is not round
takes Ametani's cylinder. The dielectric layers between two consecutive conductors form the
interval of the inner one. The regions of a stack around its members form the interior
of that stack.

A course of laid wires becomes a tube whose material reproduces the direct-current
resistance and the geometric mean radius of the wires. The overlength of the helix enters
the resistivity. The solenoid effect of the helix enters the relative permeability of the
dielectric interval, `mu_r_ins`.

`CoaxialInput` reads the blueprint of each design of a system and computes no equivalent of
its own. The earth-return formulas never see the lay correction.

### System

`build(CableSystem, designs, placements; connections, id, line_length)` places cables in one
cross-section. `connections` is one vector of pairs per cable, from each terminal name to
its index. An index `k ≥ 1` is a live conductor, a repeated index bundles conductors, and
`0` eliminates one. Every terminal name must appear once. The system rejects overlapping
cables and keeps the declared placements. A cable may touch the interface between air and
earth and may never cross it. `:martins2026` and the finite-element model refuse a cable
that touches it.

### Surface syntax

`@design`, `@terminal` and `@at` and the builders `core`, `solid`, `filler`,
`insulation`, `screen`, `sheath`, `bedding`, `jacket`, `stranded`, `rope`, `wires`, `tape`,
`cores` and `duct` lower to the nodes above. `trefoil` and `flat` return the placements of
the cables of a system, and `@system` lowers to its `build`. They do not add a capability.

```julia
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
polyethylene = Material(:insulator, 1.0e14, 2.3)
wire = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3)
    end
    insulation(polyethylene; t = 1.0e-3)
end
```

## Engine

### Formula families

A formula is one object per family: `Family.Formula{ID, O}`. The identifier `ID` is a
`Symbol` in the type. The options `O` are a `FormulationOptions{Formula{ID}}` record. The
family module is the context: `EarthReturn.Formula{:martins2026}` and
`InternalImpedance.Formula{:schelkunoff1934}` never meet. Each family exports `Formula` and
`FORMULAS`, the tuple of its identifiers. The unknown-identifier error prints that tuple.

A new formula is three parts and nothing else. It adds a `defaults` method for its options,
a line of the registry in `names.toml` mirrored by `FORMULAS`, and its physics methods.
`FormulaDefinition`, `Expression` and `Functor` do not exist. `:default` is never an
identifier: it is the one router symbol, which `select` resolves at construction to the slot's
default formula.

The physics of a formula is its callable. Each mathematical expression is a method of the
formula's own type. A literal tag selects the expression when the formula has more than one. A
component of one expression is a field of the record it returns.

The equations of a formula stand in one docstring. In a family that keeps one file per formula,
`EarthReturn` and `Modes`, it is the docstring of `Formula(::Val{:id})` at the top of that file.
In the other families, it is a block of the docstring of the family module. The [conventions](conventions.md) give its
form.

A formula's programmatic methods take the formula object first: `defaults`, `domain`,
`validate`, `initialize_buffers`, `to_buffer!` and `from_buffer`. `to_buffer!` moves the formula's
per-frequency terms into its block of the buffers and does nothing by default. `from_buffer`
returns the block. An earth-return formula with a term of its own in the modal equation,
`:martins2026`, also defines `modal!`, which writes that term. The formulation's methods of `impedance!` and `potential!` assemble the
matrices of a computation. A formula does not write a matrix of the computation.

`domain` gives, by key, the closed interval of each quantity inside the formula's range of
validity. The fallback `(;)` in `Engine` stands for a formula without bounds.

| Family | Formula | Callable |
| --- | --- | --- |
| `InternalImpedance` | `:schelkunoff1934`, `:wedepohl1973` | `formula(r_in, r_ex, ŷ, ẑ)`, the inner, outer and transfer surface impedances, and `formula(n, r_in, r_ex, ŷ, ẑ)`, the surfaces at harmonic order `n`. Only `:schelkunoff1934` defines the order form, and it alone takes the option `order`. |
| `InsulationImpedance` | `:ametani1980` | `formula(r_in, r_ex, ẑ)`, the magnetic term of an annular dielectric, and the inherited `formula(n, r_in, r_ex, z, Z)`, its loaded line at an order |
| `InsulationAdmittance` | `:lossless`, `:lossy` | `formula(material, f)`, the admittivity of an insulator |
| `SemiconAdmittance` | `:lossless`, `:lossy` | `formula(material, f)`, the admittivity of a semicon |
| `EarthReturn` | `:martins2026` | the entries `formula(Val(:Z), i, j, ...)` and `formula(Val(:P), i, j, ...)`, and its term of the modal matrix by `modal!` |
| `EarthReturn` | `:martins2024`, `:pettersson1999` | the entries `formula(Val(:Z), i, j, ...)` and `formula(Val(:P), i, j, ...)` |
| `EarthReturn` | `:ideal` | the entries `formula(Val(:P), i, j, ...)` of an overhead pair |
| `EarthReturn` | `:gary1976`, `:wedepohl1973`, `:saad1996` | the entries `formula(Val(:Z), i, j, ...)` of the domains each treats |
| `EarthReturn` | `:lucca1994`, `:ametani2009` | the entry `formula(Val(:Z), i, j, ...)` of a mixed pair |
| `EarthReturn` | `:carson1926` | the entries `formula(Val(:Z), i, j, ...)` |
| `EarthReturn` | `:pollaczek1926` | the entries `formula(Val(:Z), i, j, ...)` |
| `EarthReturn` | `:papadopoulos2010` | the entries `formula(Val(:Z), i, j, ...)` and `formula(Val(:P), i, j, ...)` |
| `EarthReturn` | `:wise1934` | the entries `formula(Val(:Z), i, j, ...)` |
| `EarthReturn` | `:wise1948` | the entries `formula(Val(:P), i, j, ...)` |
| `EarthReturn` | `:xue2018` | the entries `formula(Val(:Z), i, j, ...)` and `formula(Val(:P), i, j, ...)` |
| `Shunt` | `:series` | `formula(r_in, r_ex, ŷ, s)`, the coefficient of one layer, and the inherited `formula(n, r_in, r_ex, z, Z)`, its loaded line at an order, with the chain `potential!(formula, Pin, buffers, input, s)` |
| `Resistivity` | `:linear` | `formula(material, θ)` |
| `EarthProperties` | `:constant` and the nine soil laws | `formula(layer, f)`, a law: the layer at a frequency |
| `EarthProperties` | `:bottommost`, `:martins2020` and `:xue2021` | `formula(layers, f)`, a model: the equivalent earth of the layers |
| `Modes` | `:chrysochos2014`, `:fan2009`, `:vieira2026` and `:wedepohl1996` | `formula(A, predicted, s)`, the eigenpairs of `A` in the order of the predicted ones: `A = Y Z`, or for `:fan2009` the modal matrix of a search where the loop solves Γ |

### Formulation

`CoaxialFormulation` is a struct of eleven typed slots, the tuple of its distinct formulas and
one options record. A slot accepts `:id`, `:id => (key = value, ...)`, a `Formula` of its family
or `:default`. The keyword constructor lifts each selection once, through the slot-tagged
`select`, and one method of `select` per slot names its default formula. The slot `modes` has
no default formula: it takes `()` for none, or a formula of `Modes`.

The options are the reductions `bundle`, `kron` and `transposition`. Each formula that reads a quantity of the
computation takes it as an option of its own. The earth formulas that read the longitudinal
wavenumber take `Γ`. The highest harmonic order of the field around each member of an
interior is the option `order` of the formulas that compute at an order.

```julia
CoaxialFormulation(; internal_impedance = :default, insulation_impedance = :default,
    insulation_admittance = :default, semicon_admittance = :default,
    earth_impedance = :default, earth_admittance = :default, shunt = :default,
    resistivity = :default, earth_properties = :default, equivalent_earth = :default,
    modes = (), bundle = true, kron = true, transposition = false)
```

Both earth slots are typed by one family, `EarthReturn`. Each records one formula per domain of
a pair of conductors:

- `air`: both conductors lie above the interface.
- `earth`: both conductors lie below the interface.
- `mixed`: one conductor lies above the interface and the other below it.

One selection fills the three places. A selection per domain,
`earth_impedance = (air = :martins2026,)`, fills the places it names, and the others take the
slot's default. A formula declares the pairs it treats. The computation refuses a formula in a
place whose pairs it does not treat, before it runs.

`@formulation` writes the keywords of a constructor as the lines of a block, and the tags `@air`,
`@earth` and `@mixed` write a selection per domain. They lower to the constructor and do not add
a capability. The constructor refuses a line for a slot or option that the formulation lacks.

A formula of the family gives the impedance, the potential coefficients, or both, by the
methods it defines. A formula in a slot whose quantity it does not give is refused at
construction. Formulas of one identifier among the six places must be equal, because a formula
that gives both quantities is one computation. The constructor stores each distinct formula
once in the field `formulas`, so `to_buffer!` runs once per formula and frequency. A formula
that reads the longitudinal wavenumber declares the option `Γ`, the prescribed one. The
constructor refuses two earth formulas that prescribe different wavenumbers, because a
computation has one point.

The slots `earth_properties` and `equivalent_earth` hold formulas of one family, of two kinds.
The law describes each layer of the earth model at a frequency. Then the model reduces the
described layers below the air to the one medium that the earth-return formulas read, an
`EquivalentEarthLayer`. The computation builds that medium at every frequency before the loop,
and the air passes as declared. A law in the model's slot and a model in the
law's are refused at construction.

`FEM` is the formulation of the field solve. It keeps the five slots that the field solve
reads, `insulation_admittance`, `semicon_admittance`, `resistivity`, `earth_properties` and
`equivalent_earth`, and the slot `modes`, with the tuple of those formulas. Its options are the
reductions and `Γ`, the longitudinal wavenumber that the field solve prescribes: `()` for none,
a number or a medium, as the option `Γ` of an earth formula. Before it runs, the
computation validates the problem against each formula, as on the coaxial path. Every control
of the field solve belongs to the Gmsh backend.

### Backends and dispatch

The backends are singletons of `AbstractBackend`. `compute` has three methods in `Engine`.

```julia
compute(problem, formulation; kw...)                       # the default backend of the formulation type
compute(backend, problem, formulation; kw...)              # a chosen backend, the options built once
compute(::LCMBackend, problem, ::CoaxialFormulation, options)  # the computation in process
```

The backend and the formulation type declare the options of a computation, by
`defaults(B, F)`. A formulation with modes adds the controls of the loop of the modes. For a
formulation that the backend does not compute, the fallback of `defaults(B, F)` in `Commons`
throws.

`LCMBackend` computes a `CoaxialFormulation` in process. Without Gmsh, the options of
`GmshBackend` refuse the computation: `defaults(::Type{<:GmshBackend}, ::Type{<:FEM})` throws
in `Engine`. The Gmsh extension adds `defaults(::Type{GmshBackend}, ::Type{<:FEM})`, more
specific than the refusal, and the `compute` method of `GmshBackend` for `FEM`, each with a
second method for `FEM` with modes. Loading Gmsh
replaces an error by a computation without overwriting a method. A later backend adds a
singleton, a `defaults` method, a `compute` method and its refusals. The formulation types
stay as they are.

### One computation

The scalar `compute` of `LCMBackend` depends on nothing above it. A parametric layer, when
it arrives, calls it per point, never the reverse. Its steps are fixed.

1. `validate(problem, formulation)`: `validate(problem, formula)` for each formula.
2. `CoaxialInput(problem, options)` reads the blueprint of every cable, the placements and
   the reduction plan from `reductions(system, options)`.
3. `validate(input, formulation)`: the formula of each earth place against the pairs of layers
   of the input.
4. `validate(input, formulation, problem)`: interior media at the orders of the formulas, with
   body separation above order 0.
5. `validate(presented, formulation)`: one warning for each quantity of the problem and the
   input outside the `domain` of a formula.
6. `initialize_buffers(formulation, problem, input)`: every array once, before the loop.
7. `validate(buffers.earth.equivalent, formulation.equivalent_earth, problem.frequencies)`: one
   warning if the equivalent earth has nonpositive resistivity at any frequency.
8. `solve`, by the formulation. A formulation without modes runs the loop `solve!` over the
   frequencies, and a formulation with modes the loop of the modes below.
9. `LineParameters` from the filled arrays, validated once, or with modes a
   `PropagationParameters`.

At each frequency the loop runs these steps in order.

1. `to_buffer!` of the formulation, which fills the admittivity and the impedivity of every
   region. The equivalent earth of the frequency comes from the buffers.
2. In the same call, the series matrix inside each cable, by the loop recursion of the
   surface impedances.
3. In the same call, the potential matrix inside each cable, by the series chain of the layers.
4. The point of the prescribed wave: the longitudinal wavenumber of the option `Γ` of the
   earth formulas, and the transverse wavenumber of each medium.
5. The method of `solve!` on the matrices of one frequency, at that point.

That method runs these steps in order. It leaves `Zin` and `Pin` as the frequency has them.

1. `to_buffer!` of each distinct formula, then `impedance!` and `potential!` of the
   formulation, which fill `Zg` and `Pg` pair by pair.
2. The earth matrices added to every pair of conductors, in the conductor matrices `Z` and `P`.
3. The bundle and Kron reductions.
4. `Y = s P⁻¹` from the reduced potential matrix.
5. The ideal transposition, when selected.

After the first call, the loop of a computation in `Float64` does not allocate. Each LU
decomposition writes its row interchanges into the pivots of the buffers, and the test of
the loop measures zero bytes.

### The loop of the modes

A formulation with a formula in the slot `modes` computes the line in its modes. A mode is a
root ``\Gamma^2`` of the modal equation ``\det(\mathbf Z(\Gamma_x) -
\Gamma^2 \mathbf Y(\Gamma_x)^{-1}) = 0``, with its current vector. The loop runs over the
frequencies in order, and `predictor` gives each mode at the next frequency from its accepted
points.

- Under a prescription, by the earth formulas of the coaxial formulation or by the option `Γ`
  of `FEM`, the modes of a frequency are the eigenpairs of ``\mathbf Y \mathbf Z`` at the
  prescribed point. The formula of the slot puts them in the order of the predicted ones.
- Without a prescription, the root of each mode is a zero of the modal matrix of the
  formulation, which `modal!` writes. `root` seeks it from the predictor of the mode by the
  secant method on the coaxial formulation. On `FEM` it takes the Newton method, because each
  run also gives the derivative in ``\Gamma^2``. The formula of the slot is `:fan2009`, the one that follows the
  vectors.

The loop accepts a step where each mode lies within `step_rtol` of its predictor and solves the
modal equation within `rtol` of its terms. Otherwise it halves the step of the mode, at most
`max_halvings` times. A search spends at most `max_evals` evaluations of the modal matrix. At
the frequencies where the accepted modes form the line, a method of `solve!` gives ``\mathbf Z``
and ``\mathbf Y`` from the roots, the vectors and their residues, and `nothing` at a frequency
where they do not. Under the control `tm_pole`, the loop also seeks the root that issues from
the TM pole of the interface, after the last step at each frequency.

The controls are options of the backend, with the defaults of each: `max_evals` 40 on both,
`rtol` ``10^{-10}`` in process and ``10^{-5}`` under Gmsh, `step_rtol` 0.25 on both,
`max_halvings` 12 in process and 4 under Gmsh, and `tm_pole` false. `validate` refuses
`tm_pole` under a prescription, where the modal matrix has no such pole. Unlike the loop of a
formulation without modes, the loop of the modes allocates: each eigendecomposition and each
search builds its arrays.

### Buffers and tool levels

`initialize_buffers` is the one action that builds buffers. It builds the base keys and
folds over `formulation.formulas`, so that a formula adds its own arrays. A base key is a
value computed once and read again, or a value one step hands to the next. A value made and
used inside one step is inline. One formula's scratch is never a base key.

A name is defined at the level whose every member uses it, and nowhere higher. The engine
defines two spectral tools. `SommerfeldIntegral` is an integral of one fixed expression in λ
with the coefficients of a formula, and its constructor lays the complex path from them.
`integrate` evaluates it by a method selected with a `Val` tag. It places the points where the
quadrature subdivides, maps the path and applies its Jacobian. Every spectral earth-return
formula uses them.

The engine also defines `i0m1`, the difference ``I_0(z) - 1`` without cancellation. `integrate`
and the family `EarthReturn` use it.

A family defines what every formula of the family declares. `EarthReturn` gives each formula
`Λ`, the mean of the direct and image fields, and a formula can override it. Everything else
is the formula's, in the bodies of its physics methods. `:martins2026` writes its pair terms
in `to_buffer!`.

### Result

`LineParameters{T, F, N}` stores `Z` and `Y` as arrays indexed by row, column and frequency.
It also stores the frequencies, the label of each retained conductor, the line length, the
formulation and the trace. The trace `N` has one type on every backend: the conductor matrices
`Z` and `P` before the reductions, and the stage matrices `Zin`, `Pin`, `Zg` and `Pg`, per
frequency. `GmshBackend` keeps `Z` and `P` alone. An array that the computation did not keep
is empty, never `nothing`.

A formulation with modes returns a `PropagationParameters`. It keeps the `LineParameters` at the
frequencies where the modes form the line, with an empty trace, and the frequencies of the
problem. Its roots come in two sets, the modes and the root from the TM pole, each with
``\Gamma`` by root and frequency and the current vectors `Ti`. An entry is NaN where its
search did not find a root. It also keeps the characteristic admittance `Yc` and the propagation of
the currents `H` over the length of the line, at the frequencies of its `parameters`. Its own
trace keeps the steps of the loop by mode and frequency, under the option `trace`. `alpha`,
`beta` and `velocity` read the attenuation, the phase constant and the velocity of the modes.

### Numbers

A `Measurement` input keeps its type through the data model and the engine. `BigFloat` is
unsupported: SpecialFunctions has no Bessel methods for it, and the honest error is the
`MethodError` at the first call.

## Extensions

### Finite-element backend

`using Gmsh, GetDP_jll` loads `LineCableModelsGmshExt`.
Its triggers are Gmsh, `GetDP_jll`, `OpenBLAS32_jll` and `OpenBLAS_jll`.
Both OpenBLAS packages load automatically.
The extension reads the engine's problem, the
laws of `FEM` and the reduction plan of `reductions`. From the data model it reads the
placed regions, their cross-sections and the curves of their outlines. It defines the
methods of `defaults` and `compute` of `GmshBackend` for `FEM` and for `FEM` with modes, and
the methods of `to_buffer!`, `solve!` and `modal!` for `FEM` that the loop of the modes calls.

Its files follow the computation. `options.jl` validates the record and defines
the table of native controls. `model.jl` builds the field model of a
problem: the material groups, the terminals and the medium of each cable. `geometry.jl`
builds the Gmsh geometry through `draw` and writes `physical.geo`. `mesh.jl` runs the
native processes, `options.workers` at once. It also checks a mesh and adds its voltage
sampling nodes. `getdp.jl` writes the model data and prepares the run directory of a
computation. It runs the samples of the computation: each sample is one mesh by Gmsh and one
solve by GetDP, whose primitive matrices it then reads. `result.jl` names the run directory of
a problem, and its method of `solve!` meshes, solves and reduces the samples of a run.
`modal.jl` holds the `compute` of `FEM` with modes and the methods of the loop of the modes. The
two `compute` methods build the result.

The native sources under `getdp/` are the library of the field problem: eight GetDP files and
three Gmsh files. The folder `getdp/constitutive/` adds one file for each constitutive law of a
material, named as the formula of the package. A run copies the library as it is, and the
library defines each native expression and law once. Julia writes only the model data. It
gives the numbers and lists of the model, the name of the law of each material group and the
physical groups of the geometry. The command line of a process gives the numbers of its sample, the
frequency, the wavenumbers and the equivalent earth, which Julia evaluates.

The backend refuses four things before it runs.

- A conductive region whose conductivity at the reference temperature is not finite and
  positive.
- A cable whose outer circle touches the ground surface.
- A sample whose earth conductivity is negative or not finite.
- A native path argument of 256 bytes or more.

Everything it writes goes under `.linecablemodels/fem/` of the working directory,
removed after the run unless `keep_run_directory` is set. The result is a
`LineParameters{Float64, FEM, N}`, or with modes a `PropagationParameters` that holds one. For any number type of the problem, the backend computes
the nominal problem in `Float64` and returns no uncertainty.

The extension is the owner of the native data. The string comparisons that decode Gmsh's and
GetDP's outputs live in it and nowhere else.

### Uncertainty propagation

`using Measurements` loads `LineCableModelsMeasurementsExt`. The extension is methods only.
It defines `nominal` on a `Measurement` and four methods of the SpecialFunctions Bessel
functions on an uncertain complex argument, with their derivative identities. It defines no
name of its own. Everything else is the parametric `T` of the package. Γ and every option
refuse a `Measurement`, because a control is not a physical input. The test tree checks the
nominal parts against the deterministic engine and the sensitivities against finite
differences.

### Derivatives

`using ForwardDiff` loads `LineCableModelsForwardDiffExt`. The extension is methods only.
It defines `nominal` on a `Dual` and four methods of the SpecialFunctions Bessel functions on
a complex dual argument, with the derivative identities of the Measurements extension. It
defines no name of its own. A real dual argument takes ForwardDiff's own rules. The test tree
checks the partial derivatives of the Bessel functions and of the line parameters against
central differences.

### Rigorous enclosures

`using IntervalArithmetic, Arblib` loads `LineCableModelsIntervalArithmeticExt`. The extension
is methods only. It defines `nominal` on an `Interval`, its midpoint, and five methods of the
SpecialFunctions Bessel functions on an interval argument. Each method goes through the
conversions of IntervalArithmetic to and from Arb. It defines no name of its own. The test
tree checks each enclosure against the definition in Arb at 256 bits.

### Plots

Makie and GeometryBasics are the triggers of `LineCableModelsMakieExt`, and a backend of
Makie, such as CairoMakie, loads both. The extension is methods only, and it defines no name
of its own. Its methods of `draw` take Makie's plot type `Poly` as the target. A curve gives
its vertices after its start, and a contour gives a polygon whose interiors are its holes.

Its methods of Makie's `plottype`, `convert_arguments`, `preferred_axis_attributes` and
`to_color` serve `plot`. It draws a contour, an `AbstractShape`, a placed region, a design or
a system as filled polygons in the colors of its materials. Both axes have equal scale.

## Register and lexicon

`test/architecture/names.toml` is the one record of every name the package defines. It has
two halves.

The lexicon lists the sanctioned terms, globally and per module, each with one role: verb,
noun, qualifier, symbol or preposition. It also lists the rejected words, each with its
replacement: `check` is `validate`, `get` is the name of the quantity, `data` is the name of
what it stores.

The register lists, per module and per extension, every function, type and constant the
module defines, as public or private, each with its meaning. The families list their
identifiers with a one-line reference each. The lists `lifts` mark the functions that lift a
value to a type with a `Val`.

```toml
[register."Engine.EarthReturn".formulas]
martins2026 = "the circumferentially averaged earth return of air, earth and mixed systems ..."
```

A name and a term enter the file with the maintainers' confirmation, in the change that
introduces them, and a name leaves with its definition. The architectural tests
`naming rule`, `register`, `Val tags` and `formula registry` read the file, and their
descriptions state what each asks of a name.
