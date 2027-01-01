# Line parameters

```@meta
CurrentModule = LineCableModels
```

A computation of line parameters is defined by a problem, the description of what is
computed, and by a formulation, the selection of the formulas. The computation is executed by
a backend, and it is invoked by the call `compute(problem, formulation; kw...)` whatever the
backend.

## Problem definition

The problem [`LineParametersProblem`](@ref)`(system, earth; temperature, frequencies)` is
defined by the cables of a [`CableSystem`](@ref), the [`EarthModel`](@ref) below the air, the
temperature of the conductors and dielectrics in °C, equal to 20 by default, and the
frequencies of interest in Hz. The frequencies must be positive, finite and sorted in strictly
increasing order. The numbers of the system, the earth, the temperature and the frequencies
are promoted together with `Float64`. The number type `T` of the problem is at least
`Float64`.

## Coaxial formulation

A [`CoaxialFormulation`](@ref) contains one formula for each physical contribution. Each
slot contains a formula of its family, and the corresponding keyword is given as `:id`,
`:id => (key = value, ...)` with the options of the formula, a formula object, or `:default`
for the default formula of the slot. The default formula of each slot and the other formulas
of the slot are:

| Keyword | Family | Default | Other formulas | Contribution |
| --- | --- | --- | --- | --- |
| `internal_impedance` | `InternalImpedance` | `:schelkunoff1934` | `:wedepohl1973` | surface impedances of the conductors |
| `insulation_impedance` | `InsulationImpedance` | `:ametani1980` | | magnetic series term of a dielectric layer |
| `insulation_admittance` | `InsulationAdmittance` | `:lossless` | `:lossy` | admittivity of insulator layers |
| `semicon_admittance` | `SemiconAdmittance` | `:lossless` | `:lossy` | admittivity of semicon layers |
| `earth_impedance` | `EarthReturn` | `:martins2026` | `:gary1976`, `:wedepohl1973`, `:saad1996`, `:lucca1994`, `:martins2024`, `:ametani2009`, `:carson1926`, `:pollaczek1926`, `:papadopoulos2010`, `:wise1934`, `:pettersson1999`, `:xue2018` | earth-return impedance |
| `earth_admittance` | `EarthReturn` | `:martins2026` | `:ideal`, `:martins2024`, `:papadopoulos2010`, `:wise1948`, `:pettersson1999`, `:xue2018` | earth-return potential coefficients |
| `shunt` | `Shunt` | `:series` | | potential coefficients inside the cables |
| `resistivity` | `Resistivity` | `:linear` | | resistivity of the conductors at the temperature |
| `earth_properties` | `EarthProperties` | `:constant` | `:lossy`, `:alipio2014`, `:cigre2019`, `:datsios2019`, `:longmire1975`, `:messier1985`, `:portela1999`, `:scott1967`, `:visacro1987`, `:visacro2012` | properties of each earth layer |
| `equivalent_earth` | `EquivalentEarth` | `:bottommost` | `:martins2020`, `:xue2021` | homogeneous equivalent earth of the layers below the air |
| `modes` | `Modes` | none, `()` | `:chrysochos2014`, `:fan2009`, `:vieira2026`, `:wedepohl1996` | tracking of the modes from one frequency to the next |

An earth slot contains three formulas, one under each key:

- `air`: both cables lie above the interface.
- `earth`: both cables lie below the interface.
- `mixed`: one cable lies above the interface and the other below it.

One selection is applied to the three keys. With `earth_impedance = (air = :martins2026,)`,
each key not given is filled with the default of the slot. A formula that applies to some
pairs only is given under their key, as `earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :lucca1994)`. Formulas of
one identifier in the earth slots must be equal. In `:martins2026`, the impedance and the
potential coefficients are obtained from the same circumferential currents.

The pairs and the quantities of the earth-return formulas are:

| Formula | Pairs | Quantities |
| --- | --- | --- |
| `:martins2026` | air, earth, mixed | `Zg`, `Pg` |
| `:ideal` | air, earth, mixed | `Pg`, zero for a pair in the earth or across the interface |
| `:carson1926`, `:gary1976`, `:wise1934` | air | `Zg` |
| `:wise1948` | air | `Pg` |
| `:pettersson1999` | air | `Zg`, `Pg` |
| `:pollaczek1926` | earth, mixed | `Zg` |
| `:saad1996`, `:wedepohl1973` | earth | `Zg` |
| `:papadopoulos2010`, `:xue2018` | earth | `Zg`, `Pg` |
| `:ametani2009`, `:lucca1994` | mixed | `Zg` |
| `:martins2024` | mixed | `Zg`, `Pg` |

A computation refuses a formula placed under a key whose pairs it does not apply to when the
system has such a pair. So an overhead system is computed with
`earth_impedance = :carson1926`, and a computation on a buried system refuses it. The remaining
keywords are the options of the formulation, `bundle`, `kron` and `transposition`, described
with their defaults in the docstring of [`CoaxialFormulation`](@ref).

Some formulas declare a range of validity for a quantity: `:carson1926` applies to an earth of
relative permeability 1. A computation with a value outside a declared range warns once for
each formula and quantity, and proceeds. The default formula, `:martins2026`, declares none.
Its ranges are given in [Validity of the default formula](@ref), and a computation outside them
proceeds without a warning.

The formulas `:martins2026`, `:martins2024`, `:xue2018` and `:pettersson1999` depend on the
longitudinal wavenumber Γ of the fields along the line, in 1/m. The prescribed wavenumber is
their option `Γ`. A number is used as the wavenumber at every frequency, as in
`earth_impedance = :martins2026 => (Γ = 1e-3im,)` with the same formula in `earth_admittance`.
For a medium, written as an [`EarthLayer`](@ref), the wavenumber is its propagation constant at
each frequency, with its loss tangent. `Γ = EarthLayer(electric = (; rho = Inf))` is the
wavenumber of the air, `jω/c`.

The same wavenumber is prescribed for the earth formulas of one formulation. Where none is
prescribed, the computation uses `Γ = 0`. With a formula in the slot `modes`, the computation
solves the modal equation for the `Γ` of each mode instead, as described in
[Modal analysis](theory/modes.md).

Cores inside a pipe are close to each other and to its wall. The current and the charge of each
core then vary around its axis, and that variation is described by harmonic orders above 0. The
number of orders of each core and of the wall is determined by the distances between their
surfaces and by the materials inside and outside each of them, as described in
[Local blocks of a cable](@ref). The current and the charge of a conductor of another outline, such as
a flat bar or a sector-shaped core, are computed on segments of that outline.

The option `order` gives every round core and the wall the same number of orders. The option of
`internal_impedance` applies to the impedances, and that of `shunt` to the potential coefficients:

```julia
CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,),
    shunt = :series => (order = 40,))
```

With `order = 0`, the current and the charge of each round core are on its axis.

Without the option, two conductors that touch are computed at 60 orders, and a warning names them. The
capacitance between them grows with every order. Cores that touch and whose insulation has a
high permittivity can also need more than 60 orders. The warning then gives the number that they need, and
the option `order` sets it.

The formula `:wedepohl1973` is limited to order 0 and has no option `order`. The harmonic
orders apply to the interior of a cable alone. The earth-return impedances have the current of
each outermost metal on its axis: the screen of a single-core cable, or each core of a
three-core cable without metal around the cores. The earth-return potential coefficients have
the charge of each cable on its axis. The proximity effect between separate cables, such as
three single cores in trefoil, is omitted at every order.

Between separate cables, the current and the charge of each cable are then symmetric about its axis.
Their crowding toward the other cables and toward the earth is computed by the finite-element formulation.
The difference between its results and the coaxial ones grows with the frequency, and as the
radius grows relative to the spacing and to the height or depth. These differences are
documented with the [reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).

With the macro [`@formulation`](@ref), a formulation is written as a block, one keyword per
line, and a selection by key is written with the tags [`@air`](@ref), [`@earth`](@ref) and
[`@mixed`](@ref). The macro
lowers to the constructor, and the refusals above apply to it. With a type first, it builds that
formulation:

```@example computing
using LineCableModels
formulation = @formulation begin
    earth_impedance = @air :gary1976 @earth :saad1996 @mixed :lucca1994
    earth_admittance = :ideal
    transposition = true
end
fem = @formulation FEM begin
    earth_properties = :alipio2014
end
nothing # hide
```

Several formulas of one slot are given as a list, `earth_impedance in (:saad1996, :xue2018)`, as
described in [Parametric studies](parametric.md).

For a layered earth, the relation for the frequency-dependent properties of the layers is
selected in the slot `earth_properties` and the homogeneous equivalent earth model in
`equivalent_earth`, as described in [Earth properties](theory/earth-properties.md). Here the
air lies over a layer 5 m thick and a semi-infinite layer:

```@example computing
earth = EarthModel((EarthLayer(electric = (; rho = Inf)),
    EarthLayer(electric = (; rho = 100.0, eps_r = 10.0), thickness = 5.0),
    EarthLayer(electric = (; rho = 1000.0, eps_r = 10.0))))
layered = CoaxialFormulation(earth_properties = :alipio2014,
    equivalent_earth = :martins2020)
nothing # hide
```

The formulas are described in the theory pages [Matrix formulation](theory/matrix.md),
[Conductors](theory/conductors.md), [Dielectrics](theory/dielectrics.md),
[Earth return](theory/earth.md), [Earth properties](theory/earth-properties.md) and
[Modal analysis](theory/modes.md).

## Computation

The call `compute(problem, formulation; kw...)` runs the default backend of the formulation
type, given by the trait [`backend`](@ref): [`LCMBackend`](@ref), the analytical computation of
this package, for [`CoaxialFormulation`](@ref), and [`GmshBackend`](@ref) for [`FEM`](@ref).
Another backend is selected by passing it as the first argument,
`compute(backend, problem, formulation; kw...)`. The keywords are the computation options of
the backend. [`LCMBackend`](@ref) has the option `trace`, `false` by default. With a formula in
the slot `modes`, it also has the four controls of the loop of the modes, described in
[Results](@ref).

At each frequency `f`, with `s = j2πf`, the computation of [`LCMBackend`](@ref) consists of
the following steps:

1. Evaluation of the constitutive relations for the resistivity of each conductor at the
   operating temperature, the admittivity of each dielectric layer and the properties of the
   air and the earth.
2. Computation of the surface impedances of the conductors and of the magnetic terms of the
   dielectric layers, which are assembled by the loop recursion into the impedance matrix
   inside the cables, `Zin`.
3. Computation of the potential coefficients inside the cables, `Pin`, by the series
   combination of their layers.
4. Computation of the earth-return impedance `Zg` and potential coefficients `Pg` of the
   cables, from their outer surfaces. Between two cables, `Zg` is computed for their outermost
   metals.
5. Addition, to the entries of each pair of conductors in `Zin` and `Pin`, of the entry of
   `Zg` for their outermost metals and of the entry of `Pg` for their cables.
6. Bundle and Kron reductions of the impedance and potential matrices.
7. Computation of the admittance `Y = s P⁻¹` from the reduced potential matrix `P`.
8. Ideal transposition of `Z` and `Y`, when `transposition` is `true`.

The same steps are given in the docstrings of `step!` and of the computation called at a
point, in the [Matrix formulation](theory/matrix.md) page.

## Results

The result of the computation is a [`LineParameters`](@ref) object, with the following
fields:

| Field | Meaning | Unit |
| --- | --- | --- |
| `Z` | series impedance by row, column and frequency | Ω/m |
| `Y` | shunt admittance by row, column and frequency | S/m |
| `frequencies` | frequencies of interest | Hz |
| `terminals` | label of each row | |
| `line_length` | length of the line | m |
| `formulation` | formulation used in the computation | |
| `trace` | matrices from which the backend assembles `Z` and `Y` | |

Each row is labeled as `cable:<i>:<terminal>`, where `i` is the index of the cable in the
system and `terminal` is the name of the terminal. The label of a bundle is the labels of its
terminals joined with `+`.

With `trace = true`, the trace contains six arrays, each with one slice per frequency. `Z`
in Ω/m and `P` in m/F are the matrices per conductor before the bundle and Kron reductions.
`Zin` in Ω/m and `Pin` in m/F are the matrices inside the cables, per conductor. `Zg` in Ω/m
and `Pg` in m/F are the matrices of the earth return, per cable. For a cable without metal
around its cores, `Zg` has one row per core. [`GmshBackend`](@ref) stores `Z` and `P` alone. With `trace = false`, the six arrays are empty.

With a formula in the slot `modes`, the result is a [`PropagationParameters`](@ref) object,
the description of the line by its modes:

| Field | Meaning | Unit |
| --- | --- | --- |
| `parameters` | the `LineParameters` at the frequencies where they are formed from the modes | |
| `frequencies` | frequencies of interest | Hz |
| `roots` | the modes, with `Γ` (1/m) by mode and frequency and `Ti` by conductor, mode and frequency | |
| `Yc` | characteristic admittance by row, column and frequency of `parameters` | S |
| `H` | propagation of the currents over the length, by row, column and frequency of `parameters` | |

The field `roots` contains the modes of the line, one per conductor, and `Yc`, `H`,
[`alpha`](@ref), [`beta`](@ref) and [`velocity`](@ref) are computed from them. The modes are the
eigenpairs of `Y Z`, or the roots of the modal equation where the earth-return formulas depend on
`Γ` and none is prescribed. Both solutions and the formulas of the slot `modes` that apply to
each are described in [Modal analysis](theory/modes.md).

With the eigenpairs of `Y Z`, `parameters` contains `Z` and `Y` at all frequencies. With the
roots of the modal equation, `Z` and `Y` are computed from the modes wherever these form a pair,
and the other frequencies are omitted from `parameters`. At those frequencies, `roots` stores the
roots that the search found. An entry is NaN where its search did not find a root.

[`LCMBackend`](@ref) reads four controls of the loop. They are keywords of `compute` for a
formulation with a formula in the slot `modes`. Without one, `compute` refuses them as unknown
options:

- `max_evals`: the largest number of evaluations of the modal matrix in one search, 40 by
  default,
- `rtol`: the largest step of the search at an accepted `Γ`, relative to `|Γ|`, and the
  largest relative residual of the modal equation there, `1e-10` by default,
- `step_rtol`: the largest distance of a mode from its predictor in an accepted step, 0.25
  by default,
- `max_halvings`: the largest number of halvings of the step of a mode, 12 by default.

The distance of a mode from its predictor in `Γ²` is relative to the distance of the predictor
from the nearer of the `γ²` of the air and of the earth.

With `trace = true`, the field `trace` of the record stores the steps of the loop by mode and
frequency: `relative_step`, `evaluations`, `halvings` and `accepted`.

At a frequency of `parameters`, [`alpha`](@ref) returns the attenuation constant of each
mode, [`beta`](@ref) its phase constant and [`velocity`](@ref) its phase velocity. At any
other frequency, they return those parts of the root.

## Line models

A result contains the impedances and admittances per unit length. A π circuit represents the line
between its two ends at each frequency, by a series admittance `Yseries` and a shunt admittance
`Yshunt`, in S. Each has a matrix `first` in the current into the first end and a matrix `last` in that
into the last end. [`ExactPi`](@ref) satisfies the transmission-line equations over the length, and
[`NominalPi`](@ref) is its limit for a short line:

```julia
line = compute(problem, CoaxialFormulation())
circuit = ExactPi(line)                       # over the length of the system
longer = ExactPi(line; line_length = 12.0e3)  # the same line over 12 km
```

The conductors of `line` are the rows of the circuit. For a cable with a connection index for each
core and each sheath, the bonding of the sheaths is a choice of the circuit. The conductors are named by
their terminal in the cable design, and the lengths are in m:

```julia
bothends(line, 1500, :sheath)                    # grounded at both ends
singlepoint(line, 500, :sheath)                  # grounded at the first end, open at the last
crossbonded(line, (500, 500, 500), :sheath)      # exchanged at two joints, grounded at both ends
transposed(line, (40e3, 40e3, 40e3), :phase)     # phases exchanged at two joints
```

Each of these calls returns a route, a vector of [`Section`](@ref). Routes are repeated and joined as
other vectors, and the circuit is that of the whole route:

```julia
major = crossbonded(line, (500, 500, 500), :sheath)
circuit = ExactPi(repeat(major, 8))              # 12 km
```

The rows of this circuit are the three cores. The function [`fortescue`](@ref) transforms a circuit to
its symmetrical components. For three phases they are the zero, the positive and the negative
sequence, in this order. The elements of the circuit are then the data of a branch in a program for
balanced networks:

```julia
sequences = fortescue(circuit)
impedance(sequences).first[2, 2, :]      # R + jX of the positive sequence, by frequency [Ω]
admittance(sequences).first[2, 2, :]     # G + jB at the first end [S]
admittance(sequences).last[2, 2, :]      # G + jB at the last end [S]
```

The real and the imaginary parts are returned by [`resistance`](@ref) and [`reactance`](@ref), and by
[`conductance`](@ref) and [`susceptance`](@ref).

For more than three rows, as in a double circuit, the rows of each circuit are given in the order of its
phases. The entries between the blocks are the couplings between the circuits:

```julia
sequences = fortescue(circuit, [[1, 2, 3], [4, 5, 6]])
sequences.Yseries.first[2, 5, :]     # between the positive sequences of the two circuits [S]
```

The equations are described in [Line models](theory/line-models.md).

## Options

The options of each owner are declared by [`defaults`](@ref), where the owner is a formula or a
formulation type for [`FormulationOptions`](@ref). For [`ComputationOptions`](@ref), they are
declared for a backend type and a formulation type, as in
`defaults(LCMBackend, CoaxialFormulation)`. The record of options is built once, from the
defaults and the keywords given. An unknown key throws an `ArgumentError`. Each value is
converted to the type of its default by [`select`](@ref), which throws a `DomainError` for a
value outside the range of its option. The defaults of the coaxial formulation are:

```@example computing
LineCableModels.defaults(CoaxialFormulation)
```

## Extended precision

`Z` and `Y` are computed in `BigFloat` when any number of the problem is a `BigFloat`.
`using Arblib` loads the extension with the Bessel functions of this type. The precision is that
of `setprecision`, 256 bits by default:

```@example computing
using Arblib
copper = Material(:conductor;
    electric = (; rho = 1.7241e-8, alpha = 0.00393)) # [Ω·m], [1/°C]
wire = build(CableDesign, "bare_wire",
    Terminal(:core, Solid(:core_metal, Circular(10.0e-3), copper))) # [m]
system = build(CableSystem, [wire], [Placement(0.0, -1.0)];
    connections = [[:core => 1]], id = "bare_wire", line_length = 1.0) # [m]
problem = LineParametersProblem(system, homogeneous(electric = (; rho = big"100.0"));
    frequencies = [50.0])
compute(problem, CoaxialFormulation()).Z[1, 1, 1] # [Ω/m]
```

The rounding errors of a computation in `Float64` are then absent. They are largest, relative to
the entry, in the mutual impedances of screened cables at high frequency, which are small against
the self impedances.

A number of the problem given in `Float64`, such as the radius `10.0e-3` above, is converted
with its `Float64` value. A shape whose numbers are all `Float64` is computed in `Float64`, and so
are the places of the wires on it. Two parts touch when they lie within one length of each other,
the same in both number types. A cable that `Float64` accepts is accepted in `BigFloat`.

The permittivity `ε₀` and the permeability `μ₀` of vacuum are `Float64` constants. The integrals
of the earth return are computed to the tolerance `rtol` of the formula, as in
`:martins2026 => (integral = (rtol = 1.0e-16,),)` in both `earth_impedance` and
`earth_admittance`. A geometric mean distance without a closed form, such as that of a sector, is
integrated by a Gauss rule with `Float64` nodes. The area of a wire that a
[`PowerDiagram`](@ref) presses equals that of the round wire within a relative error of 1.5e-8,
in every number type.

A formulation with a formula in the slot `modes` throws a `MethodError`, and the finite-element
backend computes in `Float64`.

```@docs
Main.ArblibExt
```

## Reference systems

The test suite includes eighteen reference systems, whose line parameters computed by the
finite-element formulation are stored in `test/references/`. Eleven of them are defined in the
file `test/references/problems.jl`:

- `two_bare_wires`: two copper wires with a radius of 42.5 mm, buried at 1 m depth with a
  horizontal spacing of 1 m, in a homogeneous earth of 0.1 Ω·m.
- `two_insulated_wires`: the same wires with an insulation 1 mm thick.
- `coaxial_circular_strands`: one coaxial cable with a core of circular strands, buried at 1 m
  depth in a homogeneous earth of 100 Ω·m.
- `coaxial_rectangular_strands`: the same cable with a core of rectangular strands.
- `overhead_bare_wires`: the two bare wires at a height of 1 m above an earth of 0.1 Ω·m.
- `mixed_bare_wires`: the two bare wires with one placed above the earth and the other
  buried.
- `one_bare_wire`: one bare copper wire with a radius of 42.5 mm, at a height of 10 m above
  an earth of 0.1 Ω·m.
- `one_insulated_sector`: one aluminum sector core with its PVC insulation and a PVC jacket,
  buried at 1 m depth in a homogeneous earth of 100 Ω·m.
- `milliken_solid_segments`: one 220 kV cable with a core of six solid aluminum segments,
  buried at 1 m depth in the same earth. Its screen is copper wires under a copper tape.
- `three_insulated_sectors`: one 1 kV cable of three aluminum sectors and 30 copper neutral
  wires, buried at 1 m depth in the same earth.
- `three_cores_steel_pipe`: one 36 kV pipe-type cable of three round aluminum cores in a
  steel pipe, buried at 1 m depth in the same earth.

The other seven are systems of single-core cables in an earth of 100 Ω·m, each defined in
the file `problem.jl` of its folder. The last one has two cables, and the others three:

- `cable_30kv_630mm2_trefoil`: 18/30 kV cables with a solid aluminum core and a copper
  screen, in trefoil.
- `cable_30kv_na2xs2y_630mm2_trefoil`: 18/30 kV cables with a stranded aluminum core and a
  screen of copper wires, in trefoil.
- `cable_132kv_630mm2_flathor`: 132 kV cables with a stranded copper core and a screen of
  copper wires, in a row.
- `cable_18kv_1000mm2_trefoil`: 18 kV cables with a stranded aluminum core and a screen of
  copper wires, in trefoil.
- `cable_380kv_2000mm2_flatver`: 380 kV cables with a stranded copper core and a screen of
  copper wires, in a column.
- `cable_220kv_milliken_1x2500_252_trefoil`: 220 kV cables with a core of six segments of
  pressed wires and a screen of copper wires, in trefoil.
- `cable_640kv_2000mm2_bipole`: 640 kV cables with a core of pressed copper wires and a lead
  screen, 1 m apart.

The 132 kV, 18 kV, 380 kV and 640 kV cables have an aluminum tape under the jacket. Each
system is described with the [reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).

The analytical and finite-element formulations are compared on these systems. The deviations
between the two, and those of each earth-return formula on the systems that it treats, are
documented with the [reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).
