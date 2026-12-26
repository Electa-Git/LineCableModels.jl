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
| `earth_properties` | `EarthProperties` | `:constant` | `:alipio2014`, `:cigre2019`, `:datsios2019`, `:longmire1975`, `:messier1985`, `:portela1999`, `:scott1967`, `:visacro1987`, `:visacro2012` | properties of each earth layer |
| `equivalent_earth` | `EquivalentEarth` | `:bottommost` | `:martins2020`, `:xue2021` | equivalent earth of the layers below the air |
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
For a medium, written as the [`EarthLayer`](@ref) of its resistivity, relative permittivity and
relative permeability, the wavenumber is its propagation constant at each frequency. `Γ = EarthLayer(Inf, 1.0, 1.0)` is the wavenumber
of the air, `jω/c`.

The same wavenumber is prescribed for the earth formulas of one formulation. Where none is
prescribed, the computation uses `Γ = 0`. With a formula in the slot `modes`, the computation
solves the modal equation for the `Γ` of each mode instead, as described in [Results](@ref).

Cores inside a pipe are close to each other and to its wall. The field around each core then
varies around its axis, and that variation is described by harmonic orders above 0. In the
formulas with harmonic orders, the option `order` is the highest order, 0 by default. The
impedances are computed at the order of `internal_impedance` and of `insulation_impedance`,
which are equal. The potential coefficients are computed at the order of `shunt`, whose series
converges more slowly:

```julia
CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,),
    insulation_impedance = :ametani1980 => (order = 20,), shunt = :series => (order = 40,))
```

The formula `:wedepohl1973` is limited to order 0 and has no option `order`. The harmonic
orders apply to the interior of a cable alone. The earth-return impedances have the current of
each outermost metal on its axis: the screen of a single-core cable, or each core of a
three-core cable without metal around the cores. The earth-return potential coefficients have
the charge of each cable on its axis. The proximity effect between separate cables, such as
three single cores in trefoil, is omitted at every order.

The current and the charge of each conductor are then symmetric about its axis. Their crowding
toward the other conductors and toward the earth is computed by the finite-element formulation.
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

For a layered earth, the law of the layers is selected in the slot `earth_properties` and the
model of the equivalent earth in `equivalent_earth`, as described in
[Earth properties](theory/earth-properties.md). Here the air lies over a layer 5 m thick and a semi-infinite
layer:

```@example computing
earth = EarthModel((EarthLayer(Inf, 1.0, 1.0), EarthLayer(100.0, 10.0, 1.0, 5.0),
    EarthLayer(1000.0, 10.0, 1.0)))
layered = CoaxialFormulation(earth_properties = :alipio2014,
    equivalent_earth = :martins2020)
nothing # hide
```

The formulas are described in the theory pages [Matrix formulation](theory/matrix.md),
[Conductors](theory/conductors.md), [Dielectrics](theory/dielectrics.md),
[Earth return](theory/earth.md) and [Earth properties](theory/earth-properties.md).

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

1. Evaluation of the material laws for the resistivity of each conductor at the operating
   temperature, the admittivity of each dielectric layer and the properties of the air and the
   earth.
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

The modal condition depends on the wavenumber prescribed in the earth formulas. Under a
prescribed `Γ`, `Z` and `Y` are evaluated at that `Γ` at each frequency, and the modes are the
eigenpairs of `Y Z`. Where no wavenumber is prescribed, the modal equation is solved for the
`Γ` of each mode. `Z` and `Y` are then computed from the solved modes wherever these form a
pair, and the other frequencies are omitted from `parameters`. At those frequencies, `roots` stores the roots that the search found. An entry is
NaN where its search did not find a root. The finite-element formulation has the slot `modes`
too, and the wavenumber is prescribed by its own option `Γ` in the same way.

Where `Γ` is solved by the loop, `:fan2009` is the one formula of the slot, and its eigenpairs
are matched by their vectors. In the other three formulas, the eigenvalues of `Y Z` are
continued, and these formulas apply to a prescribed `Γ` alone. A computation that solves `Γ` refuses them before it runs.

`roots` contains the modes of the line, one per conductor, and `Yc`, `H`, [`alpha`](@ref),
[`beta`](@ref) and [`velocity`](@ref) are computed from them. The modes are described in
[Matrix formulation](theory/matrix.md).

The current of the pair formed by the solved modes is a sum of the currents of the modes. The
current of the line also has a part that flows in the field of the air and of the earth,
outside the modes. That part grows where the root of a mode lies near the propagation constant
of the air or of the earth. There the pair differs from the line.

On an infinite line of two conductors excited at one point by a series source, the relative
difference between the current of the pair and the current of the line grows with the frequency.
For the mode with net current of a bare conductor in the earth, it does not vanish at any
frequency.

Along the line, the radiation of a source of finite length decays algebraically and eventually
dominates its field [Kuester1978](@cite). At low frequency, the current of the conductors is
given by the discrete modes [Bridges1988](@cite). At higher frequencies the current also
includes the other parts of the spectrum. At 100 MHz the current of a wire 0.125 λ above the earth has
four parts of comparable size [Olsen1976](@cite). Two of them nearly cancel in phase.

A mode whose root lies close to the branch point of the air is a mode of guided radiation
[Olsen2000](@cite). As the height grows, its root approaches that branch point and is no longer
a pole in the limit [Olsen1978](@cite). For the band from 1 MHz to 10 MHz, only criteria of
validity are available in these references.

Pawlik studies a bare wire 1.2 m deep in an earth of 50 Ω·m [Pawlik2021](@cite). At 100 Hz the
line mode is within 5 % of the total current up to 65 m from the source. It is within 10 % up
to 750 m. At 100 kHz the total current includes the other parts of the spectrum at every
distance. These figures are ratios of magnitudes.

For a bare cable, the root of the discrete mode approaches the branch point of the earth as the
depth grows [Bridges1992](@cite). For a bare conductor in the earth, the continuous spectrum is
part of the current at every frequency [Pawlik2020](@cite). Theethayi and coworkers excite bare
wires 2 m deep with a pulse [Theethayi2008](@cite). On wires of 200 m and 600 m, the currents of
the line model and of a full-wave model differ little. On a wire of 40 m the current of the
line model is 30 % larger.

For a covered conductor in the same earth, the line mode is within 2 % up to 1.3 km at 1 MHz
[Pawlik2021](@cite). At 100 MHz it is valid up to 4.2 m from the source. For
an insulated conductor, the continuous spectrum is part of the current at high frequencies
[Pawlik2020](@cite). Away from the source, most of the current of an insulated cable is that of
its discrete mode [Bridges1995](@cite), [Bridges1992](@cite). The mode without net current of a
bare pair alone is studied in none of these references.

A bare conductor in the earth at low frequency is a case where the solved modes do not form a
pair. Its current flows out radially along the line. The current of a mode with net current returns
through remote earth, and its decay rate changes along the line. Its root is then not a propagation constant of the line.

At that root, the imaginary part of `Γ²` over the square of the propagation constant of the
earth is below −2.5. A mode
without net current, such as the odd mode of a symmetric pair, is a mode of the line, with its
field confined between the conductors. The test is stated in the docstring of `phase!`.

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

## Reference systems

The test suite includes eighteen reference systems, whose line parameters computed by the
analytical and finite-element formulations are stored in `test/references/`. Eleven of them
are defined in the file `test/references/problems.jl`:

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

The analytical and finite-element formulations are compared on these systems. The results of
each formulation, and those of each earth-return formula on the systems that it treats, are
documented with the [reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).
