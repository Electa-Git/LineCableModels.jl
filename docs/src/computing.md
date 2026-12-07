# Line parameters

```@meta
CurrentModule = LineCableModels
```

A computation of line parameters is composed of a problem, which defines what is computed,
and a formulation, which selects the formulas. The computation is executed by a backend, and
it is invoked by the call `compute(problem, formulation; kw...)` whatever the backend.

## Problem definition

The problem [`LineParametersProblem`](@ref)`(system, earth; temperature, frequencies)` is
defined by the cables of a [`CableSystem`](@ref), the [`EarthModel`](@ref) below the air, the
temperature of the conductors and dielectrics in °C, equal to 20 by default, and the
frequencies of interest in Hz. The frequencies must be positive, finite and sorted in strictly
increasing order. The numbers of the system, the earth, the temperature and the frequencies
are promoted together with `Float64`. The number type `T` of the problem is at least
`Float64`.

## Coaxial formulation

The [`CoaxialFormulation`](@ref) selects one formula for each physical contribution. Each
slot contains a formula of its family, and the corresponding keyword accepts `:id`,
`:id => (key = value, ...)` with the options of the formula, a formula object, or `:default`,
which selects the default formula of the slot. The table below gives the default formula of
each slot and the other formulas that the slot admits.

| Keyword | Family | Default | Also admits | Contribution |
| --- | --- | --- | --- | --- |
| `internal_impedance` | `InternalImpedance` | `:schelkunoff1934` | `:wedepohl1973` | surface impedances of the conductors |
| `insulation_impedance` | `InsulationImpedance` | `:ametani1980` | | magnetic series term of a dielectric interval |
| `insulation_admittance` | `InsulationAdmittance` | `:lossless` | `:lossy` | admittivity of insulator layers |
| `semicon_admittance` | `SemiconAdmittance` | `:lossless` | `:lossy` | admittivity of semicon layers |
| `earth_impedance` | `EarthReturn` | `:martins2026` | `:gary1976`, `:wedepohl1973`, `:saad1996`, `:lucca1994`, `:ametani2009`, `:carson1926`, `:pollaczek1926`, `:papadopoulos2010`, `:wise1934`, `:xue2018` | earth-return impedance |
| `earth_admittance` | `EarthReturn` | `:martins2026` | `:ideal`, `:papadopoulos2010`, `:wise1948`, `:xue2018` | earth-return potential coefficients |
| `shunt` | `Shunt` | `:series` | | potential coefficients inside the cables |
| `resistivity` | `Resistivity` | `:linear` | | resistivity of the conductors at the temperature |
| `earth_properties` | `EarthProperties` | `:constant` | `:alipio2014`, `:cigre2019`, `:datsios2019`, `:longmire1975`, `:messier1985`, `:portela1999`, `:scott1967`, `:visacro1987`, `:visacro2012` | properties of each earth layer |
| `equivalent_earth` | `EarthProperties` | `:bottommost` | `:martins2020`, `:xue2021` | equivalent earth of the layers below the air |
| `modes` | `Modes` | none, `()` | `:chrysochos2014`, `:fan2009`, `:vieira2026`, `:wedepohl1996` | continuation of the modes from one frequency to the next |

An earth slot records one formula per domain of a pair of cables:

- `air`: both cables lie above the interface.
- `earth`: both cables lie below the interface.
- `mixed`: one cable lies above the interface and the other below it.

One selection fills the three domains. With `earth_impedance = (air = :martins2026,)`, each
domain not given is filled with the default of the slot. A formula that treats one domain is
given for that domain, as `earth_impedance = (air = :gary1976, earth = :saad1996, mixed = :lucca1994)`. Formulas of
one identifier in the earth slots must be equal. `:martins2026` obtains the impedance and the
potential coefficients from the same circumferential currents.

The earth-return formulas treat these domains and give these quantities:

| Formula | Domains | Quantities |
| --- | --- | --- |
| `:martins2026` | air, earth, mixed | `Zg`, `Pg` |
| `:ideal` | air, earth, mixed | `Pg`, zero for a pair in the earth or across the interface |
| `:carson1926`, `:gary1976`, `:wise1934` | air | `Zg` |
| `:wise1948` | air | `Pg` |
| `:pollaczek1926` | earth, mixed | `Zg` |
| `:saad1996`, `:wedepohl1973` | earth | `Zg` |
| `:papadopoulos2010`, `:xue2018` | earth | `Zg`, `Pg` |
| `:ametani2009`, `:lucca1994` | mixed | `Zg` |

A computation refuses a formula placed in a domain that it does not treat when the system has
a pair in that domain. So `earth_impedance = :carson1926` computes an overhead system, and a
computation on a buried system refuses it. The remaining keywords are the options of the formulation:

| Option | Default | Meaning |
| --- | --- | --- |
| `bundle` | `true` | merge the conductors that share a positive connection index |
| `kron` | `true` | remove the conductors of connection index zero by [`eliminate!`](@ref) |
| `transposition` | `false` | apply the ideal cyclic transposition |

A formula declares the range of each quantity that it applies to: `:carson1926` applies to an
earth of relative permeability 1. A computation with a value outside a range warns once for
each formula and quantity, and proceeds.

The formulas `:martins2026`, `:martins2024`, `:xue2018` and `:pettersson1999` depend on the
longitudinal wavenumber Γ of the fields along the line, in 1/m. The prescribed wavenumber is
their option `Γ`. A number prescribes the same wavenumber at every frequency, as in
`earth_impedance = :martins2026 => (Γ = 1e-3im,)` with the same formula in `earth_admittance`.
A medium, written as the
[`EarthLayer`](@ref) of its resistivity, relative permittivity and relative permeability, gives
its propagation constant at each frequency. `Γ = EarthLayer(Inf, 1.0, 1.0)` is the wavenumber
of the air, `jω/c`.

The earth formulas of one formulation prescribe the same wavenumber. Where none prescribes one,
the computation uses `Γ = 0`. With a formula in the slot `modes`, the computation solves the
`Γ` of each mode instead, as described in [Results](@ref).

Cores inside a pipe are close to each other and to its wall. The field around each core then
varies around its axis, and harmonic orders above 0 describe that variation. In the formulas
that compute harmonic orders, the option `order` is the highest order, 0 by default. The
impedances are computed at the order of `internal_impedance` and of `insulation_impedance`,
which are equal. The potential coefficients are computed at the order of `shunt`, whose series
converges more slowly:

```julia
CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,),
    insulation_impedance = :ametani1980 => (order = 20,), shunt = :series => (order = 40,))
```

The formula `:wedepohl1973` computes at order 0 alone and has no option `order`. The harmonic
orders apply to the interior of a bore alone. Between separate cables, such as three single
cores in trefoil, the earth formulas represent each cable by a current on its axis. This
representation omits the proximity effect between the cables at every order.

The current and the charge of each conductor are then symmetric about its axis. The
finite-element formulation computes how they crowd toward the other conductors and toward the
earth. Its results depart further from the coaxial ones as the frequency rises. They also depart
further as the radius grows relative to the spacing and to the height or depth. The table gives
the largest departure for a pair of bare copper conductors 1 m apart. Both formulations compute
the overhead pairs at 1 kHz and 100 MHz, and the buried pair at each decade from 0.1 Hz to
100 MHz.

| Pair | Radius | Spacing over radius | Largest departure, at 100 MHz |
| --- | --- | --- | --- |
| 1 m above an earth of 100 Ω·m | 4.25 cm | 23.5 | 0.45 % of an entry of `Z` or `Y` |
| 1 m above an earth of 100 Ω·m | 8.5 cm | 11.8 | 2.0 % of an entry of `Z` or `Y` |
| 1 m deep in an earth of 1000 Ω·m, relative permittivity 10 | 8.5 cm | 11.8 | 3.70 % in `Y` and 2.81 % in `Z`, as the relative errors of [Finite element solver](fem.md#Accuracy) |

The macro [`@formulation`](@ref) writes a formulation as a block, one keyword per line, and the
tags [`@air`](@ref), [`@earth`](@ref) and [`@mixed`](@ref) write a selection per domain. The macro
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

For a layered earth, the slot `earth_properties` selects the law of the layers and
`equivalent_earth` the model of the equivalent earth, as described in
[Earth return](theory/earth.md). Here the air lies over a layer 5 m thick and a semi-infinite
layer:

```@example computing
earth = EarthModel((EarthLayer(Inf, 1.0, 1.0), EarthLayer(100.0, 10.0, 1.0, 5.0),
    EarthLayer(1000.0, 10.0, 1.0)))
layered = CoaxialFormulation(earth_properties = :alipio2014,
    equivalent_earth = :martins2020)
nothing # hide
```

The formulas are described in the theory pages [Matrix formulation](theory/matrix.md),
[Conductors](theory/conductors.md), [Dielectrics](theory/dielectrics.md) and
[Earth return](theory/earth.md).

## Computation

The call `compute(problem, formulation; kw...)` runs the default backend of the formulation
type, given by the trait [`backend`](@ref): [`LCMBackend`](@ref), the analytical
computation of this package, for [`CoaxialFormulation`](@ref), and [`GmshBackend`](@ref) for
[`FEM`](@ref). Another backend is selected by passing it as the first argument,
`compute(backend, problem, formulation; kw...)`. The keywords are the computation options of
the backend, and [`LCMBackend`](@ref) has one option, `trace`, equal to `false` by default.

At each frequency `f`, with `s = j2πf`, the computation of [`LCMBackend`](@ref) consists of
the following steps:

1. Evaluation of the material laws, which give the resistivity of each conductor at the
   operating temperature, the admittivity of each dielectric layer and the properties of the
   air and the earth.
2. Computation of the surface impedances of the conductors and of the magnetic terms of the
   dielectric intervals, which are assembled by the loop recursion into the impedance matrix
   inside the cables, `Zin`.
3. Computation of the potential coefficients inside the cables, `Pin`, by the series
   combination of their layers.
4. Computation of the earth-return impedance `Zg` and potential coefficients `Pg` of the
   cables, from their outer surfaces.
5. Addition of the entries of `Zg` and `Pg` for each pair of cables, including each cable
   with itself, to every pair of their conductors.
6. Bundle and Kron reductions of the impedance and potential matrices.
7. Computation of the admittance `Y = s P⁻¹` from the reduced potential matrix `P`.
8. Ideal transposition of `Z` and `Y`, when `transposition` is `true`.

The same steps are given in the docstring of `solve!`, in the
[Matrix formulation](theory/matrix.md) page.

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
system and `terminal` is the name of the terminal. The label of a bundle joins the labels of
its terminals with `+`.

With `trace = true`, the trace contains six arrays, each with one slice per frequency. `Z`
in Ω/m and `P` in m/F are the matrices per conductor before the bundle and Kron reductions.
`Zin` in Ω/m and `Pin` in m/F are the matrices inside the cables, per conductor. `Zg` in Ω/m
and `Pg` in m/F are the matrices of the earth return, per cable. [`GmshBackend`](@ref) stores
`Z` and `P` alone. With `trace = false`, the six arrays are empty.

With a formula in the slot `modes`, the result is a [`PropagationParameters`](@ref) object,
which describes the line by its modes:

| Field | Meaning | Unit |
| --- | --- | --- |
| `parameters` | the `LineParameters` at the frequencies where the modes form them | |
| `frequencies` | frequencies of interest | Hz |
| `roots` | the modes, with `Γ` (1/m) by mode and frequency and `Ti` by conductor, mode and frequency | |
| `Yc` | characteristic admittance by row, column and frequency of `parameters` | S |
| `H` | propagation of the currents over the length, by row, column and frequency of `parameters` | |

The prescription of the earth formulas sets the modal condition. Under a prescribed `Γ`, `Z`
and `Y` are evaluated at that `Γ` at each frequency, and the modes are the eigenpairs of `Y Z`.
Where the formulas prescribe none, the modal equation is solved for the `Γ` of each mode. The
solved modes then give `Z` and `Y` wherever they form a pair, and `parameters` omits the other
frequencies. At those frequencies, `roots` stores the roots that the search found. An entry is
NaN where its search did not find a root. The finite-element formulation has the slot `modes`
too, and its own option `Γ` prescribes the wavenumber in the same way.

Where the loop solves `Γ`, the slot admits `:fan2009`, which matches eigenpairs by their
vectors. The other three formulas continue eigenvalues of `Y Z` and apply to a prescribed `Γ`
alone. A computation that solves `Γ` refuses them before it runs.

`roots` contains the modes of the line, one per conductor, and `Yc`, `H`, [`alpha`](@ref),
[`beta`](@ref) and [`velocity`](@ref) are computed from them. The page
[Matrix formulation](theory/matrix.md) describes the modes.

The current of the pair that the solved modes form is a sum of the currents of the modes. The
current of the line also has a part that flows in the field of the air and of the earth,
outside the modes. That part grows where the root of a mode lies near the propagation constant
of the air or of the earth. There the pair departs from the line.

The table compares the two currents on an infinite line of two copper conductors 1 m apart.
The conductors have a radius of 1 cm or 8.5 cm, and the earth a resistivity of 0.1 Ω·m to
1000 Ω·m. A series source at one point excites one mode alone. The departure is the relative
difference of the two currents in amplitude and phase. It is the larger of its values at one
and at two attenuation lengths of the mode. Each cell gives the median and the largest
departure in its band.

| Mode | 0.1 Hz to 100 kHz | 1 MHz to 10 MHz | 100 MHz |
| --- | --- | --- | --- |
| a conductor above the earth | 2.1e-10, 1.5e-3 | 3.1e-3, 0.84 | 0.55, 33 |
| a coated conductor in the earth | 4.8e-9, 0.016 | 0.049, 0.31 | 0.20, 1.2 |
| a bare conductor in the earth, without net current | 3.6e-6, 0.20 | 0.023, 0.80 | 0.13, 0.80 |
| a bare conductor in the earth, with net current | 0.045, 0.66 | 0.28, 0.92 | 0.59, 0.99 |

The mode with net current of a bare conductor in the earth departs by at least 0.019 at every
frequency.

Along the line, the radiation of a source of finite length decays algebraically and eventually
dominates its field [Kuester1978](@cite). The discrete modes give the current of the
conductors at low frequency [Bridges1988](@cite). At higher frequencies the current also
includes the other parts of the spectrum. At 100 MHz the current of a wire 0.125 λ above the earth has
four parts of comparable size [Olsen1976](@cite). Two of them nearly cancel in phase.

A mode whose root lies close to the branch point of the air is a mode of guided radiation
[Olsen2000](@cite). As the height grows, its root approaches that branch point and is no longer
a pole in the limit [Olsen1978](@cite). For the band from 1 MHz to 10 MHz, these references give
criteria of validity alone.

Pawlik studies a bare wire 1.2 m deep in an earth of 50 Ω·m [Pawlik2021](@cite). At 100 Hz the
line mode is within 5 % of the total current up to 65 m from the source. It is within 10 % up
to 750 m. At 100 kHz the total current includes the other parts of the spectrum at every distance.
These figures compare magnitudes, whereas the table compares amplitude and phase.

For a bare cable, the root of the discrete mode approaches the branch point of the earth as the
depth grows [Bridges1992](@cite). For a bare conductor in the earth, the continuous spectrum is
part of the current at every frequency [Pawlik2020](@cite). Theethayi and coworkers excite bare
wires 2 m deep with a pulse [Theethayi2008](@cite). On wires of 200 m and 600 m, the currents of
the line model and of a full-wave model differ little. On a wire of 40 m the line model gives a
current 30 % larger.

For a covered conductor in the same earth, the line mode is within 2 % up to 1.3 km at 1 MHz
[Pawlik2021](@cite). At 100 MHz it is valid up to 4.2 m from the source. For
an insulated conductor, the continuous spectrum is part of the current at high frequencies
[Pawlik2020](@cite). Away from the source, the discrete mode of an insulated cable gives most of
its current [Bridges1995](@cite), [Bridges1992](@cite). No reference studies the mode without
net current of a bare pair alone.

A bare conductor in the earth at low frequency is a case where the solved modes do not form a
pair. Its current flows out radially along the line. The current of a mode with net current returns
through remote earth, and its decay rate changes along the line. Its root is then not a propagation constant of the line.

At that root, the imaginary part of `Γ²` over the square of the propagation constant of the
earth is below −2.5. A mode
without net current, such as the odd mode of a symmetric pair, keeps its field between the
conductors and stays a mode. The method of `solve!` on the solved
modes states the test.

[`LCMBackend`](@ref) reads four controls of the loop. They are options of a formulation with
modes, and a computation without modes refuses them as unknown options:

- `max_evals`: the largest number of evaluations of the modal matrix in one search,
- `rtol`: the largest relative distance of a solved `Γ²` from its root, and the largest
  relative residual of an accepted mode,
- `step_rtol`: the largest distance of a mode from its predictor in an accepted step,
- `max_halvings`: the largest number of halvings of the step of a mode.

The distance of a solved `Γ²` from its root is relative to its distance from the nearer of the
`γ²` of the air and of the earth.

With `trace = true`, the field `trace` of the record stores the steps of the loop by mode and
frequency: `relative_step`, `evaluations`, `halvings` and `accepted`.

At a frequency of `parameters`, [`alpha`](@ref) returns the attenuation constant of each
mode, [`beta`](@ref) its phase constant and [`velocity`](@ref) its phase velocity. At any
other frequency, they return those parts of the root.

## Options

The options of each owner are declared by [`defaults`](@ref), where the owner is a formula or
a formulation type for [`FormulationOptions`](@ref), and a backend type for
[`ComputationOptions`](@ref). The record of options is built once, from the defaults and the
keywords given. An unknown key throws an `ArgumentError`. Each value is converted to the type
of its default, and the record is checked by [`validate`](@ref). The defaults of the coaxial
formulation are:

```@example computing
LineCableModels.defaults(CoaxialFormulation)
```

## Reference systems

The test suite includes eighteen reference systems, whose line parameters computed by the
analytical and finite-element formulations are stored in `test/references/`. The file
`test/references/problems.jl` defines eleven of them:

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
  buried at 1 m depth in the same earth.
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

The 132 kV, 18 kV, 380 kV and 640 kV cables have an aluminum tape under the jacket. The README of `test/references/`
describes each system.

The validation consists of comparing the analytical and finite-element formulations on these
systems. The analytical results of the package agree with the reference values of `Z`, `Y`,
`Zin`, `Pin`, `Zg` and `Pg` within 1e-12 of the largest diagonal entry at each frequency.
The finite-element results are compared with the
analytical ones by means of the relative errors defined in [Finite element solver](fem.md#Accuracy),
at an accuracy level of 1 %. For each earth-return formula, the README of `test/references/`
gives its stored results on the systems that it treats and their deviation from those of
`:martins2026`.
