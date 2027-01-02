# Line models

```@meta
CurrentModule = LineCableModels.Engine
```

In the study of a network, a line or a cable is an element between two nodes. Its voltages and
currents are required at the two ends only, and the series impedance and the shunt admittance per
unit length have to be combined with the length of the line. The sheaths of a cable are grounded at
some points of the route and exchanged between the phases at others, and the phases of an overhead line
are transposed. These connections are made at the ends and at the joints, and they determine the
current in the sheaths and the losses of the line. A line model is the combination of the parameters
per unit length, the lengths and the connections. The module `LineModels` derives it from the
[`LineParameters`](@ref) of the line.

The parameters per unit length depend neither on the length nor on the connections, and one computation
gives the models of all cables with the same design and laying. The sheaths are conductors of the
line, with a connection index of their own in the [`CableSystem`](@ref LineCableModels.DataModel.CableSystem):

```julia
line = compute(problem, CoaxialFormulation())       # cores and sheaths as conductors
circuits = [ExactPi(bothends(line, line_length, :sheath)) for line_length in (0.8e3, 3.5e3, 12.0e3)]
```

## Transmission line between two ends

Let ``\mathbf V_1`` and ``\mathbf I_1`` be the voltages and currents at the first end of a uniform line
of length ``\ell``, and ``\mathbf V_2`` and ``\mathbf I_2`` those at the last end, with all currents
positive into the line. Integrating the transmission-line equations of the
[matrix formulation](matrix.md) over the length gives

```math
\begin{bmatrix} \mathbf V_1 \\ \mathbf I_1 \end{bmatrix} =
\exp\left(\ell \begin{bmatrix} 0 & \mathbf Z \\ \mathbf Y & 0 \end{bmatrix}\right)
\begin{bmatrix} \mathbf V_2 \\ -\mathbf I_2 \end{bmatrix},
```

where ``\mathbf Z`` is the series impedance, in Ω/m, and ``\mathbf Y`` is the shunt admittance, in
S/m. With ``\mathbf X^2 = \ell^2 \, \mathbf Z \mathbf Y``, the first row is

```math
\mathbf V_1 = \cosh \mathbf X \, \mathbf V_2 -
\ell \, \frac{\sinh \mathbf X}{\mathbf X} \, \mathbf Z \, \mathbf I_2.
```

Both functions are power series in ``\mathbf X^2``, and the square root of the matrix is not
required.

## Exact π circuit

The π circuit has a series admittance ``\mathbf Y_\mathrm{series}`` between the two ends and a
shunt admittance ``\mathbf Y_\mathrm{shunt}`` at each end:

```math
\mathbf I_1 = \mathbf Y_\mathrm{shunt} \mathbf V_1 +
\mathbf Y_\mathrm{series} \left(\mathbf V_1 - \mathbf V_2\right).
```

The current through the series element is also
``\mathbf Y_\mathrm{shunt} \mathbf V_2 - \mathbf I_2``. The voltages therefore satisfy

```math
\mathbf V_1 = \left(\mathbf I + \mathbf Y_\mathrm{series}^{-1} \mathbf Y_\mathrm{shunt}\right)
\mathbf V_2 - \mathbf Y_\mathrm{series}^{-1} \mathbf I_2,
```

where ``\mathbf I`` without a subscript is the identity matrix. Equating the two expressions of
``\mathbf V_1`` yields the exact, or equivalent, π circuit [Dommel1996](@cite):

```math
\mathbf Y_\mathrm{series}^{-1} = \ell \, \frac{\sinh \mathbf X}{\mathbf X} \, \mathbf Z, \qquad
\mathbf Y_\mathrm{shunt} =
\frac{\ell}{2} \, \mathbf Y \, \frac{\tanh(\mathbf X / 2)}{\mathbf X / 2}.
```

The circuit is exact at the frequency of its parameters and differs at each frequency.

The series impedance ``\mathbf Y_\mathrm{series}^{-1}`` increases with the attenuation of the modes
over the line, and the series admittance decreases. On a long line with modes of unlike attenuation,
such as that between a core and its sheath and that between the sheath and the earth, the entries of
the series impedance are those of the most attenuated mode. The admittances contain the modes of
low attenuation, and the circuit is therefore stored by its admittances.

## Nominal π circuit

For a line much shorter than the wavelength, the two fractions in ``\mathbf X`` are close to the
identity matrix. The nominal π circuit is this limit, with the total series impedance and one half of
the total shunt admittance at each end [Dommel1996](@cite):

```math
\mathbf Y_\mathrm{series}^{-1} = \ell \, \mathbf Z, \qquad
\mathbf Y_\mathrm{shunt} = \frac{\ell}{2} \, \mathbf Y.
```

The wavelength in a cable is shorter than on an overhead line, because of the permittivity of the
insulation, and the nominal circuit applies to shorter lengths [Dommel1996](@cite).

## Sections and joints

A route is a sequence of sections, each with its line parameters, its length and the nodes to which
its conductors are connected at its two ends. The conductors with the same node at a joint are
connected. The node 0 is the earth, and the voltage of a conductor connected to it is zero. The
current of a conductor at an open end is zero.

Let ``\mathbf P_s`` and ``\mathbf Q_s`` be the incidence matrices of section ``s`` at its first and at
its last end. They have one row per conductor and one column per node, and an entry of one where the
conductor is connected to the node. The row of a grounded conductor is zero. The voltages of the
conductors are ``\mathbf P_s \mathbf V`` and ``\mathbf Q_s \mathbf V``, and the currents of the
section into the nodes at its two ends are

```math
\begin{bmatrix}
\mathbf P_s^\mathsf{T} (\mathbf Y_\mathrm{series} + \mathbf Y_\mathrm{shunt}) \mathbf P_s &
-\mathbf P_s^\mathsf{T} \mathbf Y_\mathrm{series} \mathbf Q_s \\
-\mathbf Q_s^\mathsf{T} \mathbf Y_\mathrm{series} \mathbf P_s &
\mathbf Q_s^\mathsf{T} (\mathbf Y_\mathrm{series} + \mathbf Y_\mathrm{shunt}) \mathbf Q_s
\end{bmatrix}
\begin{bmatrix} \mathbf V_s \\ \mathbf V_{s+1} \end{bmatrix},
```

where ``\mathbf Y_\mathrm{series}`` and ``\mathbf Y_\mathrm{shunt}`` are the admittances of the π circuit
of the section, and ``\mathbf V_s`` and ``\mathbf V_{s+1}`` are the voltages of the nodes at its two ends.
The nodal admittance matrix of the route is the sum of those of its sections. No external current is
applied at a joint or at an open node. Denoting these nodes by ``e`` and the nodes present at both ends
of the route by ``r``, elimination of the former gives

```math
\mathbf Y_{rr} - \mathbf Y_{re} \mathbf Y_{ee}^{-1} \mathbf Y_{er} =
\begin{bmatrix} \mathbf Y_{11} & \mathbf Y_{12} \\ \mathbf Y_{21} & \mathbf Y_{22} \end{bmatrix},
```

with the blocks of the first and the last end. The π circuit of the route is

```math
\begin{aligned}
\mathbf Y_{\mathrm{series},1} &= -\mathbf Y_{12}, &
\mathbf Y_{\mathrm{shunt},1} &= \mathbf Y_{11} + \mathbf Y_{12}, \\
\mathbf Y_{\mathrm{series},2} &= -\mathbf Y_{21}, &
\mathbf Y_{\mathrm{shunt},2} &= \mathbf Y_{22} + \mathbf Y_{21},
\end{aligned}
```

and the currents at the two ends are

```math
\begin{aligned}
\mathbf I_1 &= \mathbf Y_{\mathrm{shunt},1} \mathbf V_1 +
\mathbf Y_{\mathrm{series},1} \left(\mathbf V_1 - \mathbf V_2\right), \\
\mathbf I_2 &= \mathbf Y_{\mathrm{shunt},2} \mathbf V_2 +
\mathbf Y_{\mathrm{series},2} \left(\mathbf V_2 - \mathbf V_1\right).
\end{aligned}
```

By reciprocity ``\mathbf Y_{\mathrm{series},2} = \mathbf Y_{\mathrm{series},1}^\mathsf{T}``. For a
uniform line, the series admittance is symmetric and the admittances of the two ends are equal. The
order of the sections in a route is a cause of asymmetry. In a cross-bonded cable, the sheath around a
phase at the first end lies around another phase at the last end.

A section is given by its line parameters, its length and the nodes of its conductors. The following
route is a cable of 3 km with sheaths grounded at its two ends, followed by an overhead line of 9 km. The
three conductors of the overhead line are connected to the cores, which are the rows 1, 3 and 5 of the
cable:

```julia
route = [bothends(cable, 3e3, :sheath); Section(overhead, 9e3, [1, 3, 5])]
circuit = ExactPi(route)
```

## Bonding of the sheaths

The voltage induced along a sheath is proportional to the current of the cores and to the length
between two grounded points. The bonding of the sheaths determines the current that this voltage
drives [CIGRE2020](@cite). A route with each of the usual bonding arrangements is obtained by one
function, where the conductors are given by the name of their terminal:

| Bonding | Sheaths at the ends of the route | Sheaths at the joints | Route |
| --- | --- | --- | --- |
| Solid | grounded at both | continuous | `bothends(line, 1500, :sheath)` |
| Single-point | grounded at one, open at the other | continuous | `singlepoint(line, 500, :sheath)` |
| Cross-bonding | grounded at both | exchanged | `crossbonded(line, (500, 500, 500), :sheath)` |

In solid bonding, a current flows in the sheaths in the direction opposite to that of the cores. The
losses increase, and the series reactance decreases. In single-point bonding, the circuit of the
sheaths is open. The return current of a fault then flows in the earth, or in an earth continuity
conductor grounded at both ends.

In cross-bonding, each sheath circuit lies around a different phase in each of three minor sections. For a
balanced current in the cores and three minor sections of equal length, the sum of the three induced voltages is small, and
so is the current in the sheaths. The exchange at a joint is a permutation of the nodes, the rotation
matrix of [Nagaoka1983](@cite). For the cores as nodes 1, 3 and 5 and the sheaths as nodes 2, 4 and 6,
the nodes of the sheaths of the three cables are:

| Minor section | First end | Last end |
| --- | --- | --- |
| 1 | 0, 0, 0 | 2, 4, 6 |
| 2 | 6, 2, 4 | 6, 2, 4 |
| 3 | 4, 6, 2 | 0, 0, 0 |

The three minor sections are a major section. In sectionalized cross-bonding, the sheaths are grounded at
the ends of each major section. In continuous cross-bonding, they are grounded at the ends of the route
only [CIGRE2020](@cite):

```julia
sectionalized = repeat(crossbonded(line, (480, 510, 495), :sheath), 8)
continuous = crossbonded(line, repeat([480, 510, 495], 8), :sheath)
```

The voltage of a sheath is zero at its grounded points, and it varies between them. A route in which the
sheaths are grounded at each joint, or the shield wire of an overhead line at each tower, is the
repetition of a section with two grounded ends:

```julia
route = repeat(bothends(overhead, 400, :shield), 30)
```

## Transposition

The couplings between the phases of a line depend on their positions. In a transposed line the phases
are exchanged at the joints, and after as many sections of equal length as phases, each phase has
occupied each position. For sections much shorter than the wavelength, the couplings between the phases of
the route are then equal:

```julia
route = transposed(line, (40e3, 40e3, 40e3), :phase)
```

The transposition of cables is combined with the bonding of their sheaths [CIGRE2020](@cite). In
`transposed(route, :core)` the cores are exchanged and the sheaths keep their positions. The exchange is
in the direction opposite to that of `crossbonded`, and in a route with both each sheath circuit lies
around a different phase in each of three sections:

```julia
major = transposed(crossbonded(line, (500, 500, 500), :sheath), :core)
```

For more than three conductors, such as the six phases of a double circuit, the phases of each circuit
are given by their positions. The order of the second circuit in the following route is reversed, and its
phases are exchanged in the opposite direction:

```julia
route = transposed(line, (40e3, 40e3, 40e3), :phase, [[1, 2, 3], [6, 5, 4]])
```

The currents in the sheaths depend on where they are grounded. With the cores exchanged and the sheaths
grounded at the two ends of the three sections, the voltages that the phase currents induce in a sheath
cancel over the three, as in a cross-bonded cable. With the sheaths grounded at every joint, a current
flows in each sheath of each section:

```julia
route = transposed(repeat(bothends(line, 500, :sheath), 3), :core)
```

An ideal transposition replaces the ``\mathbf Z`` and the ``\mathbf Y`` of the phases by their means over
the cyclic permutations of the phases. In symmetrical components, the means have the diagonal entries of
``\mathbf Z`` and ``\mathbf Y`` themselves, and no couplings between the sequences. The impedance of the
positive sequence of an ideally transposed line is then the entry ``(2, 2)`` of the untransposed line, as
returned by [`fortescue`](@ref LineModels.fortescue) for its [`NominalPi`](@ref LineModels.NominalPi).

## Symmetrical components

The symmetrical components of a circuit of ``n`` phases are obtained by a transformation that is the
same for all lines and all frequencies [Fortescue1918](@cite). For three phases, its matrix is

```math
\mathbf T = \frac{1}{\sqrt 3}
\begin{bmatrix} 1 & 1 & 1 \\ 1 & a^2 & a \\ 1 & a & a^2 \end{bmatrix},
\qquad a = e^{\mathrm{j} 2 \pi / 3},
```

and the columns are the zero, the positive and the negative sequence. The matrix is unitary, and an
admittance of the π circuit becomes

```math
\mathbf Y_{012} = \mathbf T^\mathsf{H} \mathbf Y \mathbf T.
```

The transformation applies to any line, and the entries off the diagonal are the couplings between
the sequences. For equal couplings between the phases, the admittances are circulant matrices, and the
columns of ``\mathbf T`` are their eigenvectors. The sequences are then uncoupled.

The transformation of a line model is computed by [`fortescue`](@ref LineModels.fortescue). For more than
three phases, the phases of each circuit are given. The matrix then has one block per circuit, and the
couplings between the circuits are retained:

```julia
circuit = ExactPi(bothends(line, 12e3, :sheath))
sequences = fortescue(circuit)                          # one circuit
sequences = fortescue(circuit, [[1, 2, 3], [4, 5, 6]])  # two circuits
```

The third column of ``\mathbf T`` is the complex conjugate of the second. By reciprocity, the series
admittance of the positive sequence at the last end is therefore that of the negative sequence at the
first. The two are equal for a uniform line, and differ in a cross-bonded cable.

## Elements of the circuit

A program for balanced networks represents a cable by the resistance and the reactance of one
sequence between its two ends, and by the conductance and the susceptance at each end. The former are the
real and the imaginary parts of the series impedances ``\mathbf Y_{\mathrm{series},1}^{-1}`` and
``\mathbf Y_{\mathrm{series},2}^{-1}``, and the latter those of the shunt admittances
``\mathbf Y_{\mathrm{shunt},1}`` and ``\mathbf Y_{\mathrm{shunt},2}``. Each function returns the
matrices of the first and of the last end:

```julia
sequences = fortescue(ExactPi(bothends(line, 12e3, :sheath)))
impedance(sequences).first[2, 2, :]      # R + jX of the positive sequence [Ω]
resistance(sequences).first[2, 2, :]     # R [Ω]
reactance(sequences).first[2, 2, :]      # X [Ω]
admittance(sequences).first[2, 2, :]     # G + jB at the first end [S]
conductance(sequences).first[2, 2, :]    # G [S]
susceptance(sequences).last[2, 2, :]     # B at the last end [S]
```

The series impedance is the inverse of the whole matrix. On an untransposed line, the inverse of
the entry ``(2, 2)`` of ``\mathbf Y_{\mathrm{series},1}`` alone is the impedance of the positive sequence
with the other sequences short-circuited, and differs from that of the positive sequence with no
current in the others.

The branches of a harmonic study in HarmonicPowerModels.jl are obtained from these elements, as
described in [Harmonic studies](../harmonics.md), and so is a line of a network in PowerDynamics.jl, as
described in [Power-system dynamics](../dynamics.md).

The elements per unit length are those of `NominalPi(line; line_length = 1)`, with one half of the shunt
admittance at each end. With grounded sheaths, they are those of `NominalPi(bothends(line, 1, :sheath))`.

## Types and functions

```@docs
LineModels
```

```@autodocs
Modules = [LineModels]
Order = [:type, :function]
```

[Back to Contents](contents.md)
