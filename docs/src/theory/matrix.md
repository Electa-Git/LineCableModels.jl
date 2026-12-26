# Matrix formulation of line and cable parameters

Line and cable parameters are calculated by assembling the per-unit-length series-impedance matrix ``\mathbf Z`` and shunt-admittance matrix ``\mathbf Y``. These matrices contain the conductor self and mutual coefficients in the multiconductor transmission-line equations. They determine the propagation of voltages and currents along the line.

The matrix entries combine contributions from conducting materials, insulation and the external medium. Each contribution is evaluated with a selected formulation. Any formulation expressible in this framework can be incorporated with compatible conductor definitions, reference conventions and physical assumptions. The available equations and their domains of validity are documented in the formulation sections linked below.

## Transmission-line equations

At angular frequency ``\omega``, with time dependence ``e^{j\omega t}``, the multiconductor transmission-line equations are

```math
\frac{\mathrm d\mathbf V}{\mathrm dx}=-\mathbf Z\mathbf I,
\qquad
\frac{\mathrm d\mathbf I}{\mathrm dx}=-\mathbf Y\mathbf V.
```

The coordinate ``x`` is the distance along the line. The matrices ``\mathbf Z`` and ``\mathbf Y`` have units ``\Omega/\mathrm m`` and ``\mathrm S/\mathrm m``, respectively. Their order equals the number of retained electrical conductors [Ametani1980, Ametani2015b](@cite).

In the conductor representation, each component of ``\mathbf V`` and ``\mathbf I`` corresponds to one retained conductor. The same external reference is used for all voltages, and all currents are positive in the same longitudinal direction. Matrix indices enumerate conductors independently of their physical cross-sectional coordinates.

Sheaths and armor remain electrical conductors when retained in this representation. Bonding conditions, return-current constraints, and modal transformations are applied separately from parameter assembly.

### Potential coefficients and shunt admittance

Shunt formulations are often expressed in Maxwell potential coefficients rather than admittance entries. Under electrostatic, lossless-dielectric assumptions, the potential-coefficient matrix ``\mathbf P`` relates conductor voltages to per-unit-length charges ``\mathbf q``:

```math
\mathbf V=\mathbf P\mathbf q,
\qquad
\mathbf C=\mathbf P^{-1},
\qquad
\mathbf Y=j\omega\mathbf P^{-1}.
```

The units of ``\mathbf P`` and ``\mathbf C`` are ``\mathrm m/\mathrm F`` and ``\mathrm F/\mathrm m``, respectively. The admittance is calculated from the inverse of the complete potential-coefficient matrix [Ametani1980, Ametani2015b](@cite). Matrix inversion couples the coefficients, so ``Y_{jk}`` cannot be calculated as ``j\omega/P_{jk}``.

The normalization of a shunt formulation determines the conversion to ``\mathbf Y=\mathbf G+j\omega\mathbf C`` [Gustavsen2005](@cite). Under the charge-based, lossless definition above, ``\mathbf P=j\omega\mathbf Y^{-1}`` for invertible matrices and ``\omega\ne0``. The potential-coefficient matrix is distinct from an inverse-admittance matrix.

## Physical contributions and formulation families

The formulation families correspond to the physical contributions required by the impedance and admittance calculations.

| Physical contribution | Matrix contribution | Formulation section |
| --- | --- | --- |
| Electromagnetic response inside conducting materials | Local series response, including metallic surface and through-wall transfer impedances | [Conductors](conductors.md) |
| Fields in insulation, jackets, and semiconducting regions | Series-field contributions and local potential-coefficient or shunt contributions | [Dielectrics](dielectrics.md) |
| Series fields outside the local cable assemblies | External self and mutual impedances, including earth return | [Earth return](earth.md) |
| Electric fields in the external medium | External potential coefficients used in the shunt-admittance calculation | [Earth return](earth.md) |
| Earth conductivity, permittivity, and their frequency dependence | Material inputs to the external-field formulations | [Earth properties](earth-properties.md) |

Each contribution has a selectable formulation. Formulations used together must have compatible geometry and material properties. Their voltage references and current conventions must agree, as must their propagation assumptions.

The result of a formulation can be a scalar coefficient, a coupled block or a complete matrix. It must correspond to the physical contribution and conductor representation required by the assembly. An earth-return correction forms a complete external impedance only with its associated geometric term. Radial branch admittances and loop impedances are converted before use in a conductor matrix. Contributions already included in one term must not be repeated in another.

## Block matrix assembly

In the cylindrical construction considered here, each local unit consists of one round conductor or a concentric assembly of metallic conductors and dielectric regions. The shared regions comprise the air and earth outside the individual units. The block patterns of [Ametani1980, Ametani2015b](@cite) are reformulated below in a notation of arbitrary dimension. The cylindrical assumptions apply to this decomposition, rather than to the transmission-line matrix formulation itself.

Consider ``m`` local units. Unit ``j`` contains ``N_j`` longitudinal metallic conductors, ordered from the center outward when the unit is coaxial. The conductor count is

```math
n=\sum_{j=1}^{m}N_j.
```

A coaxial unit may contain a solid central conductor followed by any number of concentric annular conductors, separated by dielectric regions. The values of ``N_j`` need not be identical across the installation.

Let ``\mathbf B_j`` and ``\mathbf D_j`` denote the local series-impedance and potential-coefficient blocks of unit ``j``, respectively. Both have order ``N_j``. Define

```math
\mathbf B=\operatorname{blockdiag}(\mathbf B_1,\ldots,\mathbf B_m),
\qquad
\mathbf D=\operatorname{blockdiag}(\mathbf D_1,\ldots,\mathbf D_m).
```

Each local block contains the self and mutual coefficients of the conductors within its unit. By their block-diagonal structure, ``\mathbf B`` and ``\mathbf D`` contain no interaction between different units.

### Current and charge aggregation

Define the conductor-membership matrix

```math
\mathbf S=\operatorname{blockdiag}
\left(\mathbf 1_{N_1},\ldots,\mathbf 1_{N_m}\right)
\in\mathbb R^{n\times m},
```

where ``\mathbf 1_{N_j}`` is a column of ones. Column ``j`` identifies the conductors belonging to unit ``j``. The total longitudinal current of each unit is

```math
\mathbf J=\mathbf S^{\mathsf T}\mathbf I,
\qquad
J_j=\sum_{k=1}^{N_j}I_{j,k}.
```

The corresponding total per-unit-length charge is

```math
\mathbf Q=\mathbf S^{\mathsf T}\mathbf q,
\qquad
Q_j=\sum_{k=1}^{N_j}q_{j,k}.
```

Under the cylindrical approximation, ``J_j`` and ``Q_j`` are the source amplitudes of the shared-region formulations. The resulting voltage gradient or potential contribution is assigned to each conductor of the corresponding unit by multiplication by ``\mathbf S``.

For a shared-region impedance matrix ``\mathbf H_Z`` and potential-coefficient matrix ``\mathbf H_P``, the conductor-matrix contributions are

```math
\Delta\mathbf Z=\mathbf S\mathbf H_Z\mathbf S^{\mathsf T},
\qquad
\Delta\mathbf P=\mathbf S\mathbf H_P\mathbf S^{\mathsf T}.
```

The same membership matrix applies to both quantities. For impedance, the block between units ``j`` and ``k`` is

```math
\left(\mathbf S\mathbf H_Z\mathbf S^{\mathsf T}\right)_{jk}
=(H_Z)_{jk}\mathbf 1_{N_j}\mathbf 1_{N_k}^{\mathsf T}.
```

The repeated coefficients result from representing each unit by its aggregate source amplitude [Ametani1980, Ametani2015b](@cite).

Angular current or charge distributions, omitted in the cylindrical approximation, are represented by a more detailed coupled formulation. When several units are coupled in that formulation, their coupled response belongs to the combined matrix and is not split into independent local blocks.

### Complete matrices

Let ``\mathbf Z_{\mathrm{env}}`` and ``\mathbf P_{\mathrm{env}}`` be the matrices of the shared medium outside the individual cable boundaries. The complete matrices are

```math
\boxed{
\begin{aligned}
\mathbf Z&=\mathbf B+\mathbf S\mathbf Z_{\mathrm{env}}\mathbf S^{\mathsf T},\\
\mathbf P&=\mathbf D+\mathbf S\mathbf P_{\mathrm{env}}\mathbf S^{\mathsf T}.
\end{aligned}
}
```

The local blocks contain the contributions within each unit. The external matrices contain the self and mutual contributions of the surrounding medium.

Under the lossless potential-coefficient convention,

```math
\boxed{
\mathbf Y=j\omega
\left(\mathbf D+\mathbf S\mathbf P_{\mathrm{env}}\mathbf S^{\mathsf T}\right)^{-1}.
}
```

Inversion applies to the full sum. In general, independently inverting the local and external potential blocks and adding their admittances does not recover ``\mathbf Y``.

## Assembly

In the coaxial formulation, the local blocks ``\mathbf B_j`` and ``\mathbf D_j`` of each
cable are computed by two methods. The surface impedances of the conductors and the magnetic
terms of the dielectric layers are assembled into ``\mathbf B_j`` by the loop recursion.
``\mathbf D_j`` is computed with the formula
[`:series`](@ref LineCableModels.Engine.Shunt.Formula(::Val{:series})), by the series chain
of the potential coefficients of the layers. ``\mathbf Z_{\mathrm{env}}`` and
``\mathbf P_{\mathrm{env}}``, the matrices `Zg` and `Pg`, are given by the earth-return
formula, as described in [Earth return](earth.md).

A cable can contain cables, such as three cores in a steel pipe or in one jacket. Each loop of
the chain around them then includes the currents of these members, and the gap around each
member contributes its own terms. At order 0 they are the logarithms of the distances between
the axes. Above order 0, the image fields of each member, of the bore and of the medium around
the cable, induced by the field of the other currents, are included [Hoidalen2025](@cite). These
image fields account for the proximity. The option `order` of the formulas is the highest order
retained.

The air or the earth begins at the outer surface of each cable. Two conductors of one cable have
the earth-return impedance and potential coefficient of that cable.

A cable with metal around its cores acts on the others as one current and one charge on its
axis. It has one row in `Zg` and one in `Pg`. A cable without that metal has one row in `Zg` for
each core, because the magnetic field of the core passes the filler and the jacket. The impedance
between the cores of two such cables is that between their own places. The cable has one row in
`Pg`, with its charge on its axis, because the cores screen each other's electric field.

Dielectrics of one relative permeability are one medium for the magnetic field. For the
impedances, the cores of a cable without metal are then members of the pipe or of the sheath
around that cable. The method [`magnetic`](@ref LineCableModels.DataModel.magnetic) returns
these members.

```@meta
CurrentModule = LineCableModels.Engine
```

```@docs
impedance!(internal::InternalImpedance.Formula, insulation::InsulationImpedance.Formula, Zin::AbstractMatrix, state)
assemble!(M::AbstractMatrix, conductor::F, dielectric::Union{InsulationImpedance.Formula, Shunt.Formula}, cable::CableData, proximity::Proximity, state) where {F}
Proximity
evaluate!(proximity::Proximity)
assemble!(proximity::Proximity, conductor::F, dielectric, cable::CableData, around::Complex, state) where {F}
across
```

```@docs
Shunt
```

```@eval
Main.formulas(Main.LineCableModels.Engine.Shunt)
```

```@autodocs
Modules = [Shunt]
Pages = ["shunt/$(id).jl" for id in Shunt.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [Shunt]
Pages = ["shunt/Shunt.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Reductions

The reductions are applied to the assembled matrices in order. The conductors that share a
connection index are first merged by the bundle, and the conductors at zero voltage are then
removed by the Kron elimination. When selected, the ideal transposition is applied to `Z` and `Y` after the
admittance is computed. In the elimination and in the inversion of the reduced potential
coefficients, the matrices are factored by `factorize!`.

```@docs
BundleReduction
evaluate!(reduction::BundleReduction, M::AbstractMatrix)
KronReduction
evaluate!(reduction::KronReduction, M::AbstractMatrix)
factorize!
initialize_buffers(::Type{T}, system::CableSystem, options::FormulationOptions) where {T <: Real}
transposition!
```

## Scan

The computation of [`LCMBackend`](@ref) is one state, from [`init`](@ref) to its record. At
each frequency, [`step!`](@ref) evaluates the formulas and writes `Z` and `Y`, and
[`solve!`](@ref) returns the record after the last frequency. Called with two destinations,
the state writes `Z` and `Y` at a sample:

```@docs
Computation
init(problem::LineParametersProblem, formulation::CoaxialFormulation, options::ComputationOptions{LCMBackend})
Computation(problem::LineParametersProblem{T}, input::NamedTuple, formulation::CoaxialFormulation{Tuple{}}, buffers, options::ComputationOptions{LCMBackend}) where {T <: Real}
step!(state::Computation{<:CoaxialFormulation{Tuple{}}, T}) where {T <: Real}
Computation(Z::AbstractMatrix{Complex{T}}, Y::AbstractMatrix{Complex{T}}, sample::NamedTuple) where {T <: Real}
solve!(state::Computation{<:CoaxialFormulation{Tuple{}}, T}) where {T <: Real}
```

At a sample of the modal solve, the engine writes the modal matrix of the line. The term of each
earth-return formula in the modal equation is written by its method of `modal!`:

```@docs
modal!
modal!(state::Computation{<:CoaxialFormulation, T}, M::AbstractMatrix, sample::NamedTuple) where {T <: Real}
modal!(state::Computation{<:CoaxialFormulation}, M::AbstractMatrix, ∂M::AbstractMatrix, sample::NamedTuple)
```

From one frequency to the next, the modes are continued with a formula of the slot `modes`.
Each formula returns the eigenpairs of ``\mathbf Y \mathbf Z`` in the order of those of the last
accepted points:

```@docs
Modes
```

```@eval
Main.formulas(Main.LineCableModels.Engine.Modes)
```

```@autodocs
Modules = [Modes]
Pages = ["modes/$(id).jl" for id in Modes.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [Modes]
Pages = ["modes/Modes.jl"]
Order = [:constant, :type, :function]
Private = false
```

With a formula in the slot `modes`, `compute` follows the modes along the frequencies. Where no
``\Gamma_x`` is prescribed, the formula of `modes` orders the eigenpairs of
``\mathbf Y \mathbf Z`` at ``\Gamma_x = 0``. From these eigenpairs and the accepted points of a
mode, `predictor` returns the start of its search, and `root!` returns its root. `Z` and `Y` are
then computed from the modes by `phase!`. Under a prescribed ``\Gamma_x``, the modes are the
eigenpairs of ``\mathbf Y \mathbf Z`` at that ``\Gamma_x``. The frequencies are computed one
after the other by `step!`, and `solve!` returns the record.

### Roots of the modal equation

Where the loop solves ``\Gamma_x``, ``\Gamma_x = \Gamma``, and the modal equation of the line
[Wait1972](@cite), [Bridges1988](@cite) is

```math
\det\left(\mathbf Z(\Gamma) - \Gamma^2 \mathbf Y(\Gamma)^{-1}\right) = 0.
```

The modes of the line are stored in the field `roots` of [`PropagationParameters`](@ref), one
per conductor. Their field decays fast
away from the conductors [Olsen2000](@cite), and their currents return through the earth. At low frequency, where
``\Gamma^2`` is small against ``\gamma_2^2`` in the earth, they reduce to the quasi-TEM modes
of Carson's line [Carson1926](@cite), [Wait1972](@cite), [Olsen2000](@cite). The loop
continues them from the eigenpairs of ``\mathbf Y \mathbf Z`` at ``\Gamma_x = 0``. On a
symmetric pair they are the ground mode and the metallic mode [Bridges1988](@cite). `Z`, `Y`,
`Yc` and `H` are computed from these roots.

The modal equation has other roots. One lies near the pole of the reflection coefficient of the air-earth
interface for TM waves, at

```math
\Gamma^2 = b = \frac{\gamma_1^2 \gamma_2^2}{\gamma_1^2 + \gamma_2^2}.
```

That pole corresponds to the Zenneck wave of a flat interface [Zenneck1907](@cite),
[Sommerfeld1909](@cite), [Wait1970](@cite). Near it the modal matrix grows as
``1/\sqrt{b - \Gamma^2}`` [Olsen1978](@cite). Above a lossy earth, a discrete root attached to
the interface lies near the pole [Olsen1978](@cite), [Bridges1988](@cite). Its attenuation is
much less than that of the modes of the line, and a gap source excites it weakly
[Bridges1988](@cite).

A suitable source can excite any discrete mode [Kuester1978](@cite). For a pair of wires, two
roots lie near the pole [Bridges1988](@cite). One of them is proper over a small band of
frequencies alone. Elsewhere it lies on an improper Riemann sheet, where its field grows away
from the line. Its residue contributes little to the current [Bridges1988](@cite). For a conductor in the earth, Bridges expects a source to excite such
roots weakly [Bridges1995](@cite).

The loop does not seek the roots near the pole. As the height or the frequency changes, a mode
of the line and the root near the pole can exchange their character [Olsen1978](@cite),
[Bridges1988](@cite). The loop follows each mode by continuity from low frequency.

The functions of the loop:

```@docs
Computation(problem::LineParametersProblem{T}, input, formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, buffers, options::ComputationOptions) where {T <: Real}
step!(state::Computation{<:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <: Real}
step!(state::Computation{<:Any, T}, mode::Integer, f::Real, media, depth::Integer) where {T <: Real}
solve!(state::Computation{<:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <: Real}
roots!
regular!
predictor
root!
atsheet
objective!
phase!(state::Computation{<:Any, T}) where {T <: Real}
```

The recipes of the formulation and the programmatic methods of the formulas are methods of these
functions of the engine. A method of a formula has the formula as its first argument.

```@docs
impedance!
potential!
evaluate!
stepfrequency!(state::Computation{<:CoaxialFormulation}, f::Real, media::NTuple{2, Medium})
initialize_buffers
initialize_buffers(::AbstractFormula, cables, buffers)
initialize_buffers(formulation::CoaxialFormulation, problem::LineParametersProblem{T}, input::NamedTuple) where {T <: Real}
admittivity
admittivity(rho::Real, eps_r::Real, s::Complex)
admittivity(formulation::Union{CoaxialFormulation, FEM}, material::Material{T, :insulator}, f, θ) where {T <: Real}
```

[Back to Contents](contents.md)
