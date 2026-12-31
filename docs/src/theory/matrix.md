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

Let ``\mathbf Z_{\mathrm{ext}}`` and ``\mathbf P_{\mathrm{ext}}`` be the matrices of the shared medium outside the individual cable boundaries. The complete matrices are

```math
\boxed{
\begin{aligned}
\mathbf Z&=\mathbf B+\mathbf S\mathbf Z_{\mathrm{ext}}\mathbf S^{\mathsf T},\\
\mathbf P&=\mathbf D+\mathbf S\mathbf P_{\mathrm{ext}}\mathbf S^{\mathsf T}.
\end{aligned}
}
```

The local blocks contain the contributions within each unit. The external matrices contain the self and mutual contributions of the surrounding medium.

Under the lossless potential-coefficient convention,

```math
\boxed{
\mathbf Y=j\omega
\left(\mathbf D+\mathbf S\mathbf P_{\mathrm{ext}}\mathbf S^{\mathsf T}\right)^{-1}.
}
```

Inversion applies to the full sum. In general, independently inverting the local and external potential blocks and adding their admittances does not recover ``\mathbf Y``.

## Local blocks of a cable

In the coaxial formulation, the local blocks ``\mathbf B_j`` and ``\mathbf D_j`` of each
cable are computed by two methods. The surface impedances of the conductors and the magnetic
terms of the dielectric layers are assembled into ``\mathbf B_j`` by the loop recursion.
``\mathbf D_j`` is computed with the formula
[`:series`](@ref LineCableModels.Engine.Shunt.Formula(::Val{:series})), by the series chain
of the potential coefficients of the layers. ``\mathbf Z_{\mathrm{ext}}`` and
``\mathbf P_{\mathrm{ext}}``, the matrices `Zg` and `Pg`, are given by the earth-return
formula, as described in [Earth return](earth.md).

A cable can contain cables, such as three cores in a steel pipe or in one jacket. Each loop of
the chain around them then includes the currents of these members, and the gap around each
member contributes its own terms. At order 0 they are the logarithms of the distances between
the axes. Above order 0, the image fields of each member, of the bore and of the medium around
the cable, induced by the field of the other currents or charges, are included
[Hoidalen2025](@cite). In the impedances, their sources are the
[`SurfaceCurrent`](@ref LineCableModels.Engine.SurfaceCurrent) of each conductor, which is the proximity
effect. In the potential coefficients, they are the
[`BoundaryCharge`](@ref LineCableModels.Engine.BoundaryCharge) of each conductor, which is an
equipotential. The same Green's function [`Λ`](@ref LineCableModels.Engine.Λ) relates the sources on the
outlines in both cases.

The number of orders is determined by the surfaces that reflect the field. An interface between two
media with the constants ``\kappa`` and ``\kappa'`` reflects the fraction

```math
\rho = \frac{\left| \kappa - \kappa' \right|}{\kappa + \kappa'}
```

of the field, where the constant is the relative permeability for the currents and the relative
permittivity for the charges. For a conductor, ``\rho = 1``. For two surfaces of the
radii ``a`` and ``b``, with their axes at the distance ``\delta``, the image that both have reflected
``k`` times has the amplitude ``(\rho_a \rho_b)^k``. On the circle of the radius ``a``, its harmonics
decrease with the order ``n`` as ``q_k^n``, where

```math
q_k \le e^{-\eta}, \qquad
\cosh \eta = \frac{\left| \delta^2 + a^2 - b^2 \right|}{2 \delta a}.
```

The number of orders of that circle is the least ``N`` that satisfies ``(\rho_a \rho_b)^k q_k^N \le 10^{-3}``
for every ``k``. As the gap between two conductors decreases to zero, ``\eta`` vanishes and ``N``
increases without limit. For two dielectric surfaces in contact, ``N`` is finite, because the amplitude of
the images decreases with ``k``. The function [`orders`](@ref LineCableModels.Engine.orders) evaluates this
condition for each pair of surfaces of different members, and of a member and the bore. The option `order`
of the formulas replaces the numbers that it returns.

The current and the charge of a conductor whose outline is not a circle, such as a flat bar or a
sector-shaped core, are computed on straight segments of the outline, with a uniform density on each. The function
[`segments`](@ref LineCableModels.DataModel.segments) returns them, with the shortest ones at the corners,
where the density is highest. The coefficient between two segments is the mean of the same Green's function
over both, which has a closed form. Equivalent surface currents are used for the
series impedance of round conductors in [PatelGustavsen2013](@cite), and of conductors of any cross-section in
[PatelTriverio2016](@cite). All the segments of a conductor are at one potential, and the solution satisfies

```math
\left( z \boldsymbol\Lambda + \mathbf D \right) \mathbf q = \mathbf v, \qquad
\sum_i q_i = Q,
```

where ``\mathbf q`` is the vector of the currents or the charges of the segments, ``z`` is the constant of the
medium between the conductors, ``\boldsymbol\Lambda`` is the matrix of the Green's function, ``\mathbf v`` has one
value for all the segments of a conductor, and ``Q`` is the total current or charge of a conductor. For the
charges, ``\mathbf D`` contains the potential coefficients of the insulation of each conductor. For the currents,
it is the impedance of the metal between the segments, which is derived from the Green's function of the metal
in [Conductors](conductors.md). In a circle beside these segments, the number of orders is

```math
N = \frac{\ln (100\, \rho)}{2 \left| \ln (d / a) \right|},
```

where ``a`` is the radius of the circle and ``d`` is the distance from its axis to the nearest segment.

The capacitances of sector-shaped cores side by side in a round enclosure are obtained in closed
form [Dickinson1997](@cite), under the conditions of [`gaps`](@ref LineCableModels.Engine.gaps). Other sector-shaped
cores have their charge on segments. In the impedances, a conductor of another outline that has a bore is represented by
an equivalent circle, with the current on the axis. An enclosure that is not round is represented by an
equivalent circle in both matrices.

Dielectrics of one relative permeability are one medium for the magnetic field. For the
impedances, the cores of a cable without metal are then members of the pipe or of the sheath
around that cable. The method [`magnetic`](@ref LineCableModels.DataModel.magnetic) returns
these members.

```@meta
CurrentModule = LineCableModels.Engine
```

```@docs
impedance!(internal::InternalImpedance.Formula, insulation::InsulationImpedance.Formula, Zin::AbstractMatrix{Complex{T}}, state) where {T}
potential!(shunt::Shunt.Formula{:series}, Pin::AbstractMatrix, state)
assemble!(M::AbstractMatrix{Complex{T}}, source::Union{SurfaceCurrent{T}, BoundaryCharge{T}}, formulas::Tuple, cable::CableData{T}, around::Complex{T}, state) where {T <: Real}
SurfaceCurrent
BoundaryCharge
BoundaryCharge(filler::PerforatedShape{T, Circular{T}, SectorShaped{T}}, cable::CableData{T}, order, N::Int) where {T <: Real}
Λ(target::Circular, source::Circular, bore::Circular)
Λ(n::Int, target::Circular, source::Circular, bore::Circular)
Λ(n::Int, target::Circular, m::Int, source::Circular, bore::Circular)
Λ(target::Segment, source::Segment, bore::Circular)
Λ(places::Vector, bore::Circular{T}, N::Vector{Int}) where {T <: Real}
primitive
displacement
spread!
evaluate!(M::AbstractMatrix, source::Union{SurfaceCurrent, BoundaryCharge}, formulas::Tuple, cable::CableData, z::Complex, around::Complex, state)
evaluate!(M::AbstractMatrix, source::Union{SurfaceCurrent, BoundaryCharge}, formulas::Tuple, cable::CableData, around::Complex, state)
series!
gaps
across
loaded
```

```@docs
orders
surfaces
reflection
conducts
screened
electrode
outlines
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

## Bundle reductiom and Kron elimination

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

## Frequency scan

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

The modes of the line are described in [Modal analysis](modes.md).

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
