"""
    LineCableModels.Engine

Compute the series impedances and shunt admittances of cables per unit length, for a problem
of cables, earth, operating temperature and frequencies. Formulas are selected by a
formulation, and the computation is executed by a backend. The trait [`backend`](@ref)
returns the default backend of a formulation type, and another backend is selected by
passing it as the first argument of [`compute`](@ref). Each formula family is a child module
with one `Formula` type whose identifier names the formula.
"""
module Engine

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import CommonSolve: init, solve!, step!
import ..Commons: compute, defaults, select, validate, integrate, initialize_buffers
using ..Commons: nominal, tolerance
using ..Commons: AbstractFormulation, AbstractBackend, FormulationOptions,
                 ComputationOptions
using ..Materials: Material, resistivity
using ..Earth: EarthLayer, EarthModel
using ..BaseGeometry: Placement, Segment, far, centroid, parallel, perimeter
using ..DataModel: AbstractShape, CableSystem, Solid, Circular, Tubular, SectorShaped,
                   PerforatedShape, CableData, segments,
                   CONDUCTOR, regions, terminals, boundary, r_in, r_ex,
                   solenoid_correction,
                   magnetic, hasconductor
using ..ParametricInputs: Bounded, Grid, Gridspace, AbstractStudy, Combinatorial,
                          LinearError, MonteCarlo, ParametricBuilder, bounded, parametric,
                          points
using FastLapackInterface: EigenWs
using IntervalSets: ClosedInterval, Interval, OpenInterval
using LinearAlgebra: BlasFloat, BlasInt, Diagonal, Eigen, I, LAPACK, LU,
                     SingularException, checksquare, dot, eigen,
                     ldiv!, lu!, mul!, norm
using QuadGK: QuadGK, alloc_segbuf, quadgk
using SpecialFunctions: besselix, besseljx, digamma
using Statistics: Statistics, cor, mean

export ε₀, μ₀
export AbstractFormula
export admittivity, impedance!, potential!, evaluate!, initialize_buffers
export LineParametersProblem, CoaxialFormulation, FEM, LCMBackend, GmshBackend,
       backend, LineParameters, PropagationParameters, alpha, beta, velocity
export @parametric, @formulation, @air, @earth, @mixed
export ParametricResults, draws, sobol
export BundleReduction, KronReduction, factorize!, transposition!
export SommerfeldIntegral, integrate
public Medium, SurfaceCurrent, BoundaryCharge, Computation, domain, init,
       solve!, step!, meshreport,
       stepfrequency!, modal!, root!, roots!, regular!, objective!,
       Λ,
       i0m1, Γx
public InternalImpedance, InsulationImpedance, InsulationAdmittance, SemiconAdmittance,
       EarthReturn, Shunt, Resistivity, EarthProperties, EquivalentEarth, Modes, LineModels

"""
$(TYPEDEF)

Represent the common supertype of the formulas of every family, with `ID` the identifier of
the formula. Each family is a module whose `Formula{ID}` subtypes it.
"""
abstract type AbstractFormula{ID} <: AbstractFormulation end

"""
    admittivity(formulation, material, f, θ)

Return the admittivity of a material at a frequency and a temperature, by the relation of
its class in the formulation. The admittivity of a conductor depends on its resistivity at
the temperature, by the resistivity relation, and on its relative permittivity. The
admittivity of an insulator or a semicon follows the relation of its class, which does not
depend on the temperature. The medium's forms, `admittivity(layer, s)` for an earth layer
and `admittivity(rho, eps_r, s)` for a resistivity and a relative permittivity, return the
conductivity plus the complex frequency times the permittivity.

# Arguments

- `formulation`: formulation that contains the constitutive relations.
- `material`: material of a conductor or a dielectric layer.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- Admittivity \\[S/m\\].
"""
function admittivity end

"""
    domain(formula)
    domain(problem, options)
    domain(input, problem)

Return the closed interval of each quantity by its key: the interval where a formula is
valid, or the interval of the values that a computation passes to the formulas of its
formulation.

The bounds of a formula valid within bounds are declared in its own file. For a formula
without a declaration, the result is `(;)`, and no computation warns for it. For each
quantity, the interval passed by a computation spans from its least to its greatest nominal
value, and it is empty when the quantity has no value. `validate(presented, formulation)`
warns once for each quantity outside the domain of a formula of the formulation.

| Key | Quantity | Unit | Read from |
| --- | --- | --- | --- |
| `frequencies` | the frequencies of the scan | \\[Hz\\] | `problem` |
| `mu_r_earth` | the relative permeability of each earth layer below the air | \\[dimensionless\\] | `problem` |
| `mD` | the product ``m D`` of the deepest layer | \\[dimensionless\\] | `input`, `problem` |
| `Δθ` | the distance of the temperature from `T₀` of each conductor material | \\[K\\] | `problem` |
| `wall` | ``(r_\\mathrm{ex} - r_\\mathrm{in}) / (r_\\mathrm{ex} + r_\\mathrm{in})`` of each tube with a hole | \\[dimensionless\\] | `input` |

The quantity of the key `mD` is the product ``m D``, where

```math
m = \\sqrt{2 \\pi f \\mu_0 \\mu_r / \\rho}
```

is evaluated with the static resistivity and permeability of the deepest layer at the lowest
and the highest frequency. The length ``D`` is the distance between the centers of two
buried cables or the radius of one \\[m\\]. These centers and, for each cable, the outer
radius of its tube are those used by the earth formulas.

# Arguments

- `formula`: formula of a family.
- `problem`: line-parameters problem.
- `options`: options of a coaxial or finite-element formulation.
- `input`: numerical input of a coaxial computation.

# Returns

- A named tuple of closed intervals by quantity key.
"""
function domain end

"""
    impedance!(formula, Z, …)

Write the series-impedance matrix of a formula. A method that combines formulas takes
them all before `Z`. The method on a formulation is the
recipe of the earth step, and it takes `buffers, cables, sample, s` after `Z`.

# Arguments

- `formula`: series-impedance formula.
- `Z`: destination for the matrix in \\[Ω/m\\].
- `buffers`: preallocated computation arrays for the earth step.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].
- `…`: inputs of another selected method.

# Returns

- `Z`, with the computed entries \\[Ω/m\\].
"""
function impedance! end

"""
    potential!(formula, P, …)

Write the potential-coefficient matrix of a formula. The method on a formulation is the
recipe of the earth step, and it takes `buffers, cables, sample, s` after `P`.

# Arguments

- `formula`: potential-coefficient formula.
- `P`: destination for the matrix in \\[m/F\\].
- `buffers`: preallocated computation arrays for the earth step.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].
- `…`: inputs of another selected method.

# Returns

- `P`, with the computed entries \\[m/F\\].
"""
function potential! end

"""
    evaluate!(formula, buffers, cables, sample, s)
    evaluate!(reduction, M)
    evaluate!(M, source, formulas, cable, z, around, state)

Compute the value of an operation or of a formula's constants, and write it into the arrays
allocated for it. A [`BundleReduction`](@ref) or a [`KronReduction`](@ref) writes the reduced
matrix of `M` into its own arrays. A [`SurfaceCurrent`](@ref) or a [`BoundaryCharge`](@ref) adds its term to `M`. The constants
of a formula at a `sample` are written into its block of `buffers`, where the formula reads
them. For a formula without constants, the method on the formula families returns `buffers`
unchanged. The method on a formulation writes the constants of each of its formulas.

# Arguments

- `formula`: formula or formulation whose constants are written.
- `buffers`: preallocated computation arrays.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].

# Returns

- `buffers`.
"""
function evaluate! end

"""
    modal!(formula, M, buffers, cables, sample, s)

Write the modal matrix into `M` at the `sample`, with its longitudinal wavenumber `Γ` and its
transverse wavenumbers `κ`. The modal equation is the
boundary condition of the mean axial electric field on the outer circumference of each
cable. It is unchanged by the shift of the voltage reference. The method on an earth-return
formula writes the formula's earth-return term of that equation. The method on a formulation
writes the modal matrix of the line, `Z − Γx² Y⁻¹`.

# Arguments

- `formula`: earth-return formula, or the coaxial formulation of the line.
- `M`: destination for the matrix in \\[Ω/m\\].
- `buffers`: preallocated computation arrays.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].

# Returns

- `M`, with the computed entries \\[Ω/m\\].
"""
function modal! end

"""
    Λ(formula, κ, r, D, D′)
    Λ(target, source, bore)
    Λ(n, target, source, bore)
    Λ(n, target, m, source, bore)

Return the Green's function of a source, averaged over the target: the direct field of the source in one medium
and that of its image in an interface.

The first form is for two conductors beside the surface of the earth. For a source on the axis of the target conductor, the mean of the
direct field over the circumference of the target conductor is ``K_0(\\kappa r)``. For a
source outside it, the mean is ``I_0(\\kappa r) K_0(\\kappa D)``. With ``h`` the distance
from the target conductor to the interface and ``D'_{ii} = 2 h``, the two means are

```math
\\Lambda_{ii} = K_0(\\kappa r) - I_0(\\kappa r) K_0(2 \\kappa h), \\qquad
\\Lambda_{ij} = I_0(\\kappa r) \\left[K_0(\\kappa D) - K_0(\\kappa D')\\right].
```

The other forms are for the outlines of two conductors inside a cable, with the `bore` around them. There ``\\kappa = 0``, and ``K_0`` is the
logarithm. With `n` and `m`, they are the values at these harmonic orders of the target and of the source.

# Arguments

- `formula`: earth-return formula.
- `κ`: transverse wavenumber of the medium \\[1/m\\].
- `r`: exterior radius of the target conductor \\[m\\].
- `D`: distance from the center of the target conductor to the source, zero for the
  conductor itself \\[m\\].
- `D′`: distance from the center of the target conductor to the image of the source \\[m\\].
- `target`, `source`, `bore`: shapes of the outlines.
- `n`, `m`: harmonic orders.

# Returns

- The mean \\[dimensionless\\].

# Notes

One method is defined for the formulas of the earth-return family, and a formula with other
direct and image terms has a method of its own. Inside a cable, each pair of types of `target` and `source` has a method.
"""
function Λ end

"""
    Γx(formula)
    Γx(formulation)
    Γx(Γ, s)

Return the longitudinal wavenumber ``\\Gamma_x`` that an earth-return formula or a
formulation prescribes: `()` for none, a number \\[1/m\\], or the [`EarthLayer`](@ref) of a
medium. For a formula that does not depend on the longitudinal wavenumber, return `nothing`.
The ``\\Gamma_x`` of a coaxial formulation is that of its earth formulas that depend on it, and
zero where none of them does. That of a finite-element formulation is the value of its option
`Γ`.

With a complex frequency `s`, return the value at `s` of the prescribed `Γ`. Where none is
prescribed it is zero. Under a value it is that value, and under a medium the propagation
constant of the medium:

```math
\\Gamma_x = \\sqrt{\\hat{z} \\hat{y}}, \\qquad \\hat{z} = s \\mu_0 \\mu_r, \\qquad
\\hat{y} = \\frac{1}{\\rho} + s \\varepsilon_0 \\varepsilon_r,
```

where ``\\rho`` is the resistivity \\[Ω·m\\], ``\\varepsilon_r`` the relative permittivity
and ``\\mu_r`` the relative permeability of the medium \\[dimensionless\\].

# Arguments

- `formula`: earth-return formula.
- `formulation`: coaxial or finite-element formulation.
- `Γ`: `()` for none, a number \\[1/m\\], or the [`EarthLayer`](@ref) of the medium.
- `s`: complex frequency \\[1/s\\].

# Returns

- The prescribed `Γ`, or with `s` the longitudinal wavenumber \\[1/m\\].
"""
function Γx end

include("constants/constants.jl")
include("medium.jl")
include("problem.jl")
include("input.jl")
include("integral.jl")
include("reductions/reductions.jl")
include("insulationimpedance/InsulationImpedance.jl")
include("internalimpedance/InternalImpedance.jl")
include("insulationadmittance/InsulationAdmittance.jl")
include("semiconadmittance/SemiconAdmittance.jl")
include("earthreturn/EarthReturn.jl")
include("shunt/Shunt.jl")
include("resistivity/Resistivity.jl")
include("earthproperties/EarthProperties.jl")
include("equivalentearth/EquivalentEarth.jl")
include("modes/Modes.jl")
include("formulation.jl")
include("backends.jl")
include("result.jl")
include("compute.jl")
include("parametric.jl")
include("sensitivity.jl")
include("surfacecurrent.jl")
include("boundarycharge.jl")
include("harmonics.jl")
include("sectors.jl")
include("assembly.jl")
include("modal.jl")
include("eigentracking.jl")
include("linemodels/LineModels.jl")

# The fallbacks of a formula. A formulation has methods of its own.
evaluate!(::AbstractFormula, buffers, cables, ::NamedTuple, s) = buffers

"""
    initialize_buffers(formula, cables, buffers)

Add the preallocated arrays of a formula to `buffers` once, before the loop over
frequencies. For a formula without arrays of its own, the method on [`AbstractFormula`](@ref)
returns `buffers` unchanged. For a formula with arrays of its own, its method returns
`buffers` merged with its block under its identifier, with the `integral` block of a
[`SommerfeldIntegral`](@ref), or with both.

# Arguments

- `formula`: formula whose arrays are allocated.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `buffers`: arrays already allocated.

# Returns

- `buffers`.
"""
initialize_buffers(::AbstractFormula, cables, buffers) = buffers

end
