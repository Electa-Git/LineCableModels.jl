# Uncertainty quantification

```@meta
CurrentModule = LineCableModels
```

The uncertainties of the inputs are propagated to the line parameters by linear propagation,
the first-order method of [Measurements.jl](https://github.com/JuliaPhysics/Measurements.jl).
The Measurements extension is loaded by `using Measurements`.

## Measurements extension

The extension consists of methods only, of the functions of the package and of
SpecialFunctions.
The Bessel recurrences used in these methods are those of the NIST Digital Library of
Mathematical Functions [NIST:DLMF](@cite).

```@docs
Main.MeasurementsExt
```

## ForwardDiff extension

The derivatives of the line parameters with respect to the inputs are computed with the dual
numbers of [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl). `using ForwardDiff`
loads the extension. Dual numbers are accepted for the numbers of the data model and of the
problem, such as a dimension, a material property or an earth property. The computation then returns
`Z` and `Y` with dual real and imaginary parts.

```@docs
Main.ForwardDiffExt
```

## IntervalArithmetic extension

With the IntervalArithmetic extension, the Bessel functions on an interval argument are
enclosed with the ball arithmetic of [Arblib.jl](https://github.com/kalmarek/Arblib.jl).
`using IntervalArithmetic, Arblib` loads the extension. A line-parameter problem with an interval
input throws an error.

```@docs
Main.IntervalArithmeticExt
```

## Uncertain inputs

Uncertain values, of type `Measurement`, are accepted for any number of the data model and of
the problem. These numbers include a material property, a dimension of a cable design, a
placement in the system, a property of the earth and the operating temperature. The number type `T` of a
design is a `Measurement` when any of its numbers is uncertain, and the numbers of the problem
are promoted to the same type. In this
case, the computation returns `Z` and `Y` with uncertain real and imaginary parts.

The correlations between results that depend on the same uncertain input are retained by
Measurements. The line parameters of wires that share the same uncertain radius are
correlated.

## Standard deviation from the limits of an input

For an input that is known by its limits, such as a manufacturing tolerance or the range of the
earth resistivity, the standard deviation is not given but computed from the limits. The limits
are declared in a block of [`@parametric`](@ref), as described in
[Parametric studies](parametric.md), and the study [`LinearError`](@ref) computes the problem
with the resulting `Measurement` of each input:

```@docs; canonical = false
LineCableModels.ParametricInputs.deviation
```

The share of each input in the variance of a result is returned by [`sobol`](@ref), and its
correlation with the result by `cor` of Statistics, as described in
[Influence of the inputs](parametric.md#Influence-of-the-inputs).

## Deterministic controls

- The options are controls of the formulation or of the backend, and their numbers are
  deterministic, `Γ` included. A `Measurement` given as the number of an option throws a
  `MethodError` when the record of options is built. Where `Γ` is given by a medium, as an
  [`EarthLayer`](@ref), its properties can be uncertain in a problem with uncertain values, and
  their uncertainty is propagated.
- A formulation with a formula in the slot `modes` computes a problem of `Float64` numbers. With
  a `Measurement` or a dual number in the problem, the coaxial computation throws a
  `MethodError`.
- The finite-element backend computes the nominal problem and returns a result without
  uncertainty, as described in [Finite element solver](fem.md).

## Example

In the following example, the reference case `two_insulated_wires` is computed with uncertain
values of the wire radius and of the copper resistivity.

Define the materials and the cable design with the uncertain inputs:

```@example uncertainty
using LineCableModels, Measurements
copper = Material(:conductor;
    electric = (; rho = 1.7241e-8 ± 1.0e-10, mu_r = 0.999994, alpha = 0.00393)) # [Ω·m], [1/°C]
insulation = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3)) # [Ω·m]
metal = Terminal(:core, Solid(:core_metal, Circular(0.0425 ± 0.0005), copper)) # [m]
design = build(CableDesign, "insulated_wire", metal,
    Solid(:core_insulation, offset(metal, 1.0e-3), insulation)) # [m]
nothing # hide
```

Build the system of two wires and compute its line parameters:

```@example uncertainty
system = build(CableSystem, [design, design], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
    connections = [[:core => 1], [:core => 2]], id = "two_insulated_wires", line_length = 1.0)
frequencies = 10.0 .^ range(-1, 7; length = 101) # [Hz]
problem = LineParametersProblem(system, homogeneous(electric = (; rho = 0.1)); # [Ω·m]
    frequencies)
result = compute(problem, CoaxialFormulation())
k = argmin(abs.(result.frequencies .- 50.0))
Measurements.value(result.frequencies[k]) # [Hz]
```

Real and imaginary parts of the self impedance of the first wire at this frequency:

```@example uncertainty
(R = real(result.Z[1, 1, k]), X = imag(result.Z[1, 1, k])) # [Ω/m]
```

Real and imaginary parts of the self admittance of the first wire at this frequency:

```@example uncertainty
(G = real(result.Y[1, 1, k]), B = imag(result.Y[1, 1, k])) # [S/m]
```

Uncertainty of the self resistance:

```@example uncertainty
Measurements.uncertainty(real(result.Z[1, 1, k])) # [Ω/m]
```

## Tests of the propagation

The tests in `test/measurements/propagation.jl` compute the reference cases of two buried wires
and of the coaxial cable with uncertain inputs and check that:

- The nominal values of `Z` and `Y` equal the deterministic results within 1e-14 of the
  largest diagonal entry.
- The derivatives with respect to each input equal the finite differences of the deterministic
  computation within a relative 1e-5. The step is 1e-5 of the input, backward for the size of
  a strand and central for the other inputs.
- The uncertainties of independent inputs add as the root sum of squares. With one uncertain
  input shared by two wires, the uncertainty is √2 times that obtained with two independent
  inputs of the same value. Both hold within 1e-12.

## Computational cost

For each result evaluated inside the quadrature of the earth-return integrals, a list of
derivatives is stored, with one entry per uncertain input. Memory for these lists is allocated
at each evaluation of an integrand.
