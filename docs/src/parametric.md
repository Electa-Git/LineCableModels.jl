# Parametric studies

```@meta
CurrentModule = LineCableModels
```

A parametric study computes a problem at several values of its inputs, with one or several
formulations. The problem is written as for one computation, inside a block of
[`@parametric`](@ref), and each input that varies is declared by `in`. The study is computed by the
same call, `compute(problem, formulation)`.

## Declaration of the inputs

In the block below, the thickness of the insulation has a nominal value with limits, and the
resistivity of the earth has a list of values:

```@example parametric
using LineCableModels
copper = Material(:conductor;
    electric = (; rho = 1.7241e-8, alpha = 0.00393)) # [Ω·m], [1/°C]
xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5)) # [Ω·m]

problem = @parametric begin
    cable = @design "insulated_wire" begin
        @terminal :core begin
            core(copper; r = 10.0e-3) # [m]
        end
        insulation(below, xlpe; t = 5.0e-3 in percent(-5, 10)) # [m]
    end
    system = @system "pair" begin # [m]
        @at cable (0.0, -1.0) core = 1 # [m]
        @at cable (0.2, -1.0) core = 2 # [m]
    end
    LineParametersProblem(system,
        homogeneous(electric = (; rho in [10.0, 100.0, 1000.0])); # [Ω·m]
        frequencies = [50.0, 1.0e3]) # [Hz]
end
```

An input has a nominal value with limits, or a list of values:

| Declaration | Values of the input |
| --- | --- |
| `t = 5.0e-3 in percent(-5, 10)` | nominal value 5 mm, with limits 5 % below and 10 % above it |
| `rho = 100.0 in limits(10, 1000; scale = :log)` | nominal value 100 Ω·m, with limits in the unit of the input |
| `rho in [10.0, 100.0, 1000.0]` | each value of the list |
| `rho in logrange(10, 1000; length = 9)` | each value of a range |
| `(rho, eps_r) in [(10.0, 30.0), (100.0, 10.0)]` | two inputs that change together, one pair of the list at each point |

A declaration is written on a line of the block, in a keyword of a function, in an argument of a
macro such as `spacing in [0.1, 0.2]` in [`@trefoil`](@ref), or after the semicolon of a named tuple
such as `electric = (; rho in [10.0, 100.0])`. The name of an input is that of the variable, of the
keyword or of the field. A coordinate of [`@at`](@ref) has no name, so its input is declared on a line
of its own:

```julia
depth = 1.0 in limits(0.8, 1.2) # [m]
system = @system "pair" begin
    @at cable (0.0, -depth) core = 1
    @at cable (0.2, -depth) core = 2
end
```

An input used at several places of the problem is declared once in this way. A second input with
the same name throws an error.

Inputs in parentheses are on one axis of the study. Three pairs of the resistivity and the
relative permittivity of the earth give three problems:

```@example parametric
soils = @parametric begin
    cable = @design "insulated_wire" begin
        @terminal :core begin
            core(copper; r = 10.0e-3) # [m]
        end
        insulation(below, xlpe; t = 5.0e-3) # [m]
    end
    system = @system "wire" begin # [m]
        @at cable (0.0, -1.0) core = 1 # [m]
    end
    earth = homogeneous(
        electric = (; (rho, eps_r) in [(10.0, 30.0), (100.0, 10.0), (1000.0, 5.0)])) # [Ω·m]
    LineParametersProblem(system, earth; frequencies = [50.0]) # [Hz]
end
compute(soils, CoaxialFormulation()).inputs # [Ω·m]
```

Two lists of the same length are paired by `(rho, eps_r) in zip(resistivities, permittivities)`.

Without `in`, the block returns its last value, here the ordinary problem.

## Values of the inputs with limits

Each value of a list is computed. The values of the inputs with limits are given by the study,
the third argument of `compute`:

| Study | Values of the inputs with limits |
| --- | --- |
| none | nominal values |
| [`Combinatorial`](@ref)`(t = 5, rho = 9)` | 5 evenly spaced values of `t` and 9 of `rho`, with the nominal value added where it is none of them. The other inputs have their nominal values. |
| [`Combinatorial`](@ref)`(5)` | 5 evenly spaced values of every input |
| [`MonteCarlo`](@ref)`(2000)` | 2000 random draws, uniform between the limits |
| [`MonteCarlo`](@ref)`(2000; max_rejections = 5000)` | random draws until the wires of 2000 cables fit, see [Wires that do not fit](@ref) |
| [`LinearError`](@ref)`()` | nominal values with the standard deviation that follows from the limits, after `using Measurements` |

The values are evenly spaced, or uniform, on the scale of the input. The scale is `:linear`, or
`:log` with `scale = :log`. `Combinatorial(2; nominal = false)` computes the limits alone.

```@example parametric
results = compute(problem, CoaxialFormulation(), Combinatorial(t = 3))
```

The results are an array with one axis per list and per input with evenly spaced values, in the
order of the inputs in the block. The draws of `MonteCarlo` are the last axis, after those of
the lists. The field `inputs` contains the values of the inputs of each result:

```@example parametric
results.inputs[2, 1] # [m], [Ω·m]
```

```@example parametric
[imag(result.Y[1, 1, 1]) for result in results] # [S/m] at 50 Hz
```

A study without a list, without evenly spaced values and without draws has one result, `results[]`,
a [`LineParameters`](@ref) as for the ordinary problem. A dot applies a function of a result to the
results of every study: `f.(results)` is then a number.

### Wires that do not fit

The wires of an armor or of a screen lie side by side on the layer inside them. Between the limits of
the dimensions, there can be cables whose wires would overlap. Such a cable cannot be built, and it
stops the study with an [`OverlapError`](@ref LineCableModels.DataModel.OverlapError). `MonteCarlo` with
`max_rejections` rejects the draw in place of it, and draws all inputs again:

```@example parametric
using Random: Xoshiro

armored = @parametric begin
    d = 2.0e-3 in percent(-10, 10) # [m]
    cable = @design "armored_wire" begin
        @terminal :core begin
            core(copper; r = 10.0e-3) # [m]
        end
        insulation(below, xlpe; t = 5.0e-3 in percent(-10, 10)) # [m]
        @terminal :armor begin
            wires(below, copper; shape = Circular(d / 2), n = 50, lay = LayRatio(10))
        end
    end
    system = @system "wire" begin # [m]
        @at cable (0.0, -1.0) core = 1 armor = 2 # [m]
    end
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); # [Ω·m]
        frequencies = [50.0]) # [Hz]
end
accepted = compute(armored, CoaxialFormulation(),
    MonteCarlo(100; rng = Xoshiro(1), max_rejections = 1000))
accepted.rejections
```

- The study has 100 accepted cables. The field `rejections` contains the number of rejected draws.
- At `max_rejections` rejected draws, the study stops with the error of the last one. The log message
  contains the numbers of accepted and of rejected draws.
- Only wires, strands and strips that do not fit on their circle are a reason to reject a draw. Every
  other error stops the study, such as cores that overlap on a circle of fixed radius. The radius of
  cores that touch is written with the thickness of their insulation.
- The wires fit when their declared cross-sections do not overlap. On their helix, they are wider along
  the circle by the factor [`overlength`](@ref), 1.048 at the lay ratio of 10 in this example. A
  clearance for this width is declared with the keyword `gap_frac` of [`wires`](@ref) and
  [`tape`](@ref), as in `gap_frac = overlength(lay, r) - 1` for a course at the radius `r`.
- The draws are the same for each combination of the lists. A draw is rejected when the wires do not fit
  at one of the combinations. With `n in [40, 50]` wires, the results of the 40 wires are those of the
  cables on which 50 wires fit too.

The accepted cables have the distribution of the inputs under the condition that the wires fit. In this
distribution, the inputs are not independent: a thick wire is accepted on a thick insulation more often
than on a thin one. `LinearError` keeps the independent inputs. When draws are rejected, its standard
deviation is that of another set of cables.

### Standard deviation of the inputs

With `LinearError`, the standard deviation of an input is that of the uniform distribution
between its limits, `(upper - lower) / (2√3)` on a linear scale. The propagation is described in
[Uncertainty quantification](uncertainty.md).

## Influence of the inputs

The share of each input with limits in the variance of a quantity is its first-order Sobol index. It
is returned by [`sobol`](@ref) from the results of `LinearError` or of `MonteCarlo`. The quantity is
a function of a [`LineParameters`](@ref), here the capacitance of a buried wire:

```@example parametric
using Measurements, Statistics

wire = @parametric begin
    xlpe = Material(:insulator;
        electric = (; rho = 1.97e14, eps_r = 2.5 in percent(-10, 10))) # [Ω·m]
    cable = @design "insulated_wire" begin
        @terminal :core begin
            core(copper; r = 10.0e-3 in percent(-2, 2)) # [m]
        end
        insulation(below, xlpe; t = 5.0e-3 in percent(-10, 10)) # [m]
    end
    system = @system "wire" begin # [m]
        @at cable (0.0, -1.0) core = 1 # [m]
    end
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); # [Ω·m]
        frequencies = [50.0]) # [Hz]
end
capacitance(line) = imag(line.Y[1, 1, 1]) / (2π * 50) # [F/m]

linear = compute(wire, CoaxialFormulation(), LinearError())
sobol(capacitance, linear)
```

```@example parametric
random = compute(wire, CoaxialFormulation(), MonteCarlo(1000; rng = Xoshiro(1)))
sobol(capacitance, random)
```

With `LinearError`, the indices follow from the derivatives at the nominal values. With
`MonteCarlo`, they follow from the values of the quantity between the limits. The two differ where
the derivative does not describe the quantity between the limits, such as near a maximum, or for
the bedding of an armored cable that is as thick as declared until its wires require more.

The correlation of the quantity with each input is returned by `cor` of Statistics. Its sign is that
of the change of the quantity when the input increases:

```@example parametric
cor(capacitance, random)
```

When draws are rejected, the inputs of the accepted cables depend on each other. The index of `sobol` is
then the correlation ratio of the quantity and the input. It contains the influence of the other inputs
that change with this one, and the indices of all inputs are no longer shares with the sum 1.

A quantity can be an array. With `line -> imag.(line.Y)`, the values of each input are an array with
the axes of `Y`, followed by those of the lists and of the formulas.

## Statistics of the random values

[`draws`](@ref) returns the random values of a quantity, with one vector per entry. The functions of
Statistics are applied to each vector with a dot:

```@example parametric
B(line) = imag.(line.Y) # [S/m]
values = draws(B, random)
(mean = mean.(values), std = std.(values), quantile = quantile.(values, 0.95)) # [S/m]
```

Any function of a vector is applied in the same way, such as `skewness` of StatsBase. The random
values of the inputs are returned by `draws(random)`, in the same order:

```@example parametric
extrema(draws(random).t) # [m]
```

## Selection of the formulas

In a block of [`@formulation`](@ref), a list of formulas is given in the same way:

```@example parametric
formulations = @formulation begin
    earth_impedance in (:martins2026, :pollaczek1926, :saad1996)
    earth_admittance = :ideal
end
results = compute(problem, formulations)
```

The options of a formula are varied by a list too, as `epsilon_dry in [2.5, 5.0]` in the options of
`:datsios2019`. They do not take limits.

The formulas are the last axes of the results, and the field `formulas` contains those of each
result. Each problem is built once and computed with each formulation.

With lists in more than one slot, all combinations of their formulas are computed. Formulas that
are selected in pairs are given as a vector of formulations. An ordinary problem is computed with
several formulations in the same way:

```julia
compute(problem, [CoaxialFormulation(),
    CoaxialFormulation(earth_impedance = :pollaczek1926, earth_admittance = :ideal)])
```

## Options of the computation

The options of the backend are keywords of `compute`, as for one problem. An option given as a
function has at each point the value that the function returns for it. In a study by finite
elements, the absorbing layers can depend on the position of the wire and on the resistivity of the
earth:

```julia
absorbing(point) = point.y > 0 ? (PmlSideLayers = 150, PmlTopLayers = 150) : (;)
compute(problem, FEM(); overrides = absorbing)
```

## Problem from a function

A function that returns a problem is called after `@parametric`, with its inputs declared in the
call:

```julia
problem = @parametric pair(rho in [10.0, 100.0], depth = 1.0 in limits(0.8, 1.2))
```

## Evaluation of the block

- The values and the limits of the inputs are evaluated once, before the lines of the block.
  They can use the variables set before the block. An input whose values use a variable set in the
  block throws an error.
- The lines of the block are evaluated for each point of the study. A cable that does not depend
  on the inputs is declared before the block, and is then built once.
- The variables set in the block are local to it, as in a function. A variable that an `if` of the
  block changes is first set in the block.
- In `name = value in limits(lower, upper)`, `limits` and `percent` are those of this package, also
  when another loaded package exports these names.
- `name in list` declares an input on a line of the block, after a semicolon, and among the
  arguments of a function or a macro of this package. In any other place it is the test of
  membership of Julia, as in `@assert layout in (:flat, :trefoil)`. In a call of another function,
  the input is written after the semicolon, `soil(; rho in [10.0, 100.0])`.
- `name = value in list` throws an error. A variable with the result of a test of membership is set
  before the block.

## Points between the limits

[`ParametricBuilder`](@ref LineCableModels.ParametricInputs.ParametricBuilder), the type returned
by a block with inputs, has the field `inputs`, and the field `build`, the function that returns
the problem at a point. When all inputs have limits, `LineCableModels.point(problem.inputs, ξ)`
returns the point at the positions `ξ` of the inputs, each from -1 at the lower limit to 1 at the
upper limit. An optimization over the limits, or a derivative by ForwardDiff, is written with
these two functions:

```@example parametric
study = @parametric begin
    cable = @design "insulated_wire" begin
        @terminal :core begin
            core(copper; r = 10.0e-3) # [m]
        end
        insulation(below, xlpe; t = 5.0e-3 in percent(-5, 10)) # [m]
    end
    system = @system "wire" begin # [m]
        @at cable (0.0, -1.0) core = 1 # [m]
    end
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); # [Ω·m]
        frequencies = [50.0]) # [Hz]
end
susceptance(ξ) = imag(compute(study.build(LineCableModels.point(study.inputs, ξ)),
    CoaxialFormulation()).Y[1]) # [S/m]
susceptance([-1.0]), susceptance([1.0]) # [S/m]
```

The inputs and their points are documented in the [API reference](reference.md).
