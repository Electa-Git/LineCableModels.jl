# Harmonic studies

```@meta
CurrentModule = LineCableModels
```

The harmonic power flow and the harmonic hosting capacity of a network are computed by
[HarmonicPowerModels.jl](https://github.com/timmyfaraday/HarmonicPowerModels.jl). With the
extension for that package, the branches of the network are computed from the design, the laying and
the bonding of each cable or overhead line. A parameter of the design or of the earth can be
uncertain.

## Loading the extension

The extension is loaded by `using LineCableModels, HarmonicPowerModels`. It requires a release of
HarmonicPowerModels after 0.4.0, because that release has an extension of its own for version 0.1 of
this package. HarmonicPowerModels requires Julia 1.13.4 or later.

Both packages export the names `impedance`, `limits` and `terminals`, with different meanings. In a
session with both packages, import the one that you call:

```julia
using LineCableModels, HarmonicPowerModels
using LineCableModels: impedance
```

In a block of `@parametric`, `limits` is that of this package and does not have to be imported, as
described in [Parametric studies](parametric.md).

## Uncertain parameters and cable

A `ParameterBox` of HarmonicPowerModels gives each uncertain parameter a nominal value and an
interval. In the following box, the permittivity of the insulation and the earth resistivity are
uncertain:

```julia
box = ParameterBox(:eps_xlpe => (2.3, 2.25, 2.5), :rho => (100.0, 10.0, 1000.0, :log))
```

A cable is a function of a point of the box and of the frequency in Hz that returns a
[`LineParametersProblem`](@ref). The sheaths have connection indices of their own, 4 to 6, so that
they are conductors of the line and the route determines their bonding:

```julia
function cable(point, f)
    aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00403))
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = point.eps_xlpe))
    polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    design = @design "18/30 kV, 630 mm² Al" begin
        @terminal :core begin
            core(aluminum; r = 14.16e-3)
        end
        insulation(below, xlpe; t = 9.6e-3)
        @terminal :sheath begin
            sheath(below, copper; t = 0.3e-3)
        end
        jacket(below, polyethylene; t = 2.5e-3)
    end
    placements = trefoil(design; spacing = 2r_ex(boundary(design)), at = Placement(0.0, -1.0))
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => k, :sheath => 3 + k] for k in 1:3], id = "trefoil",
        line_length = 1.0)
    return LineParametersProblem(system, homogeneous(electric = (; rho = point.rho));
        frequencies = [f])
end
```

## Branches of the network

The constructor `UncertainLines(branches, formulation, box; f1 = 50.0)` takes a dictionary from the
number of a branch in the case to a named tuple:

| Key | Value |
| --- | --- |
| `problem` | the function of the cable, `problem(point, f)`, whose `point` contains the parameters named in `coordinates` |
| `route` | a function `route(line, point)` of the line parameters and the point that returns the route from the `fbus` to the `tbus` of the branch |
| `zbase` | the impedance base in Ω |
| `coordinates` | the names of the parameters given to `problem`, by default all those of the box |

The keyword `f1` is the fundamental frequency in Hz. The route is built by the functions of
[Line models](theory/line-models.md). In the following network, branch 1 is a cable of 12 km with
cross-bonded sheaths in eight major sections, and branch 2 is a cable of 3.5 km of the same design
with sheaths grounded at its two ends:

```julia
crossbonding(line, point) = repeat(crossbonded(line, (500, 500, 500), :sheath), 8)
solid(line, point) = bothends(line, 3.5e3, :sheath)

zbase = 30.0^2 / 100
lines = UncertainLines(
    Dict(1 => (problem = cable, route = crossbonding, zbase = zbase),
        2 => (problem = cable, route = solid, zbase = zbase)),
    CoaxialFormulation(), box)
```

The object `lines` is the argument of `solve_rhhc` for the uncertain lines. The line models at the
nominal point are the keyword `line_models` of `harmonic_data`:

```julia
nominal = lines.lines(nominal_point(box))
data = harmonic_data(case; harmonics = [1, 5, 7], line_models = nominal)
```

The line parameters are computed once for each cable, frequency and value of its `coordinates`, and
all branches with the same `problem` share them. When a parameter is read by the route alone, such as
an uncertain length, leave it out of `coordinates`. If `problem` reads a parameter that `coordinates`
does not name, Julia throws a `FieldError` with the name of the parameter.

For `solve_rhhc`, give a [`CoaxialFormulation`](@ref). With [`FEM`](@ref) it throws an
`ArgumentError`, because it computes several points of the box at once and the
[finite-element backend](fem.md) computes one at a time. The function `harmonic_data` takes the line
models of both.

## Circuit of a branch

At each harmonic order, a branch has the exact π circuit of its route in one sequence, by
[`fortescue`](@ref LineCableModels.Engine.LineModels.fortescue). HarmonicPowerModels solves each
sequence alone, with one series impedance per branch and one half of the shunt admittance at each
end:

- The series impedance is that of the current into the last end, the `tbus`. In a cross-bonded cable
  it differs from that of the first end, and the difference increases with the harmonic order and with
  the length of a major section. Declare the end of the load as the `tbus`, and use the model of a
  cross-bonded cable up to the 25th harmonic.
- The shunt admittance at each end is the mean of those of the two ends of the route.
- The couplings between the sequences are left out. They are zero for transposed phases.

A route has three conductors at its two ends, the phases. Any other number throws an
`ArgumentError`, such as that of a cable whose sheaths are not grounded.
