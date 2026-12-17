# Dielectrics

```@meta
CurrentModule = LineCableModels.Engine
```

The dielectric layers between a conductor and the next conductor outward form its interval.
A series term of the magnetic field in the interval is added to the loop impedance of the
conductor [Ametani1980](@cite), with the relative permeability `mu_r_ins` of the interval, the
mean of its layers weighted by ``\log(r_\mathrm{ex} / r_\mathrm{in})``. The axial field of a laid
conductor is a separate term of the [matrix formulation](matrix.md).

Each layer also has an admittivity ``\hat{y}``. The potential coefficients inside the cable
are computed from these admittivities with the shunt formula, by the series chain of the layers
given on the [matrix formulation](matrix.md) page. The admittivity of an insulator follows the law of
`insulation_admittance`, and that of a semicon the law of `semicon_admittance`, by the class of
its material. The law `:lossless`, the default of both slots, omits conduction and polarization
loss. In the law `:lossy`, they are included from the fields `rho` and `tan_delta` of the
material.

## Insulation impedance

```@docs
InsulationImpedance
```

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationImpedance)
```

```@autodocs
Modules = [InsulationImpedance]
Pages = ["insulationimpedance/$(id).jl" for id in InsulationImpedance.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [InsulationImpedance]
Pages = ["insulationimpedance/InsulationImpedance.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Insulation admittance

```@docs
InsulationAdmittance
```

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationAdmittance)
```

```@autodocs
Modules = [InsulationAdmittance]
Pages = ["insulationadmittance/$(id).jl" for id in InsulationAdmittance.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [InsulationAdmittance]
Pages = ["insulationadmittance/InsulationAdmittance.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Semicon admittance

```@docs
SemiconAdmittance
```

```@eval
Main.formulas(Main.LineCableModels.Engine.SemiconAdmittance)
```

```@autodocs
Modules = [SemiconAdmittance]
Pages = ["semiconadmittance/$(id).jl" for id in SemiconAdmittance.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [SemiconAdmittance]
Pages = ["semiconadmittance/SemiconAdmittance.jl"]
Order = [:constant, :type, :function]
Private = false
```

[Back to Contents](contents.md)
