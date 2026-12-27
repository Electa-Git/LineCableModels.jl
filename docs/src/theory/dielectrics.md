# Dielectrics

```@meta
CurrentModule = LineCableModels.Engine
```

A series term of the magnetic field in each dielectric layer between a conductor and the next
conductor outward is added to the loop impedance of the conductor [Ametani1980](@cite), with the relative permeability of the layer. The axial field of
a laid conductor is a separate term of the [matrix formulation](matrix.md).

Each layer also has an admittivity ``\hat{y}``. The potential coefficients inside the cable
are computed from these admittivities with the shunt formula, by the series chain of the
layers given on the [matrix formulation](matrix.md) page. The admittivity of an insulator
follows the relation of `insulation_admittance`, and that of a semicon the relation of
`semicon_admittance`, by the class of its material. The relation `:lossless`, the default of
both slots, omits conduction and polarization loss. In the relation `:lossy`, they are
included from the electrical resistivity `ρ` and the loss tangent `tanδ` of the material, two
fields of [`Electric`](@ref LineCableModels.Materials.Electric).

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
