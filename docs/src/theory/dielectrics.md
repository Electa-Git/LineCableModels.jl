# Dielectrics

```@meta
CurrentModule = LineCableModels.Engine
```

The dielectric layers between a conductor and the next conductor outward form its interval.
The magnetic field in the interval adds a series term to the loop impedance of the conductor
[Ametani1980](@cite), with the relative permeability `mu_r_ins` of the interval. For a
stranded conductor, that permeability includes the solenoid factor of the helical current of
its wires, as [Cable data model](../data-model.md) describes.

Each layer also has an admittivity ``\hat{y}``, which the shunt formula reads to build the
potential coefficients inside the cable by the series chain of the layers, which the
[matrix formulation](matrix.md) page gives. An insulator takes the law of
`insulation_admittance` and a semicon the law of `semicon_admittance`, by the class of its
material.
The law `:lossless`, the default of both slots, leaves out conduction and polarization loss.
The law `:lossy` adds them from the fields `rho` and `tan_delta` of the material.

## Insulation impedance

```@autodocs
Modules = [InsulationImpedance]
Order = [:module, :constant, :type, :function]
Public = true
Private = false
```

```@autodocs
Modules = [InsulationImpedance]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Insulation admittance

```@autodocs
Modules = [InsulationAdmittance]
Order = [:module, :constant, :type, :function]
Public = true
Private = false
```

```@autodocs
Modules = [InsulationAdmittance]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Semicon admittance

```@autodocs
Modules = [SemiconAdmittance]
Order = [:module, :constant, :type, :function]
Public = true
Private = false
```

```@autodocs
Modules = [SemiconAdmittance]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

[Back to Contents](contents.md)
