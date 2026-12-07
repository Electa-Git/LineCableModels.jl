# Earth properties

```@meta
CurrentModule = LineCableModels.Engine
```

The law of the slot `earth_properties` gives the resistivity, the relative permittivity and the
relative permeability of each earth layer at each frequency. The properties of the air are its
declared values at every frequency. The model of the slot `equivalent_earth` then reduces the
layers below the air to one earth, which the earth-return formulas use. The default law, `:constant`, gives the static values of each layer at every frequency, and the
nine soil laws of `EarthProperties` give values that vary with it. The default model,
`:bottommost`, uses the deepest layer, and `:martins2020` and `:xue2021` reduce all the layers
to one equivalent layer.

The sources of both reductions validate them on overhead conductors. Where a model gives a
resistivity that is not positive, the computation proceeds and warns once, listing the
frequencies.

## Soil laws and equivalent earths

```@docs
EarthProperties
```

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthProperties)
```

```@autodocs
Modules = [EarthProperties]
Pages = ["earthproperties/$(id).jl" for id in EarthProperties.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [EarthProperties]
Pages = ["earthproperties/EarthProperties.jl"]
Order = [:constant, :type, :function]
Private = false
```

[Back to Contents](contents.md)
