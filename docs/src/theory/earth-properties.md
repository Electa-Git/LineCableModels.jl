# Earth properties

```@meta
CurrentModule = LineCableModels.Engine
```

The resistivity, the relative permittivity and the relative permeability of each earth layer at
each frequency are given by the law of the slot `earth_properties`. The properties of the air
are its declared values at every frequency. The layers below the air are then reduced to one
earth, used in the earth-return formulas, by the model of the slot `equivalent_earth`. With
the default law, `:constant`, the properties of each layer are its static values at every
frequency, and with the nine soil laws of `EarthProperties` they vary with the frequency. With
the default model of `EquivalentEarth`, `:bottommost`, the equivalent earth is the
deepest layer, and with `:martins2020` and `:xue2021` all the layers are reduced to one
equivalent layer.

Both reductions are validated on overhead conductors in their sources. Where the resistivity of
a model is not positive, the computation warns once, with the number of these frequencies, the
first and the last. The analytical computation then proceeds, and the finite-element
computation throws `DomainError`.

## Media of the line

The air and the equivalent earth at a frequency are the two media of the earth-return formulas.

```@docs
Medium
```

## Soil laws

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

## Equivalent earth

```@docs
EquivalentEarth
```

```@eval
Main.formulas(Main.LineCableModels.Engine.EquivalentEarth)
```

```@autodocs
Modules = [EquivalentEarth]
Pages = ["equivalentearth/$(id).jl" for id in EquivalentEarth.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [EquivalentEarth]
Pages = ["equivalentearth/EquivalentEarth.jl"]
Order = [:constant, :type, :function]
Private = false
```

[Back to Contents](contents.md)
