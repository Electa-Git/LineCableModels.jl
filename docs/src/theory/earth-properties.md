# Earth properties

```@meta
CurrentModule = LineCableModels.Engine
```

The resistivity, the relative permittivity and the relative permeability of each earth layer at
each frequency are given by the constitutive relation of the slot `earth_properties`. The
properties of the air are its declared values at every frequency. The layers below the air are
then reduced to one homogeneous earth, used in the earth-return formulas, by the model of the
slot `equivalent_earth`.

## Problem media

The air and the equivalent earth at a frequency are the two media of the earth-return formulas.

```@docs
Medium
```

### Frequency-dependent earth properties

The soil relations describe the variation of the resistivity and of the relative permittivity
of an earth layer with the frequency. With the default relation, `:constant`, the properties of
each layer are its static values at every frequency, and its loss tangent `tanδ` is left out.
The relation `:lossy` adds the polarization loss to the conductivity of the layer, from its
static values. The other relations of `EarthProperties` give the whole conductivity of a soil
at the frequency, with its polarization loss, and the loss tangent of the layer is left out
there too.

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

### Homogeneous equivalent earth models

A layered earth is replaced by one homogeneous medium in the earth-return formulas. With the
default model, `:bottommost`, the equivalent earth is the deepest layer. With `:martins2020` and
`:xue2021`, it is computed from the properties of all the layers.

The reductions of `:martins2020` and `:xue2021` are validated on overhead conductors in their
sources. Where the resistivity of a model is not positive, the computation warns once, with the
number of these frequencies, the first and the last. The analytical computation then proceeds,
and the finite-element computation throws `DomainError`.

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
