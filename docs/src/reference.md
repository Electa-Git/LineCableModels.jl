# API reference

```@meta
CurrentModule = LineCableModels
```

The public names of the package are listed below, module by module. The formula families of the
engine, the bundle reduction, the scan and the functions that the families extend are documented on
the [theory pages](theory/contents.md). The line models are documented in
[Line models](theory/line-models.md).

## LineCableModels

```@autodocs
Modules = [LineCableModels]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Commons

```@autodocs
Modules = [LineCableModels.Commons]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
Filter = t -> !(t in (LineCableModels.Commons.integrate, LineCableModels.Commons.initialize_buffers))
```

```@autodocs
Modules = [LineCableModels.Commons]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## ParametricInputs

```@autodocs
Modules = [LineCableModels.ParametricInputs]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels.ParametricInputs]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Materials

```@autodocs
Modules = [LineCableModels.Materials]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels.Materials]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Earth

```@autodocs
Modules = [LineCableModels.Earth]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels.Earth]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## BaseGeometry

```@autodocs
Modules = [LineCableModels.BaseGeometry]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels.BaseGeometry]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## DataModel

```@autodocs
Modules = [LineCableModels.DataModel]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [LineCableModels.DataModel]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Engine

```@autodocs
Modules = [LineCableModels.Engine]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
Filter = t -> !(t in (LineCableModels.Engine.impedance!, LineCableModels.Engine.potential!, LineCableModels.Engine.evaluate!, LineCableModels.Engine.Λ, LineCableModels.Engine.initialize_buffers, LineCableModels.Engine.admittivity, LineCableModels.Engine.BundleReduction, LineCableModels.Engine.KronReduction, LineCableModels.Engine.Medium, LineCableModels.Engine.SurfaceCurrent, LineCableModels.Engine.BoundaryCharge, LineCableModels.Engine.factorize!, LineCableModels.Engine.Computation, LineCableModels.Engine.init, LineCableModels.Engine.solve!, LineCableModels.Engine.step!, LineCableModels.Engine.stepfrequency!, LineCableModels.Engine.modal!, LineCableModels.Engine.roots!, LineCableModels.Engine.regular!, LineCableModels.Engine.objective!, LineCableModels.Engine.SommerfeldIntegral, LineCableModels.Engine.integrate))
```

```@autodocs
Modules = [LineCableModels.Engine]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## ATPDraw

```@autodocs
Modules = [LineCableModels.ATPDraw]
Order = [:module, :function]
```

## Gmsh extension

```@autodocs
Modules = [Main.GmshExt]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [Main.GmshExt]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Makie extension

```@autodocs
Modules = [Main.MakieExt]
Order = [:module, :constant, :type, :function, :macro]
Public = true
Private = false
```

```@autodocs
Modules = [Main.MakieExt]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

## Index

```@index
```
