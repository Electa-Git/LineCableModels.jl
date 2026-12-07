# Contents

```@meta
CurrentModule = LineCableModels.Engine
```

- [Matrix formulation](matrix.md) gives the transmission-line equations and the block assembly
  of the conductor matrices, with the reductions and the scan over the frequencies.
- [Conductors](conductors.md) gives the internal impedance of a tubular conductor and the
  resistivity at the operating temperature.
- [Dielectrics](dielectrics.md) gives the magnetic series term of a dielectric interval and the
  admittivity of insulators and semicons.
- [Earth return](earth.md) gives the earth-return formulas of cables in two half-spaces and the
  spectral integrals that they evaluate.
- [Earth properties](earth-properties.md) gives the soil laws of the frequency dependence of an
  earth layer and the equivalent earth of a layered model.

## Formulas

Each family below fills one slot of a formulation. A formula is selected by its identifier, and
its docstring gives its equations, its assumptions and its source.

### Internal-impedance formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.InternalImpedance)
```

### Resistivity laws

```@eval
Main.formulas(Main.LineCableModels.Engine.Resistivity)
```

### Insulation-impedance formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationImpedance)
```

### Insulation-admittance laws

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationAdmittance)
```

### Semicon-admittance laws

```@eval
Main.formulas(Main.LineCableModels.Engine.SemiconAdmittance)
```

### Shunt formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.Shunt)
```

### Earth-return formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthReturn)
```

### Soil laws and equivalent earths

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthProperties)
```

### Modal formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.Modes)
```
