# Contents

```@meta
CurrentModule = LineCableModels.Engine
```

- [Matrix formulation](matrix.md): transmission-line equations, block assembly of the
  conductor matrices, reductions and scan over the frequencies.
- [Conductors](conductors.md): internal impedance of a tubular conductor and resistivity at the
  operating temperature.
- [Dielectrics](dielectrics.md): magnetic series term of a dielectric interval and admittivity
  of insulators and semicons.
- [Earth return](earth.md): earth-return formulas of cables in two half-spaces and their
  spectral integrals.
- [Earth properties](earth-properties.md): soil laws of the frequency dependence of an earth
  layer and equivalent earth of a layered model.

## Formulas

The formulas of each family below are selected in the slots of a formulation by their
identifiers. The equations, the assumptions and the source of each formula are documented in
its docstring.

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

### Soil laws

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthProperties)
```

### Models of the equivalent earth

```@eval
Main.formulas(Main.LineCableModels.Engine.EquivalentEarth)
```

### Modal formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.Modes)
```
