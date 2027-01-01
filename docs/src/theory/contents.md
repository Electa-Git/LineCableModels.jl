# Contents

```@meta
CurrentModule = LineCableModels.Engine
```

The series-impedance and shunt-admittance matrices of a line or cable system combine the
contributions of the conductors, the dielectrics, the air and the earth. The theory pages are
organized according to these contributions. The first page describes the transmission-line
equations and the assembly of the matrices. The following pages describe the formulas of each
contribution, from the conductors outward to the earth, and the material properties on which
they depend. The last two pages describe the modes of the line and the models of a line between
its two ends. The available formulas are listed by
family in the [Formulation index](@ref).

- [Matrix formulation](matrix.md): transmission-line equations, block assembly of the
  conductor matrices, bundle reduction and frequency scan.
- [Conductors](conductors.md): internal impedance of a tubular conductor and resistivity at the
  operating temperature.
- [Dielectrics](dielectrics.md): magnetic series term of a dielectric interval and admittivity
  of insulators and semicons.
- [Earth return](earth.md): earth-return formulas of cables in two half-spaces and their
  spectral integrals.
- [Earth properties](earth-properties.md): frequency-dependent properties of an earth layer and
  homogeneous equivalent earth models of a layered earth.
- [Modal analysis](modes.md): eigenvalues of the matrix product, roots of the modal equation
  and mode tracking.
- [Line models](line-models.md): exact and nominal π circuits of a line in sections, with the
  bonding of its sheaths, its transposition and its symmetrical components.

## Formulation index

The formulas of each family below are selected in the slots of a formulation by their
identifiers. The equations, the assumptions and the source of each formula are documented in
its docstring.

### Internal-impedance formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.InternalImpedance)
```

### Resistivity relations

```@eval
Main.formulas(Main.LineCableModels.Engine.Resistivity)
```

### Insulation-impedance formulas

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationImpedance)
```

### Insulation-admittance relations

```@eval
Main.formulas(Main.LineCableModels.Engine.InsulationAdmittance)
```

### Semicon-admittance relations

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

### Frequency-dependent earth properties

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthProperties)
```

### Homogeneous equivalent earth models

```@eval
Main.formulas(Main.LineCableModels.Engine.EquivalentEarth)
```

### Mode-tracking algorithms

```@eval
Main.formulas(Main.LineCableModels.Engine.Modes)
```
