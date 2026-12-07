# Conductors

```@meta
CurrentModule = LineCableModels.Engine
```

A coaxial formulation represents each terminal of a cable by a tubular conductor of inner radius
``r_\mathrm{in}`` and outer radius ``r_\mathrm{ex}``, a solid conductor when
``r_\mathrm{in} = 0``. The internal impedance of the tube is the electromagnetic response
inside the metal, given by three surface terms per unit length
[Schelkunoff1934](@cite): the inner surface impedance, the outer surface impedance and the
transfer impedance through the wall. The default formula, `:schelkunoff1934`, computes them
from the Bessel functions of the field in the metal. The formula `:wedepohl1973` uses the
closed forms of Wedepohl and Wilcox for a thin tube and for a solid conductor
[Wedepohl1973](@cite). The loop recursion of the
[matrix formulation](matrix.md) adds the outer surface impedance of a conductor and the inner
surface impedance of the next conductor outward to the loop impedance of the conductor. The
loop impedance less the transfer impedance is added to the entries between the conductor and
each conductor inside it.

Currents off a conductor's axis set up a field that varies around that axis as
``\cos n\varphi``, at a harmonic order ``n``. Above order 0, the net current of such a field
is zero. The surface impedances at an order relate the axial electric field to the field
``H_\varphi`` at the two surfaces [Schelkunoff1934](@cite), [Kane1995](@cite). The formula
`:schelkunoff1934` gives them at every order, and at ``n = 0`` they are the three above.

A stranded conductor or an armor is represented by the equivalent tube of its terminal. The data
model reduces the conductive regions of a terminal to one region, with their direct-current
resistance and geometric mean radius. Inside a round outline, that region is the tube, and
it spans the conductive regions. For any other outline, the coaxial input uses the cylinder
with the area and the perimeter of the region. The cylinder preserves the resistance and the
geometric mean radius. A strand on a helix is longer than the cable by its overlength, so
the resistance of the tube includes it, as [Cable data model](../data-model.md) describes.

The resistivity of each conductor follows from its material at the operating temperature of
the problem by the resistivity law, before the surface impedances are computed. The
admittivity of the conductor is ``\hat{y} = 1/\rho(\theta) + s \varepsilon_0 \varepsilon_r``,
with its relative permittivity ``\varepsilon_r`` and the complex frequency
``s = \mathrm{j} 2 \pi f``.

## Internal impedance

```@docs
InternalImpedance
```

```@eval
Main.formulas(Main.LineCableModels.Engine.InternalImpedance)
```

```@autodocs
Modules = [InternalImpedance]
Pages = ["internalimpedance/$(id).jl" for id in InternalImpedance.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [InternalImpedance]
Pages = ["internalimpedance/InternalImpedance.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Resistivity

```@docs
Resistivity
```

```@eval
Main.formulas(Main.LineCableModels.Engine.Resistivity)
```

```@autodocs
Modules = [Resistivity]
Pages = ["resistivity/$(id).jl" for id in Resistivity.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [Resistivity]
Pages = ["resistivity/Resistivity.jl"]
Order = [:constant, :type, :function]
Private = false
```

[Back to Contents](contents.md)
