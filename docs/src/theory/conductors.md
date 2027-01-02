# Conductors

```@meta
CurrentModule = LineCableModels.Engine
```

In a coaxial formulation, each terminal of a cable is represented by a tubular conductor of
inner radius ``r_\mathrm{in}`` and outer radius ``r_\mathrm{ex}``, a solid conductor when
``r_\mathrm{in} = 0``. The internal impedance of the tube is the electromagnetic response
inside the metal, given by three surface terms per unit length
[Schelkunoff1934](@cite): the inner surface impedance, the outer surface impedance and the
transfer impedance through the wall. With the default formula, `:schelkunoff1934`, they are
computed from the Bessel functions of the field in the metal. The formula `:wedepohl1973`
consists of the closed forms of Wedepohl and Wilcox for a thin tube and for a solid conductor
[Wedepohl1973](@cite). In the loop recursion of the [matrix formulation](matrix.md), the outer
surface impedance of a conductor and the inner surface impedance of the next conductor outward
are added to the loop impedance of the conductor. The
loop impedance less the transfer impedance is added to the entries between the conductor and
each conductor inside it.

Currents off a conductor's axis set up a field that varies around that axis as
``\cos n\varphi``, at a harmonic order ``n``. Above order 0, the net current of such a field
is zero. The surface impedances at an order relate the axial electric field to the field
``H_\varphi`` at the two surfaces [Schelkunoff1934](@cite), [Kane1995](@cite). They are given
by the formula `:schelkunoff1934` at every order, and at ``n = 0`` they are the three above.

A stranded conductor or an armor is represented by the equivalent tube of its terminal. In the
data model, the conductive regions of a terminal are reduced to one region, with their
direct-current resistance and geometric mean radius. Inside a round outline, that region is the
tube, and it spans the conductive regions. For any other outline, the tube of the coaxial input
is the cylinder with the area and the perimeter of the region. The cylinder has the resistance
and the geometric mean radius of the region. A strand on a helix is longer than the cable by its
overlength, so the resistance of the tube includes it, as described in
[Cable data model](../data-model.md).

A solid conductor of another outline that lies beside other conductors in one cable has the impedance of
its own cross-section. It is computed between the segments of the outline, as described in
[Matrix formulation](matrix.md), from the Green's function of the field in the metal.

The resistivity of each conductor follows from its material at the operating temperature of
the problem by the resistivity relation, before the surface impedances are computed. The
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

```@autodocs
Modules = [Resistivity]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

[Back to Contents](contents.md)
