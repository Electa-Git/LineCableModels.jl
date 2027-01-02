# Earth return

```@meta
CurrentModule = LineCableModels.Engine
```

## Physical model

The air above the interface `y = 0` and the earth below it are homogeneous half-spaces, each
with its resistivity ``\rho``, relative permittivity ``\varepsilon_r`` and relative
permeability ``\mu_r``. A layered earth is represented by its equivalent earth, as described
in [Earth properties](earth-properties.md). Each cable is a source of
circumferential currents on its exterior circle, which lies wholly in one medium. A pair of
cables lies in the air, in the earth or across the interface, a mixed pair.

The earth-return impedance `Zg`, the earth-return potential coefficients `Pg`, or both, are
given by an earth-return formula, from the exterior surfaces of the cables. They are the
matrices ``\mathbf Z_{\mathrm{ext}}`` and ``\mathbf P_{\mathrm{ext}}`` of the
[matrix formulation](matrix.md), whose entries are added to those of the conductors of each row
and column. The pairs to which each formula applies are listed in
[Line parameters](../computing.md).

The air or the earth begins at the outer surface of each cable. Two conductors of one cable have
the earth-return impedance and potential coefficient of that cable.

A cable with metal around its cores acts on the others as one current and one charge on its
axis. It has one row in `Zg` and one in `Pg`. A cable without that metal has one row in `Zg` for
each core, because the magnetic field of the core passes the filler and the jacket. The impedance
between the cores of two such cables is that between their own places. The cable has one row in
`Pg`, with its charge on its axis, because the cores screen each other's electric field.

The default formula, `:martins2026`, applies to all pairs, for both quantities. The
circumferential currents of the cables are accounted for in full through its current matrix
``\mathbf T``. The fields vary along the line as ``e^{-\Gamma x}``, with a prescribed
longitudinal wavenumber ``\Gamma``, zero by default.

The other formulas are classical expressions of the literature, each with the assumptions
stated in its docstring below. In them, each cable is represented by a line source at its
center, with the current matrix ``\mathbf T = \mathbf I``. Of these, `:xue2018` and `:pettersson1999` depend on
the prescribed ``\Gamma``, and so does `:martins2024`.

The fields of each medium are spectral integrals over the real line of the transverse
wavenumber. In a spectral formula, they are evaluated on a complex path. The constructor of
[`SommerfeldIntegral`](@ref) builds the path from the coefficients of the integrand, and
[`integrate`](@ref) evaluates each integral by adaptive quadrature. The method and its controls
are selected with the option `integral` of the formula,
`integral = (method = :quad, rtol, atol, maxevals)`.

## Validity of the default formula

The default formula, `:martins2026`, holds within two ranges.

- **Prescribed ``\Gamma``.** A nonzero ``\Gamma`` lies between the propagation constants of
  the two media. It is in range at a frequency where
  ``\operatorname{Im} \gamma_{\mathrm{air}} \le \operatorname{Im} \Gamma \le \operatorname{Im} \gamma_{\mathrm{earth}}``
  and ``\operatorname{Re} \Gamma \le \operatorname{Re} \gamma_{\mathrm{earth}}``.
  ``\Gamma = 0``, the default, always lies in range.
- **Solid thin target conductor.** In the formula, each target conductor is represented by
  the mean field on its exterior circumference. On a conductor that is thick compared with
  the transverse wavelength of its medium, the induced voltage differs from the full-field
  value. The error grows as ``(\kappa_m r_p)^2``, where ``\kappa_m`` is the outgoing root of
  ``\gamma_m^2 - \Gamma^2`` in the medium of conductor ``p`` and ``r_p`` is its exterior
  radius, the jacket for an insulated cable. The range is ``|\kappa_m r_p| \le 0.1``.
  Emission from a thick conductor is accurate.

In air at ``\Gamma = 0``, ``\kappa \approx k_0``, and a conductor of radius 20 mm has
``\kappa r \approx 0.13`` at 300 MHz, outside the range of a solid thin target.

A computation outside either range proceeds without a warning.

## Earth-return formulas

```@docs
EarthReturn
```

```@eval
Main.formulas(Main.LineCableModels.Engine.EarthReturn)
```

```@autodocs
Modules = [EarthReturn]
Pages = ["earthreturn/$(id).jl" for id in EarthReturn.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [EarthReturn]
Pages = ["earthreturn/EarthReturn.jl"]
Order = [:constant, :type, :function]
Private = false
```

```@autodocs
Modules = [EarthReturn]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

```@docs
Λ
impedance!(formulation::CoaxialFormulation, Zg::AbstractMatrix, buffers, cables, media, s)
impedance!(formulation::CoaxialFormulation, Zg::AbstractMatrix, buffers, input::NamedTuple, sample, s)
potential!(formulation::CoaxialFormulation, Pg::AbstractMatrix, buffers, cables, media, s)
```

## Generalized Sommerfeld kernel

```@docs
SommerfeldIntegral
SommerfeldIntegral(κ::NTuple{2, Number}, y::Number, terms::Vararg{NamedTuple, N}) where {N}
a
envelope
poles
integrate
initialize_buffers(::Type{SommerfeldIntegral}, ::Val{:quad}, ::Type{T}, buffers) where {T}
```

[Back to Contents](contents.md)
