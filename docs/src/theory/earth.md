# Earth return

```@meta
CurrentModule = LineCableModels.Engine
```

## Physical model

The air above the interface `y = 0` and the earth below it are homogeneous half-spaces, each
with its resistivity ``\rho``, relative permittivity ``\varepsilon_r`` and relative
permeability ``\mu_r``. A layered earth is represented by its equivalent earth, as described
in [Properties of the air and the earth](@ref). Each cable is a source of
circumferential currents on its exterior circle, which lies wholly in one medium. A pair of
cables lies in the air, in the earth or across the interface, the mixed domain.

An earth-return formula gives the earth-return impedance `Zg`, the earth-return potential
coefficients `Pg`, or both, per pair of cables and from their exterior surfaces. They are the
matrices ``\mathbf Z_{\mathrm{env}}`` and ``\mathbf P_{\mathrm{env}}`` of the
[matrix formulation](matrix.md), added to every pair of conductors of each pair of cables.
Each formula treats the domains that [Line parameters](../computing.md) lists.

The default formula, `:martins2026`, treats the three domains and gives both quantities. It
accounts for the circumferential currents of the cables in full through its current matrix
``\mathbf T``. The fields vary along the line as ``e^{-\Gamma x}``, with a prescribed
longitudinal wavenumber ``\Gamma``, zero by default.

The other formulas are classical expressions of the literature, each with the assumptions that
its block below states. They represent each cable by a line source at its center, with the
current matrix ``\mathbf T = \mathbf I``. Of these, `:xue2018` and `:pettersson1999` depend on
the prescribed ``\Gamma``, and so does `:martins2024`.

The fields of each medium are spectral integrals over the real line of the transverse
wavenumber. A spectral formula evaluates them on a complex path. The constructor of
[`SommerfeldIntegral`](@ref) lays the path from the coefficients of the integrand, and
[`integrate`](@ref) evaluates each integral by adaptive quadrature. The option `integral` of
the formula selects the method and its controls,
`integral = (method = :quad, rtol, atol, maxevals)`.

## Validity of the default formula

The default formula, `:martins2026`, holds within two ranges.

- **Prescribed ``\Gamma``.** A nonzero ``\Gamma`` lies between the propagation constants of
  the two media. It is in range at a frequency where
  ``\operatorname{Im} \gamma_{\mathrm{air}} \le \operatorname{Im} \Gamma \le \operatorname{Im} \gamma_{\mathrm{earth}}``
  and ``\operatorname{Re} \Gamma \le \operatorname{Re} \gamma_{\mathrm{earth}}``.
  ``\Gamma = 0``, the default, always lies in range.
- **Thick receiver.** The formula represents each receiving conductor by the mean field on
  its exterior circumference. On a conductor that is thick compared with the transverse
  wavelength of its medium, the induced voltage departs from the full-field value. The
  error grows as ``(\kappa_m r_p)^2``, where ``\kappa_m`` is the outgoing root of
  ``\gamma_m^2 - \Gamma^2`` in the medium of conductor ``p`` and ``r_p`` is its exterior
  radius, the jacket for an insulated cable. The range is ``|\kappa_m r_p| \le 0.1``.
  Emission from a thick conductor is accurate.

The calibration below compares the default formula with a finite-element
reference. The system is two bare copper conductors buried at 1 m depth and 2 m apart, in
earth of 1000 Ω·m and relative permittivity 12. Both are evaluated at 100 MHz with ``\Gamma = 0``,
where ``|\kappa_{\mathrm{earth}}| \approx 7.26`` 1/m.

| Radii (m) | ``\kappa r`` | Scaled Y error | P error, thick receiver | P error, thin receiver |
| --- | ---: | ---: | ---: | ---: |
| 0.002 / 0.002 | 0.015 | 0.0716 % | none | ≤ 0.548 % (all entries) |
| 0.01 / 0.01 | 0.073 | 0.338 % | none | ≤ 1.51 % (all entries) |
| 0.0425 / 0.002 | 0.31 / 0.015 | 1.59 % | 11.0 % (mutual) | 1.72 % self, 1.28 % mutual |
| 0.0425 / 0.0425 | 0.31 | 5.40 % | 12.0 % mutual, 4.54 % self | none |

The scaled Y error is
``\max |\Delta \mathbf Y| / \max |\operatorname{diag} \mathbf Y_{\mathrm{ref}}|``, and
``\mathbf P = \mathrm{j} \omega \mathbf Y^{-1}`` has one row per receiver. The
reference itself has an error floor of about 0.07 % in the scaled Y error, the first row. Its
mutual entries of ``\mathbf P`` for two equal conductors differ by up to 1.68 %. The calibration covers
buried conductors only. In air at ``\Gamma = 0``, ``\kappa \approx k_0``, so a 20 mm radius
reaches ``\kappa r \approx 0.13`` at 300 MHz, a regime outside the calibration.

## Properties of the air and the earth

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

## Earth-return formulas

```@docs
EarthReturn
EarthReturn.Formula(::Val{:martins2026})
EarthReturn.Formula(::Val{:ideal})
EarthReturn.Formula(::Val{:gary1976})
EarthReturn.Formula(::Val{:wedepohl1973})
EarthReturn.Formula(::Val{:saad1996})
EarthReturn.Formula(::Val{:lucca1994})
EarthReturn.Formula(::Val{:martins2024})
EarthReturn.Formula(::Val{:pettersson1999})
EarthReturn.Formula(::Val{:ametani2009})
EarthReturn.Formula(::Val{:carson1926})
EarthReturn.Formula(::Val{:pollaczek1926})
EarthReturn.Formula(::Val{:papadopoulos2010})
EarthReturn.Formula(::Val{:wise1934})
EarthReturn.Formula(::Val{:wise1948})
EarthReturn.Formula(::Val{:xue2018})
EarthReturn.FORMULAS
EarthReturn.Formula
EarthReturn.Formula(::Val{ID}; kw...) where {ID}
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
impedance!(formulation::CoaxialFormulation, Zg::AbstractMatrix, buffers, input::CoaxialInput, media, s)
potential!(formulation::CoaxialFormulation, Pg::AbstractMatrix, buffers, input::CoaxialInput, media, s)
```

## Spectral integrals

```@docs
SommerfeldIntegral
SommerfeldIntegral(κ::NTuple{2, Number}, y::Number, terms::Vararg{NamedTuple, N}) where {N}
a
integrate
initialize_buffers(::Type{SommerfeldIntegral}, ::Val{:quad}, ::Type{T}, buffers) where {T}
```

## Earth properties

```@autodocs
Modules = [EarthProperties]
Order = [:module, :constant, :type, :function]
Public = true
Private = false
```

```@autodocs
Modules = [EarthProperties]
Order = [:type, :function]
Public = false
Private = true
Filter = f -> Base.ispublic(parentmodule(f), nameof(f))
```

[Back to Contents](contents.md)
