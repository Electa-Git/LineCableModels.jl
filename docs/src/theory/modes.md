# Modal analysis

```@meta
CurrentModule = LineCableModels.Engine
```

The voltages and currents of a multiconductor line propagate as a sum of modes. Each mode has a
propagation constant ``\Gamma`` and a vector of conductor currents ``\mathbf q``. The real part of
``\Gamma`` is the attenuation constant, and its imaginary part is the phase constant. For a
propagation as ``e^{-\Gamma x}``, the transmission-line equations of the
[matrix formulation](matrix.md) give

```math
\left(\mathbf Z(\Gamma_x) - \Gamma^2 \, \mathbf Y(\Gamma_x)^{-1}\right) \mathbf q = 0,
```

where ``\Gamma_x`` is the longitudinal wavenumber of the fields from which the earth-return
terms of ``\mathbf Z`` and ``\mathbf Y`` are computed. The modes are obtained in two ways,
according to the value of ``\Gamma_x``:

| | Eigenvalues of ``\mathbf Y \mathbf Z`` | Roots of the modal equation |
| :-- | :-- | :-- |
| Wavenumber of the fields | prescribed, the same for all modes | ``\Gamma_x = \Gamma``, solved for each mode |
| Mathematical problem | linear eigenvalue problem | nonlinear equation in ``\Gamma`` |
| Selection | value in the option `Γ`, or earth-return formulas without this option | earth-return formulas with the option `Γ`, and no value in it |
| ``\mathbf Z`` and ``\mathbf Y`` | evaluated at the prescribed ``\Gamma_x`` | computed from the modes |
| Formulas of the slot `modes` | the four formulas | `:fan2009` |

## Eigenvalues of the matrix product

In the classical solution, ``\mathbf Z`` and ``\mathbf Y`` are computed first, at a prescribed
``\Gamma_x``, and the modes are the eigenpairs of their product [Wedepohl1996](@cite):

```math
\mathbf Y \mathbf Z \, \mathbf q = \Gamma^2 \mathbf q.
```

With ``\Gamma_x = 0``, the variation of the fields along the line is neglected in the
earth-return terms:

```julia
earth = :martins2026 => (Γ = 0,)
CoaxialFormulation(earth_impedance = earth, earth_admittance = earth,
    modes = :wedepohl1996)
```

The earth-return formulas without the option `Γ`, such as `:carson1926` and `:pollaczek1926`, do
not depend on ``\Gamma_x``. With them, the modes are the eigenpairs of ``\mathbf Y \mathbf Z``:

```julia
CoaxialFormulation(earth_impedance = :carson1926, earth_admittance = :ideal,
    modes = :wedepohl1996)
```

In the finite-element formulation, the wavenumber is prescribed by its own option `Γ`, as in
`FEM(Γ = 0, modes = :wedepohl1996)`.

## Roots of the modal equation

The fields of a mode vary along the line with the propagation constant of the mode itself. The
condition ``\Gamma_x = \Gamma`` leads to the modal equation of the line [Wait1972](@cite),
[Bridges1988](@cite):

```math
\det\left(\mathbf Z(\Gamma) - \Gamma^2 \mathbf Y(\Gamma)^{-1}\right) = 0.
```

The matrices depend on the unknown, and the equation is solved iteratively for each mode. The
search starts from the eigenpairs of ``\mathbf Y \mathbf Z`` at ``\Gamma_x = 0`` and from the
roots at the previous frequencies. ``\mathbf Z`` and ``\mathbf Y`` are then computed from the
modes. This solution is selected by a formula in the slot `modes`, with earth-return formulas
that depend on ``\Gamma_x`` and no value in their option `Γ`:

```julia
CoaxialFormulation(modes = :fan2009)
```

The modes of the line are stored in the field `roots` of [`PropagationParameters`](@ref), one
per conductor. Their field decays fast
away from the conductors [Olsen2000](@cite), and their currents return through the earth. At low frequency, where
``\Gamma^2`` is small against ``\gamma_2^2`` in the earth, they reduce to the quasi-TEM modes
of Carson's line [Carson1926](@cite), [Wait1972](@cite), [Olsen2000](@cite). On a symmetric pair
they are the ground mode and the metallic mode [Bridges1988](@cite).

The modal equation has other roots. One lies near the pole of the reflection coefficient of the air-earth
interface for TM waves, at

```math
\Gamma^2 = b = \frac{\gamma_1^2 \gamma_2^2}{\gamma_1^2 + \gamma_2^2}.
```

That pole corresponds to the Zenneck wave of a flat interface [Zenneck1907](@cite),
[Sommerfeld1909](@cite), [Wait1970](@cite). Near it the modal matrix grows as
``1/\sqrt{b - \Gamma^2}`` [Olsen1978](@cite). Above a lossy earth, a discrete root attached to
the interface lies near the pole [Olsen1978](@cite), [Bridges1988](@cite). Its attenuation is
much less than that of the modes of the line, and a gap source excites it weakly
[Bridges1988](@cite).

A suitable source can excite any discrete mode [Kuester1978](@cite). For a pair of wires, two
roots lie near the pole [Bridges1988](@cite). One of them is proper over a small band of
frequencies alone. Elsewhere it lies on an improper Riemann sheet, where its field grows away
from the line. Its residue contributes little to the current [Bridges1988](@cite). For a conductor in the earth, Bridges expects a source to excite such
roots weakly [Bridges1995](@cite).

The loop does not seek the roots near the pole. As the height or the frequency changes, a mode
of the line and the root near the pole can exchange their character [Olsen1978](@cite),
[Bridges1988](@cite). The loop follows each mode by continuity from low frequency.

### Current outside the modes

The current of the pair formed by the solved modes is a sum of the currents of the modes. The
current of the line also has a part that flows in the field of the air and of the earth,
outside the modes. That part grows where the root of a mode lies near the propagation constant
of the air or of the earth. There the pair differs from the line.

On an infinite line of two conductors excited at one point by a series source, the relative
difference between the current of the pair and the current of the line grows with the frequency.
For the mode with net current of a bare conductor in the earth, it does not vanish at any
frequency.

Along the line, the radiation of a source of finite length decays algebraically and eventually
dominates its field [Kuester1978](@cite). At low frequency, the current of the conductors is
given by the discrete modes [Bridges1988](@cite). At higher frequencies the current also
includes the other parts of the spectrum. At 100 MHz the current of a wire 0.125 λ above the earth has
four parts of comparable size [Olsen1976](@cite). Two of them nearly cancel in phase.

A mode whose root lies close to the branch point of the air is a mode of guided radiation
[Olsen2000](@cite). As the height grows, its root approaches that branch point and is no longer
a pole in the limit [Olsen1978](@cite). For the band from 1 MHz to 10 MHz, only criteria of
validity are available in these references.

Pawlik studies a bare wire 1.2 m deep in an earth of 50 Ω·m [Pawlik2021](@cite). At 100 Hz the
line mode is within 5 % of the total current up to 65 m from the source. It is within 10 % up
to 750 m. At 100 kHz the total current includes the other parts of the spectrum at every
distance. These figures are ratios of magnitudes.

For a bare cable, the root of the discrete mode approaches the branch point of the earth as the
depth grows [Bridges1992](@cite). For a bare conductor in the earth, the continuous spectrum is
part of the current at every frequency [Pawlik2020](@cite). Theethayi and coworkers excite bare
wires 2 m deep with a pulse [Theethayi2008](@cite). On wires of 200 m and 600 m, the currents of
the line model and of a full-wave model differ little. On a wire of 40 m the current of the
line model is 30 % larger.

For a covered conductor in the same earth, the line mode is within 2 % up to 1.3 km at 1 MHz
[Pawlik2021](@cite). At 100 MHz it is valid up to 4.2 m from the source. For
an insulated conductor, the continuous spectrum is part of the current at high frequencies
[Pawlik2020](@cite). Away from the source, most of the current of an insulated cable is that of
its discrete mode [Bridges1995](@cite), [Bridges1992](@cite). The mode without net current of a
bare pair alone is studied in none of these references.

A bare conductor in the earth at low frequency is a case where the solved modes do not form a
pair. Its current flows out radially along the line. The current of a mode with net current returns
through remote earth, and its decay rate changes along the line. Its root is then not a propagation constant of the line.

At that root, the imaginary part of `Γ²` over the square of the propagation constant of the
earth is below −2.5. A mode
without net current, such as the odd mode of a symmetric pair, is a mode of the line, with its
field confined between the conductors. The test is stated in the docstring of `phase!`.

## Mode tracking

The order of the computed eigenvalues does not follow the modes from one frequency to the next.
The formulas of the slot `modes` are the tracking algorithms by which each eigenpair of
``\mathbf Y \mathbf Z`` is assigned to the same mode at successive frequencies. In
`:wedepohl1996`, `:chrysochos2014` and `:vieira2026`, each eigenpair is computed iteratively from
that of the previous frequency. In `:fan2009`, the eigenpairs are computed at each frequency and
matched to the previous ones by their vectors and eigenvalues. For the roots of the modal
equation, `:fan2009` orders the eigenpairs from which each search starts.

```@docs
Modes
```

```@eval
Main.formulas(Main.LineCableModels.Engine.Modes)
```

```@autodocs
Modules = [Modes]
Pages = ["modes/$(id).jl" for id in Modes.FORMULAS]
Order = [:type]
```

```@autodocs
Modules = [Modes]
Pages = ["modes/Modes.jl"]
Order = [:constant, :type, :function]
Private = false
```

## Computation of the modes

The functions of the loop over the frequencies are:

```@docs
Computation(problem::LineParametersProblem{T}, input, formulation::Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, buffers, options::ComputationOptions) where {T <: Real}
step!(state::Computation{<:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <: Real}
step!(state::Computation{<:Any, T}, mode::Integer, f::Real, media, depth::Integer) where {T <: Real}
solve!(state::Computation{<:Union{CoaxialFormulation{<:Modes.Formula}, FEM{<:Modes.Formula}}, T}) where {T <: Real}
roots!
regular!
predictor
root!
atsheet
objective!
phase!(state::Computation{<:Any, T}) where {T <: Real}
```

At a sample of the modal solve, the engine writes the modal matrix of the line. The term of each
earth-return formula in the modal equation is written by its method of `modal!`:

```@docs
modal!
modal!(state::Computation{<:CoaxialFormulation, T}, M::AbstractMatrix, sample::NamedTuple) where {T <: Real}
modal!(state::Computation{<:CoaxialFormulation}, M::AbstractMatrix, ∂M::AbstractMatrix, sample::NamedTuple)
```

[Back to Contents](contents.md)
