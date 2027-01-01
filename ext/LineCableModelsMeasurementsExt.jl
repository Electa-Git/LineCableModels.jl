"""
    LineCableModelsMeasurementsExt

Compute linear propagation of uncertainty. With a `Measurement` input, the series impedances
`Z` \\[Ω/m\\] and the shunt admittances `Y` \\[S/m\\] have uncertain real and imaginary
parts. Define the `nominal` method, the methods of [`points`](@ref
LineCableModels.ParametricInputs.points) and [`cor`](@ref Statistics.cor) for the study
[`LinearError`](@ref LineCableModels.ParametricInputs.LinearError), and four methods of
SpecialFunctions Bessel functions on an uncertain complex argument.

For ``z = x + iy``, write the scaled functions as
``I^s_\\nu(z) = \\mathrm{e}^{-|x|} I_\\nu(z)`` (`besselix`),
``K^s_\\nu(z) = \\mathrm{e}^{z} K_\\nu(z)`` (`besselkx`), and
``J^s_\\nu(z) = \\mathrm{e}^{-|y|} J_\\nu(z)`` (`besseljx`), with ``i^2 = -1``. The unscaled
``K_\\nu(z)`` is `besselk`. At the argument's value ``z_0 = x_0 + i y_0``, the expansions
follow from the order recurrences

```math
\\begin{aligned}
I^s_\\nu(z) &\\approx I^s_\\nu(z_0)
    + \\tfrac12\\left(I^s_{\\nu-1}+I^s_{\\nu+1}\\right)(z_0)\\,(z-z_0)
    - I^s_\\nu(z_0)\\,(|x|-|x_0|), \\\\
K^s_\\nu(z) &\\approx K^s_\\nu(z_0)
    + \\left(K^s_\\nu-\\tfrac12\\left(K^s_{\\nu-1}+K^s_{\\nu+1}\\right)\\right)(z_0)\\,(z-z_0), \\\\
J^s_\\nu(z) &\\approx J^s_\\nu(z_0)
    + \\tfrac12\\left(J^s_{\\nu-1}-J^s_{\\nu+1}\\right)(z_0)\\,(z-z_0)
    - J^s_\\nu(z_0)\\,(|y|-|y_0|), \\\\
K_\\nu(z) &\\approx K_\\nu(z_0)
    - \\tfrac12\\left(K_{\\nu-1}+K_{\\nu+1}\\right)(z_0)\\,(z-z_0).
\\end{aligned}
```

The modified Bessel recurrences are equation 10.29.1 of the NIST Digital Library of
Mathematical Functions. The ordinary Bessel recurrence is equation 10.6.1.
The absolute value has a cusp at ``x = 0`` for ``I^s_\\nu`` and at ``y = 0`` for ``J^s_\\nu``.
`besselix` and `besseljx` evaluate the absolute value through the number type's own `abs`.
A scaled function times the factor that removes its scaling has the derivative of the
unscaled function.

These functions are called with a complex argument in the internal impedance
`:schelkunoff1934`, in the direct and image means of the earth-return formulas, in the cable
states and the integrals of `:martins2026` and in the closed forms of `:pollaczek1926`,
`:papadopoulos2010`, `:saad1996`, `:pettersson1999` and `:xue2018`.
"""
module LineCableModelsMeasurementsExt

import LineCableModels.Commons: nominal
import LineCableModels.ParametricInputs: points
using LineCableModels.Engine: ParametricResults
using LineCableModels.ParametricInputs: Gridspace, LinearError, bounded, deviation
using Measurements: Measurement, derivative, measurement, uncertainty, value
using SpecialFunctions: SpecialFunctions, besselix, besselkx, besseljx, besselk
using Statistics: Statistics

nominal(quantity::Measurement) = value(quantity)

"""
    points(space, study::LinearError)

Return one point per combination of the lists. Each input with limits is a `Measurement`, the
nominal value with the standard deviation of its limits.
"""
function points(space::Gridspace, ::LinearError)
    return points(space) do quantities
        return fill(map(quantities) do grid
            return measurement(grid.values.nominal, deviation(grid.values))
        end)
    end
end

# Each input is one `Measurement` at all points of the study, and Measurements keeps the derivative of
# a result with respect to it.
function Statistics.cor(quantity::Function, results::ParametricResults{LinearError})
    y = stack(collect ∘ quantity, results)
    inputs = first(results.inputs)
    return map(bounded(results.space)) do grid
        x = inputs[only(grid.names)]
        return derivative.(y, x) .* uncertainty(x) ./ uncertainty.(y)
    end
end

function SpecialFunctions.besselix(ν::Real, z::Complex{<:Measurement})
    z₀ = nominal(z)
    w = besselix(ν, z₀)
    dw = (besselix(ν - 1, z₀) + besselix(ν + 1, z₀)) / 2
    return w + dw * (z - z₀) - w * (abs(real(z)) - abs(real(z₀)))
end

function SpecialFunctions.besselkx(ν::Real, z::Complex{<:Measurement})
    z₀ = nominal(z)
    w = besselkx(ν, z₀)
    dw = w - (besselkx(ν - 1, z₀) + besselkx(ν + 1, z₀)) / 2
    return w + dw * (z - z₀)
end

function SpecialFunctions.besseljx(ν::Real, z::Complex{<:Measurement})
    z₀ = nominal(z)
    w = besseljx(ν, z₀)
    dw = (besseljx(ν - 1, z₀) - besseljx(ν + 1, z₀)) / 2
    return w + dw * (z - z₀) - w * (abs(imag(z)) - abs(imag(z₀)))
end

function SpecialFunctions.besselk(ν::Real, z::Complex{<:Measurement})
    z₀ = nominal(z)
    w = besselk(ν, z₀)
    dw = -(besselk(ν - 1, z₀) + besselk(ν + 1, z₀)) / 2
    return w + dw * (z - z₀)
end

end
