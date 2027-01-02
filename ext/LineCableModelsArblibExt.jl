"""
    LineCableModelsArblibExt

Evaluate the Bessel functions of SpecialFunctions on a `Complex{BigFloat}` argument with the
ball arithmetic of Arb. Define four methods of functions of SpecialFunctions, which has none
for this number type.

Arb returns a ball, which is a value with a bound of its error. Each method doubles the working
precision until the relative error of the ball is within the precision of `BigFloat`, and
returns the midpoint, rounded to that precision. At a pole the methods return `NaN`.

For ``z = x + iy``, the functions are those of SpecialFunctions:
``\\mathrm{e}^{-|x|} I_\\nu(z)`` (`besselix`), ``\\mathrm{e}^{z} K_\\nu(z)`` (`besselkx`),
``\\mathrm{e}^{-|y|} J_\\nu(z)`` (`besseljx`) and ``K_\\nu(z)`` (`besselk`). The second and
the fourth are computed by Arb. The methods multiply the unscaled ``I_\\nu`` and ``J_\\nu``
of Arb by their scaling, in ball arithmetic.
"""
module LineCableModelsArblibExt

using Arblib: Acb, rel_accuracy_bits
using SpecialFunctions: SpecialFunctions, besseli, besselj, besselk, besselkx

# `f(ν, z)` rounded to the precision of `BigFloat`. No fixed working precision is enough,
# because the power series of K loses about 2 Re(z) / log(2) bits by cancellation.
function rounded(f, ν, z)
    bits = precision(BigFloat)
    prec = 2bits
    ball = f(Acb(ν; prec), Acb(z; prec))
    # The ball of a pole is not finite in any precision.
    while isfinite(ball) && rel_accuracy_bits(ball) < bits
        prec *= 2
        ball = f(Acb(ν; prec), Acb(z; prec))
    end
    return Complex{BigFloat}(Acb(ball; prec = bits))
end

function SpecialFunctions.besselix(ν::BigFloat, z::Complex{BigFloat})
    return rounded((ν, z) -> besseli(ν, z) * exp(-abs(real(z))), ν, z)
end

function SpecialFunctions.besselkx(ν::BigFloat, z::Complex{BigFloat})
    return rounded(besselkx, ν, z)
end

function SpecialFunctions.besseljx(ν::BigFloat, z::Complex{BigFloat})
    return rounded((ν, z) -> besselj(ν, z) * exp(-abs(imag(z))), ν, z)
end

function SpecialFunctions.besselk(ν::BigFloat, z::Complex{BigFloat})
    return rounded(besselk, ν, z)
end

end
