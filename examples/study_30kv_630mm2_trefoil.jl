# # Parametric study of 18/30 kV cables in trefoil
#=
This example computes the harmonic impedances and the capacitance of a three-phase line of
18/30 kV single-core cables whose data are known within limits. The thickness of the
insulation has a manufacturing tolerance, the resistivity of the earth is unknown within two
decades, and the temperature of the conductors depends on the load of the line. The cables
touch each other in a trefoil formation at 1 m depth, with the copper screens connected to the
earth at both ends of the line.

This example covers:

1. Declaring the limits of the inputs in a block of [`@parametric`](@ref).
2. Computing the sequence resistances and the capacitance of the line with [`ExactPi`](@ref) and
   [`fortescue`](@ref).
3. Computing evenly spaced values of the inputs with [`Combinatorial`](@ref).
4. Computing random values of the inputs with [`MonteCarlo`](@ref), and a standard deviation
   with [`LinearError`](@ref).
5. Computing the influence of each input with [`sobol`](@ref).
6. Comparing the formulas of the earth-return impedance with [`@formulation`](@ref).
=#

# Load the packages:
using LineCableModels, Measurements, Statistics
using Random: Xoshiro

#=
## Materials

The core is aluminum and the screen copper. The XLPE insulation and the polyethylene jacket
have a resistivity of 10¹⁴ Ω·m and a relative permittivity of 2.3. The semiconducting screens
have a resistivity of 1000 Ω·m and a relative permittivity of 1000.
=#

# Conductors, semiconducting screens and insulators:
aluminum = Material(:conductor;
    electric = (; rho = 2.8264e-8, alpha = 0.00403)) # [Ω·m], [1/°C]
copper = Material(:conductor;
    electric = (; rho = 1.7241e-8, alpha = 0.00393)) # [Ω·m], [1/°C]
semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0)) # [Ω·m]
xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3)) # [Ω·m]
polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3)) # [Ω·m]

#=
## Problem and limits of its inputs

The block of [`@parametric`](@ref) contains the cable, the system and the problem, as for one
computation. The thickness of the insulation `t`, the resistivity of the earth `rho` and the
temperature of the conductors `temperature` are followed by their limits. The limits of the
thickness are percentages of its nominal value. The values of the resistivity are spaced on a
logarithmic scale. The spacing of the cables is the outer diameter of the design, and the
cables touch each other for each thickness of the insulation.
=#

# Declare the cable, the line and the problem:
problem = @parametric begin
    design = @design "xlpe_18_30kv_1x630al" begin
        @terminal :core begin
            core(aluminum; r = 14.16e-3) # [m]
        end
        screen(below, semicon; t = 0.8e-3) # [m]
        insulation(below, xlpe; t = 8.0e-3 in percent(-5, 10)) # [m]
        screen(below, semicon; t = 0.8e-3) # [m]
        @terminal :sheath begin
            sheath(below, copper; t = 0.3e-3) # [m]
        end
        jacket(below, polyethylene; t = 2.5e-3) # [m]
    end
    system = @system "cable_30kv_630mm2_trefoil" begin # [m]
        @trefoil design (0.0, -1.0) spacing=2r_ex(boundary(design)) core=1:3 sheath=4:6
    end
    earth = homogeneous(
        electric = (; rho = 100.0 in limits(10, 1000; scale = :log), eps_r = 10.0)) # [Ω·m]
    LineParametersProblem(system, earth; temperature = 90.0 in limits(20, 90), # [°C]
        frequencies = 50.0:100.0:1250.0) # [Hz]
end

#=
## Nominal values

Without a study, the inputs have their nominal values, and the results contain one
[`LineParameters`](@ref).
=#

# Compute the line parameters at the nominal values:
formulation = CoaxialFormulation()
nominal = compute(problem, formulation)

#=
## Sequence components

[`bothends`](@ref) returns 1 km of the line with its screens grounded at both ends, and
[`ExactPi`](@ref) its π circuit. [`fortescue`](@ref) transforms the circuit to the zero, the
positive and the negative sequence, in this order.
[`resistance`](@ref) returns the series resistance of the circuit, and [`susceptance`](@ref) the
shunt susceptance at each of its two ends, with one matrix per frequency. The three quantities
below are functions of a [`LineParameters`](@ref), and a dot applies them to the results of any
study.
=#

# Sequence resistances at 150 Hz, the second frequency, and positive-sequence capacitance:
sequences(line) = fortescue(ExactPi(bothends(line, 1000, :sheath)))
R0(line) = resistance(sequences(line)).first[1, 1, 2] # [Ω]
R1(line) = resistance(sequences(line)).first[2, 2, 2] # [Ω]
C1(line) = sum(B -> B[2, 2, 1], susceptance(sequences(line))) / (2π * 50) # [F]
(R0 = R0.(nominal), R1 = R1.(nominal), C1 = C1.(nominal))

#=
## Evenly spaced values

[`Combinatorial`](@ref) gives the number of values of each input, from its lower to its upper
limit. An input without a number has its nominal value. The results are an array with one axis
per input, and the field `inputs` contains the values of the inputs of each result.
=#

# Results at five resistivities of the earth and at the limits of the temperature:
results = compute(problem, formulation, Combinatorial(rho = 5, temperature = 2))

# Zero-sequence resistance at 150 Hz, one row per resistivity and one column per temperature:
R0.(results) # [Ω]

# Positive-sequence resistance at 150 Hz:
R1.(results) # [Ω]

#=
The third harmonics of a balanced load are of zero sequence, and their current returns through
the screens and the earth. The zero-sequence resistance depends on the resistivity of the
earth, and the positive-sequence resistance does not. Both resistances have their lowest values
with the cold conductors.

The capacitance depends on the thickness of the insulation. The nominal thickness, 8 mm, is
added to the five evenly spaced values:
=#

# Thickness of the insulation and positive-sequence capacitance:
results = compute(problem, formulation, Combinatorial(t = 5))
[(t = input.t, C1 = C1(result)) for (input, result) in zip(results.inputs, results)] # [m], [F]

#=
## Random values and standard deviations

[`MonteCarlo`](@ref) computes random values of all inputs, uniform between their limits on their
scales. [`LinearError`](@ref) computes one result, with the standard deviation that follows
from the limits of each input propagated by its derivative at the nominal value.
=#

# Mean and standard deviation of the capacitance over 200 random draws:
random = compute(problem, formulation, MonteCarlo(200; rng = Xoshiro(1)))
(mean = mean(C1.(random)), std = std(C1.(random))) # [F]

# Capacitance with its propagated standard deviation:
linear = compute(problem, formulation, LinearError())
C1.(linear) # [F]

#=
The mean of the draws is lower than the nominal capacitance, because the limits of the
thickness are not symmetric about its nominal value.

## Influence of the inputs

[`sobol`](@ref) returns the share of each input in the variance of a quantity. For the
zero-sequence resistance at 150 Hz, most of the variance is due to the temperature of the
conductors.
=#

# Shares in the variance of the zero-sequence resistance at 150 Hz, from the derivatives:
sobol(R0, linear)

# Shares from the random values:
sobol(R0, random)

#=
The shares from 200 random draws have a statistical error, and can be negative for an input with a
small influence.

## Formulas of the earth-return impedance

A list of formulas is given in a block of [`@formulation`](@ref) in the same way. The results have
one more axis, with the formulas in the field `formulas`.
=#

# Results of three formulas of the earth-return impedance at three resistivities:
formulations = @formulation begin
    earth_impedance in (:martins2026, :pollaczek1926, :saad1996)
end
results = compute(problem, formulations, Combinatorial(rho = 3))

# Zero-sequence resistance at 150 Hz, one row per resistivity and one column per formula:
R0.(results) # [Ω]

#=
## Conclusion

This example has demonstrated how to:

1. Declare the limits of the inputs beside their nominal values.
2. Transform the π circuit of a line to its symmetrical components.
3. Compute the line parameters at evenly spaced and at random values of the inputs.
4. Propagate the standard deviations that follow from the limits.
5. Compute the share of each input in the variance of a result.
6. Compare the formulas of the earth-return impedance over the same values of the inputs.
=#
