# # Positive-sequence parameters of 18/30 kV cables in trefoil
#=
This example computes the positive-sequence series impedance and shunt admittance per unit
length of a three-phase line of 18/30 kV single-core cables. The frequencies are the
harmonics of 50 Hz up to the 50th, at 2500 Hz. Each cable has an aluminum core of 630 mm²
and an XLPE insulation 8 mm thick between two semiconducting screens. A copper screen under
a polyethylene jacket covers the insulation. The cables touch each other in a trefoil
formation, with the lower two at 1 m depth. The copper screens connect to the earth at both
ends of the line.

This example covers:

1. Building the cable design with the [`@design`](@ref) and [`@terminal`](@ref) blocks.
2. Placing three cables in a trefoil formation with [`trefoil`](@ref).
3. Computing the line parameters of the cores and the screens.
4. Grounding the screens in the π circuit of the line with [`bothends`](@ref).
5. Obtaining the positive-sequence parameters with [`fortescue`](@ref).
6. Writing the line for the program ATPDraw with
   [`ATPDraw.write`](@ref LineCableModels.ATPDraw.write).
=#

# Load the package:
using LineCableModels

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
## Cable design

The core is a solid conductor of radius 14.16 mm, the radius of a circle of 630 mm². The
copper screen is a tube 0.3 mm thick. Each [`@terminal`](@ref) block declares one conductor of
the cable: the core, and the copper screen under the name `:sheath`.
=#

# Build the cable design and inspect its outer radius:
design = @design "xlpe_18_30kv_1x630al" begin
    @terminal :core begin
        core(aluminum; r = 14.16e-3, tag = :core) # [m]
    end
    screen(below, semicon; t = 0.8e-3, tag = :semicon_inner) # [m]
    insulation(below, xlpe; t = 8.0e-3, tag = :insulation) # [m]
    screen(below, semicon; t = 0.8e-3, tag = :semicon_outer) # [m]
    @terminal :sheath begin
        sheath(below, copper; t = 0.3e-3, tag = :screen) # [m]
    end
    jacket(below, polyethylene; t = 2.5e-3, tag = :jacket) # [m]
end
r_ex(boundary(design)) # [m]

#=
## Trefoil formation

The [`trefoil`](@ref) function places three cables on the vertices of an equilateral
triangle of side `spacing`, one at the top and two at the base, about the center of the
formation `at`. The cables touch each other when the spacing equals their outer diameter.
The center lies at a third of the height of the triangle above its base, at
``s / (2\sqrt{3})`` for the spacing ``s``. With the center at that height above 1 m depth,
the two lower cables lie at 1 m depth.
=#

# Touching cables, the lower two at 1 m depth:
spacing = 2r_ex(boundary(design)) # [m]
placements = trefoil(design; spacing, at = Placement(0.0, -1.0 + spacing / (2sqrt(3)))) # [m]

#=
## Cable system and problem definition

The connections assign the conductor indices 1, 2 and 3 to the cores and 4, 5 and 6 to the
screens, so that the line has six conductors. The system describes the cross-section of the line. Its
length and the grounding of its screens are given later, to the π circuit.
=#

# Cores as conductors 1 to 3, screens as conductors 4 to 6:
system = build(CableSystem, fill(design, 3), placements;
    connections = [[:core => k, :sheath => k + 3] for k in 1:3], id = "cable_30kv_630mm2_trefoil")

# Homogeneous earth and the harmonics of 50 Hz up to the 50th:
earth = homogeneous(electric = (; rho = 100.0, eps_r = 10.0)) # [Ω·m]
frequencies = 50.0:50.0:2500.0 # [Hz]
problem = LineParametersProblem(system, earth; temperature = 20.0, frequencies) # [°C]
length(problem.frequencies)

#=
## Line parameters

The matrices `Z` and `Y` of the result have one row for each core and each screen, in the order
in which the connections name them.
=#

# Compute the line parameters and inspect the row labels:
result = compute(problem, CoaxialFormulation())
result.terminals

#=
## Positive-sequence parameters

The call `bothends(result, 1, :sheath)` returns one metre of the line with its screens grounded at
both ends, and [`NominalPi`](@ref) its π circuit. The currents induced in the screens change
the impedance between the two ends of the cores. Over one metre, the elements of the circuit are
the parameters per unit length, with one half of the shunt admittance at each end.

The function [`fortescue`](@ref) transforms the circuit to symmetrical components. The second
row is the positive sequence. Its impedance ``z_1`` and its admittance ``y_1`` are also those of the
line with an ideal transposition of its phases.
=#

# One metre of the line with grounded screens, in symmetrical components:
sequences = fortescue(NominalPi(bothends(result, 1, :sheath)))
sequences.terminals

# Positive-sequence impedance and admittance at every frequency:
z1 = impedance(sequences).first[2, 2, :] # [Ω/m]
y1 = sum(admittance(sequences))[2, 2, :] # [S/m]

# Resistance, inductance and capacitance at 50 Hz:
ω = 2π * result.frequencies[1] # [rad/s]
(R1 = real(z1[1]), L1 = imag(z1[1]) / ω, C1 = imag(y1[1]) / ω) # [Ω/m], [H/m], [F/m]

#=
## Resistance at the harmonics

The positive-sequence resistance increases with the harmonic order ``h``, through the skin
effect in the core and the currents induced in the grounded screens. The output below gives
the ratio of the resistance at the harmonics 5, 7, 11, 13, 25 and 50 to the resistance at
50 Hz. Beside it stands ``\sqrt{h}``, the growth of the resistance of a conductor whose skin
depth is small against its radius.
=#

# Resistance at selected harmonics relative to 50 Hz:
[(h = h, ratio = real(z1[h]) / real(z1[1]), sqrt_h = sqrt(h))
 for h in (5, 7, 11, 13, 25, 50)]

#=
## Files for ATPDraw

The transients of a network with this line are computed by ATP-EMTP, whose circuits are drawn in
ATPDraw. The matrices of the result are written for the option *Matrix import* of its line and cable
component. The cables are also written as that component, 1 km long at 50 Hz, and ATPDraw then computes
the matrices. The page [Electromagnetic transients](../transients.md) describes the two files.
=#

# Write the matrices and the cables:
folder = mktempdir()
matrices = ATPDraw.write(joinpath(folder, "trefoil_matrices.xml"), result)
cables = ATPDraw.write(
    joinpath(folder, "trefoil_cables.xml"), problem, CoaxialFormulation();
    line_length = 1.0e3) # [m]

# The core and the screen of the first cable in the file, each with its insulation:
foreach(println, first(filter(contains("<conductor"), readlines(cables)), 2))

#=
## Conclusion

This example has demonstrated how to:

1. Place three cables in a trefoil formation.
2. Compute the line parameters at the harmonics of the power frequency.
3. Ground the screens in the π circuit of the line.
4. Get the positive-sequence parameters from the symmetrical components of the circuit.
5. Write the line for a study of transients in ATPDraw.
=#
