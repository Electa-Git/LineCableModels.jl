# Two solid copper wires 1 m apart over a homogeneous earth, in three placements, four radii
# and four earths, each earth a resistivity with its relative permittivity. The script
# computes the line parameters at 91 frequencies with FEM, with the default coaxial
# formulation and with four combinations of published earth-return formulas, and writes
# them to one `matrices.csv` per case.
#
# FEM and the default formulation, `:martins2026`, compute at Γ = 0, the value a computation
# takes when no formula prescribes one, and refer every voltage to infinite depth. Each
# published formula computes as its authors proposed it, at its own Γ and with its own
# voltage.
#
# Run from the repository root:
#     `julia --project=docs test/manual/cases/copper_wire_pairs.jl [folder]`
# Results: `<folder>/<placement>/r<radius>cm-rho<rho>/matrices.csv`, by default under
# `.linecablemodels/cases/copper_wire_pairs/<yyyymmdd-HHMMSS>/`.

using LineCableModels, Gmsh, GetDP_jll, Dates, Printf

copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393) # [Ω·m], [°C], [1/°C]
frequencies = 10.0 .^ range(-1.0, 8.0; length = 91) # [Hz]
heights = (overhead = (1.0, 1.0), underground = (-1.0, -1.0), mixed = (1.0, -1.0)) # [m]
radii = [0.1, 1.0, 4.25, 8.5] # [cm]
earths = [(rho = 0.1, eps_r = 80.0), (rho = 1.0, eps_r = 80.0),
    (rho = 100.0, eps_r = 15.0), (rho = 1000.0, eps_r = 5.0)] # [Ω·m]

sources = [
    "fem" => @formulation(FEM, begin
        bundle = false
        kron = false
    end),
    "martins2026" => @formulation(begin
        bundle = false
        kron = false
    end),
    "wise-xue-martins" => @formulation(begin
        earth_impedance = @air :wise1934 @earth :xue2018 @mixed :martins2024
        earth_admittance = @air :wise1948 @earth :xue2018 @mixed :martins2024
        bundle = false
        kron = false
    end),
    "pettersson-xue-martins" => @formulation(begin
        earth_impedance = @air :pettersson1999 @earth :xue2018 @mixed :martins2024
        earth_admittance = @air :pettersson1999 @earth :xue2018 @mixed :martins2024
        bundle = false
        kron = false
    end),
    "wise-papadopoulos-martins" => @formulation(begin
        earth_impedance = @air :wise1934 @earth :papadopoulos2010 @mixed :martins2024
        earth_admittance = @air :wise1948 @earth :papadopoulos2010 @mixed :martins2024
        bundle = false
        kron = false
    end),
    "pettersson-papadopoulos-martins" => @formulation(begin
        earth_impedance = @air :pettersson1999 @earth :papadopoulos2010 @mixed :martins2024
        earth_admittance = @air :pettersson1999 @earth :papadopoulos2010 @mixed :martins2024
        bundle = false
        kron = false
    end),
]

cases = vec([(; placement, radius, earth)
             for placement in keys(heights), radius in radii, earth in earths])

commit = readchomp(`git -C $(pkgdir(LineCableModels)) rev-parse --short=9 HEAD`)
root = get(ARGS, 1, joinpath(pwd(), ".linecablemodels", "cases", "copper_wire_pairs",
    Dates.format(now(), "yyyymmdd-HHMMSS")))

foreach(cases) do (; placement, radius, earth)
    folder = joinpath(root, String(placement), @sprintf("r%gcm-rho%g", radius, earth.rho))
    isfile(joinpath(folder, "matrices.csv")) && return # a case already written stays

    wire = @design "wire" begin
        @terminal :core begin
            core(copper; r = radius / 100)
        end
    end
    y1, y2 = heights[placement]
    system = build(CableSystem, [wire, wire], [Placement(0.0, y1), Placement(1.0, y2)];
        connections = [[:core => 1], [:core => 2]], id = "copper_wire_pair",
        line_length = 1000.0) # [m]
    problem = LineParametersProblem(system, homogeneous(; earth...);
        temperature = 20.0, frequencies)
    results = map(((name, formulation),) -> name => compute(problem, formulation), sources)

    mkpath(folder)
    open(joinpath(folder, "matrices.csv"), "w") do io
        println(io, "# Placement: ", placement, "; heights (y1, y2) = ", (y1, y2), " m")
        println(io, "# Radius: ", radius / 100, " m (", radius, " cm), equal for both wires")
        println(io, "# Earth resistivity: ", earth.rho, " ohm*m; eps_r = ", earth.eps_r,
            "; mu_r = 1")
        println(io, "# Air: nonconducting, eps_r = 1, mu_r = 1; temperature = 20 degC")
        println(io, "# Copper: ", copper)
        println(io, "# Units: frequency in Hz; Z in ohm/m and Y in S/m, per unit length")
        println(io, "# Conductors in row/column order: 1 at (x, y) = (0, ", y1,
            ") m, 2 at (1, ", y2, ") m")
        println(io, "# Frequencies: 10.0 .^ range(-1.0, 8.0; length = 91) Hz")
        println(io, "# Sources: the formulations of test/manual/cases/copper_wire_pairs.jl, ",
            "LineCableModels at ", commit)
        println(io, "source,frequency_hz,quantity,row,column,real,imaginary")
        for (source, result) in results, k in eachindex(result.frequencies),
            (quantity, matrices) in (("Z", result.Z), ("Y", result.Y)),
            row in axes(matrices, 1), column in axes(matrices, 2)

            value = matrices[row, column, k]
            @printf(io, "%s,%.17g,%s,%d,%d,%.17g,%.17g\n", source, result.frequencies[k],
                quantity, row, column, real(value), imag(value))
        end
    end

    # FEM against the default formulation, the largest entry error over the frequencies,
    # scaled by the largest entry at each frequency.
    fem, proposed = Dict(results)["fem"], Dict(results)["martins2026"]
    e_Z, e_Y = map((:Z, :Y)) do quantity
        A, B = getproperty(fem, quantity), getproperty(proposed, quantity)
        maximum(k -> maximum(abs, A[:, :, k] - B[:, :, k]) / maximum(abs, B[:, :, k]),
            axes(B, 3))
    end
    @printf("%-11s r %5g cm  rho %6g  eps_r %4g   e_Z %9.3e  e_Y %9.3e\n",
        placement, radius, earth.rho, earth.eps_r, e_Z, e_Y)
end
println("Results: ", root)
