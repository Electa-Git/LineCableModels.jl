# Two 640 kV cables with a stranded copper core of 2000 mm², 1 m apart and 1 m deep. The wires
# of the core are pressed into a circle, of which they fill 90 %.
#
# The 10 inputs are the dimensions of the cable. Each is uniform within 10 % of its value.
# `LinearError` and 1000 random values of `MonteCarlo` are computed at each frequency.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/cable_640kv_2000mm2_bipole.jl [file]`
# Results: `<file>`, by default `cable_640kv_2000mm2_bipole.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = 10.0 .^ range(0, 6; length = 101) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "cable_640kv_2000mm2_bipole.csv"), "w")
width = 10 # limits of each input [% of its value]
problem = @parametric begin
    core_wire_radius = 3.2718537e-3 in percent(-width, width) # [m]
    core_lay_ratio = 13.0 in percent(-width, width)
    semicon_tape_thickness = 0.3e-3 in percent(-width, width) # [m]
    inner_semicon_thickness = 0.768e-3 in percent(-width, width) # [m]
    insulation_thickness = 32.0e-3 in percent(-width, width) # [m]
    outer_semicon_thickness = 0.472e-3 in percent(-width, width) # [m]
    lead_thickness = 3.3e-3 in percent(-width, width) # [m]
    inner_sheath_thickness = 3.0e-3 in percent(-width, width) # [m]
    aluminum_tape_thickness = 0.15e-3 in percent(-width, width) # [m]
    jacket_thickness = 6.05e-3 in percent(-width, width) # [m]

    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429)) # [Ω·m], [1/°C]
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393)) # [Ω·m], [1/°C]
    lead = Material(:conductor;
        electric = (; rho = 21.4e-8, mu_r = 0.999983, alpha = 0.00400)) # [Ω·m], [1/°C]
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5)) # [Ω·m]
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3)) # [Ω·m]
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0)) # [Ω·m]
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0)) # [Ω·m]
    polyacrylate = Material(:semicon; electric = (; rho = 5.3e3, eps_r = 32.3)) # [Ω·m]

    # The radius of the circle is 26.9 mm for the nominal radius of the wires.
    outline = Circular(sqrt(61 / 0.9) * core_wire_radius)
    design = @design "640kV_2000mm2" begin
        @terminal :core begin
            stranded(copper; shape = Circular(core_wire_radius), n = (1, 6, 12, 18, 24),
                lay = LayRatio(core_lay_ratio), boundary = outline, tag = :core,
                packing = PowerDiagram())
        end
        screen(below, polyacrylate; t = semicon_tape_thickness, tag = :core_semicon_tape_inner)
        screen(below, semicon1; t = inner_semicon_thickness, tag = :core_semicon_inner)
        insulation(below, xlpe; t = insulation_thickness, tag = :core_insulation)
        screen(below, semicon2; t = outer_semicon_thickness, tag = :core_semicon_outer)
        screen(below, polyacrylate; t = semicon_tape_thickness, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            sheath(below, lead; t = lead_thickness)
        end
        jacket(below, pe; t = inner_sheath_thickness, tag = :sheath_inner)
        @terminal :jacket begin
            sheath(below, aluminum; t = aluminum_tape_thickness, tag = :jacket_aluminum_tape)
        end
        jacket(below, pe; t = jacket_thickness, tag = :jacket_insulation)
    end
    system = @system "cable_640kv_2000mm2_bipole" line_length = 1000.0 begin # [m]
        @at design (-0.5, -1.0) core=1 sheath=2 jacket=3 # [m]
        @at design (0.5, -1.0) core=4 sheath=5 jacket=6
    end
    earth = homogeneous(electric = (; rho = 100.0, eps_r = 10.0)) # [Ω·m]
    LineParametersProblem(system, earth;
        temperature = 20.0, frequencies) # [°C]
end

# Each study is computed once before it is timed, because its first call is compiled.
compute(problem, formulation, LinearError())
compute(problem, formulation, MonteCarlo(1; rng = Xoshiro(1)))
linear = @timed compute(problem, formulation, LinearError())
random = @timed compute(problem, formulation, MonteCarlo(1000; rng = Xoshiro(1)))
println("±", width, " %: LinearError ", linear.time, " s, ", linear.bytes, " bytes; ",
    "MonteCarlo ", random.time, " s, ", random.bytes, " bytes")

columns = "limits,frequency,quantity,row,column,linear_value,linear_deviation," *
          "draws_mean,draws_deviation,draws_skewness,draws_kurtosis,"
inputs = keys(draws(random.value))
println(file, columns, join("linear_" .* string.(inputs), ","), ",",
    join("draws_" .* string.(inputs), ","))

for (name, quantity) in ("R" => line -> real.(line.Z), "X" => line -> imag.(line.Z),
    "G" => line -> real.(line.Y), "B" => line -> imag.(line.Y))
    y = quantity(linear.value[])
    x = draws(quantity, random.value)
    shares = (sobol(quantity, linear.value)..., sobol(quantity, random.value)...)
    for k in CartesianIndices(y)
        k[1] > k[2] && continue # the matrices are symmetric
        z = (x[k] .- mean(x[k])) ./ std(x[k])
        row = (width, frequencies[k[3]], name, k[1], k[2], Measurements.value(y[k]),
            Measurements.uncertainty(y[k]), mean(x[k]), std(x[k]), mean(z .^ 3),
            mean(z .^ 4) - 3, (share[k] for share in shares)...)
        println(file, join(row, ","))
    end
end
close(file)
