# Three 380 kV cables with a stranded copper core of 2000 mm² in a vertical flat
# formation, 0.5 m apart, with the top cable 1 m deep.
# The core, the screen of 14 copper wires with its tape and the aluminum tape are terminals.
#
# The 14 inputs are the dimensions of the cable. Each is uniform within 10 % of its value.
# `LinearError` and 1000 random values of `MonteCarlo` are computed at each frequency.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/cable_380kv_2000mm2_flatver.jl [file]`
# Results: `<file>`, by default `cable_380kv_2000mm2_flatver.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = 10.0 .^ range(0, 6; length = 101) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "cable_380kv_2000mm2_flatver.csv"), "w")
width = 10 # limits of each input [% of its value]
problem = @parametric begin
    core_wire_diameter = 6.543707e-3 in percent(-width, width) # [m]
    core_lay_ratio = 13.0 in percent(-width, width)
    screen_wire_diameter = 6.543707e-3 in percent(-width, width) # [m]
    screen_lay_ratio = 10.0 in percent(-width, width)
    semicon_tape_thickness = 0.3e-3 in percent(-width, width) # [m]
    inner_semicon_thickness = 0.768e-3 in percent(-width, width) # [m]
    insulation_thickness = 28.0e-3 in percent(-width, width) # [m]
    outer_semicon_thickness = 0.472e-3 in percent(-width, width) # [m]
    copper_tape_thickness = 0.1e-3 in percent(-width, width) # [m]
    copper_tape_width = 10.0e-3 in percent(-width, width) # [m]
    copper_tape_lay_ratio = 10.0 in percent(-width, width)
    water_blocking_thickness = 0.94e-3 in percent(-width, width) # [m]
    aluminum_tape_thickness = 0.15e-3 in percent(-width, width) # [m]
    jacket_thickness = 5.05e-3 in percent(-width, width) # [m]

    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429)) # [Ω·m], [1/°C]
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393)) # [Ω·m], [1/°C]
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5)) # [Ω·m]
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3)) # [Ω·m]
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0)) # [Ω·m]
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0)) # [Ω·m]
    polyacrylate = Material(:semicon; electric = (; rho = 5.3e3, eps_r = 32.3)) # [Ω·m]

    design = @design "380kV_2000mm2" begin
        @terminal :core begin
            stranded(
                copper; shape = Circular(core_wire_diameter / 2), n = (1, 6, 12, 18, 24),
                lay = LayRatio(core_lay_ratio),
                start_angle = (0, 0, π / 12, 0, π / 24),
                boundary = Circular(9core_wire_diameter / 2), tag = :core)
        end
        screen(below, polyacrylate; t = semicon_tape_thickness, tag = :core_semicon_tape_inner)
        screen(below, semicon1; t = inner_semicon_thickness, tag = :core_semicon_inner)
        insulation(below, xlpe; t = insulation_thickness, tag = :core_insulation)
        screen(below, semicon2; t = outer_semicon_thickness, tag = :core_semicon_outer)
        screen(below, polyacrylate; t = semicon_tape_thickness, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            wires(below, copper; shape = Circular(screen_wire_diameter / 2), n = 14,
                lay = LayRatio(screen_lay_ratio), tag = :sheath_wires)
            tape(below, copper; w = copper_tape_width, t = copper_tape_thickness,
                lay = LayRatio(copper_tape_lay_ratio), tag = :sheath_tape)
        end
        screen(below, polyacrylate; t = water_blocking_thickness, tag = :sheath_water_blocking)
        @terminal :jacket begin
            sheath(below, aluminum; t = aluminum_tape_thickness, tag = :jacket_aluminum_tape)
        end
        jacket(below, pe; t = jacket_thickness, tag = :jacket_insulation)
    end
    system = @system "cable_380kv_2000mm2_flatver" line_length = 1000.0 begin # [m]
        @flat design (0.0, -1.5) n=3 spacing=0.5 angle=-π/2 core=1:3:7 sheath=2:3:8 jacket=3:3:9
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
