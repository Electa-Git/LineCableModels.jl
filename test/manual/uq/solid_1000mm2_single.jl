# One cable with a solid aluminum core of 1000 mm², 1 m deep.
#
# The 2 inputs are the dimensions of the cable. Each is uniform within 10 % of its value.
# `LinearError` and 1000 random values of `MonteCarlo` are computed at each frequency.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/solid_1000mm2_single.jl [file]`
# Results: `<file>`, by default `solid_1000mm2_single.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = 10.0 .^ range(0, 6; length = 101) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "solid_1000mm2_single.csv"), "w")
width = 10 # limits of each input [% of its value]
problem = @parametric begin
    core_area = 1000.0e-6 in percent(-width, width) # [m²]
    t = 8.3e-3 in percent(-width, width) # [m]

    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429)) # [Ω·m], [1/°C]
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5)) # [Ω·m]

    design = @design "solid_1000mm2" begin
        @terminal :core begin
            core(aluminum; r = sqrt(core_area / π))
        end
        insulation(below, xlpe; t)
    end
    system = @system "solid_1000mm2_single" line_length = 1000.0 begin # [m]
        @at design (0.0, -1.0) core = 1 # [m]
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
