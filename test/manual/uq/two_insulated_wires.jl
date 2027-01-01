# Two copper wires with 1 mm of insulation, 1 m apart and 1 m deep.
#
# The 2 inputs are the dimensions of the cable. Each is uniform within 10 % of its value.
# `LinearError` and 1000 random values of `MonteCarlo` are computed at each frequency.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/two_insulated_wires.jl [file]`
# Results: `<file>`, by default `two_insulated_wires.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = 10.0 .^ range(0, 6; length = 101) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "two_insulated_wires.csv"), "w")
width = 10 # limits of each input [% of its value]
problem = @parametric begin
    r = 42.5e-3 in percent(-width, width) # [m]
    t = 1.0e-3 in percent(-width, width) # [m]

    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393)) # [Ω·m], [1/°C]
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3)) # [Ω·m]

    wire = @design "insulated_wire" begin
        @terminal :core begin
            core(copper; r)
        end
        insulation(below, pe; t)
    end
    system = @system "two_insulated_wires" line_length = 1.0 begin # [m]
        @at wire (0.0, -1.0) core = 1 # [m]
        @at wire (1.0, -1.0) core = 2
    end
    earth = homogeneous(electric = (; rho = 0.1)) # [Ω·m]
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
