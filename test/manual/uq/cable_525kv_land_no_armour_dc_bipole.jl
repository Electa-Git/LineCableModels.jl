# Two 525 kV land cables with a solid copper core of 68 mm and an aluminum
# sheath in a DC bipole, 1 m apart and 1 m deep.
#
# The 25 inputs are the dimensions of the cable and the properties of its materials. Each is
# uniform within 5 %, 10 % and 20 % of its value.
# `LinearError` and 1000 random values of `MonteCarlo` are computed at each frequency.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/cable_525kv_land_no_armour_dc_bipole.jl [file]`
# Results: `<file>`, by default `cable_525kv_land_no_armour_dc_bipole.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = sort!([exp10.(range(-3, 6; length = 226)); 50.0]) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "cable_525kv_land_no_armour_dc_bipole.csv"), "w")
for width in (5, 10, 20) # limits of each input [% of its value]
    problem = @parametric begin
        core_diameter = 68.0e-3 in percent(-width, width) # [m]
        inner_semicon_thickness = 1.8e-3 in percent(-width, width) # [m]
        insulation_thickness = 26.5e-3 in percent(-width, width) # [m]
        outer_semicon_thickness = 1.5e-3 in percent(-width, width) # [m]
        water_blocking_thickness = 0.3e-3 in percent(-width, width) # [m]
        pre_sheath_filler_thickness = 3.7e-3 in percent(-width, width) # [m]
        sheath_thickness = 1.2e-3 in percent(-width, width) # [m]
        post_sheath_filler_thickness = 2.2e-3 in percent(-width, width) # [m]
        jacket_thickness = 5.0e-3 in percent(-width, width) # [m]
        outer_semicon_skin_thickness = 0.3e-3 in percent(-width, width) # [m]
        core_rho = 6.0e-6 * π * 34.0e-3^2 in percent(-width, width) # [Ω·m]
        core_mu_r = 1.0 in percent(-width, width)
        core_alpha = 0.00393 in percent(-width, width) # [1/°C]
        inner_semicon_rho = 1000.0 in percent(-width, width) # [Ω·m]
        inner_semicon_eps_r = 1000.0 in percent(-width, width)
        outer_semicon_rho = 500.0 in percent(-width, width) # [Ω·m]
        outer_semicon_eps_r = 1000.0 in percent(-width, width)
        insulation_rho = 1.0e14 in percent(-width, width) # [Ω·m]
        insulation_eps_r = 2.4 in percent(-width, width)
        insulation_mu_r = 1.0 in percent(-width, width)
        sheath_rho = 2.8264e-8 in percent(-width, width) # [Ω·m]
        sheath_mu_r = 1.000022 in percent(-width, width)
        sheath_alpha = 0.00429 in percent(-width, width) # [1/°C]
        pe_rho = 1.97e14 in percent(-width, width) # [Ω·m]
        pe_eps_r = 2.5 in percent(-width, width)

        copper = Material(:conductor;
            electric = (; rho = core_rho, mu_r = core_mu_r, alpha = core_alpha))
        semicon_inner = Material(:semicon;
            electric = (; rho = inner_semicon_rho, eps_r = inner_semicon_eps_r))
        semicon_outer = Material(:semicon;
            electric = (; rho = outer_semicon_rho, eps_r = outer_semicon_eps_r))
        xlpe = Material(:insulator;
            electric = (; rho = insulation_rho, eps_r = insulation_eps_r,
                mu_r = insulation_mu_r))
        aluminum = Material(:conductor;
            electric = (; rho = sheath_rho, mu_r = sheath_mu_r, alpha = sheath_alpha))
        pe = Material(:insulator; electric = (; rho = pe_rho, eps_r = pe_eps_r))

        design = @design "cable_525kv_land_no_armour_dc_bipole" begin
            @terminal :core begin
                core(copper; r = core_diameter / 2)
            end
            screen(below, semicon_inner; t = inner_semicon_thickness, tag = :core_semicon_inner)
            insulation(below, xlpe; t = insulation_thickness, tag = :core_insulation)
            screen(below, semicon_outer; t = outer_semicon_thickness, tag = :core_semicon_outer)
            screen(below, semicon_outer; t = water_blocking_thickness,
                tag = :core_water_blocking)
            jacket(below, pe; t = pre_sheath_filler_thickness, tag = :core_pre_sheath_filler)
            @terminal :sheath begin
                sheath(below, aluminum; t = sheath_thickness)
            end
            jacket(below, pe; t = post_sheath_filler_thickness, tag = :sheath_post_filler)
            jacket(below, pe; t = jacket_thickness, tag = :sheath_jacket)
            screen(below, semicon_outer; t = outer_semicon_skin_thickness,
                tag = :sheath_semicon_skin)
        end
        system = @system "cable_525kv_land_no_armour_dc_bipole" line_length = 150.0e3 begin # [m]
            @at design (-0.5, -1.0) core=1 sheath=2 # [m]
            @at design (0.5, -1.0) core=3 sheath=4
        end
        earth = homogeneous(electric = (; rho = 1000.0, eps_r = 10.0)) # [Ω·m]
        LineParametersProblem(system, earth;
            temperature = 70.0, frequencies) # [°C]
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
    width == 5 && println(file, columns, join("linear_" .* string.(inputs), ","), ",",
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
end
close(file)
