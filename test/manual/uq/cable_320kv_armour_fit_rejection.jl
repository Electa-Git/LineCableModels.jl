# Two 320 kV cables with a stranded copper core of 1600 mm² and a lead sheath,
# armored with 68 steel wires, in a DC bipole, 1 m apart and 1 m deep.
#
# The 33 inputs are the dimensions of the cable and the properties of its materials. Each is
# uniform within 5 %, 10 % and 20 % of its value. The bedding has the thickness that is drawn. When
# the 68 wires of the armor do not fit on it, all 33 inputs are drawn again, until 1000 cables are
# accepted. In `cable_320kv_armoured_dc_bipole.jl`, the bedding is made thicker in place of it.
# `LinearError` has the independent inputs, without the condition that the wires fit.
#
# Run from the repository root:
#     `julia --project=docs test/manual/uq/cable_320kv_armour_fit_rejection.jl [file]`
# Results: `<file>`, by default `cable_320kv_armour_fit_rejection.csv`.
# For each entry of R and X [Ω/m] and of G and B [S/m], the file has the nominal value and
# the standard deviation of `LinearError`, and the mean, the standard deviation, the skewness
# and the excess kurtosis of the random values. The last columns are the first-order Sobol
# indices of the inputs, for `LinearError` and for the random values. The time and the memory of
# the two studies are printed, with the number of rejected draws.

using LineCableModels, Measurements, Statistics
using Random: Xoshiro

frequencies = sort!([exp10.(range(-3, 6; length = 226)); 50.0]) # [Hz]
formulation = CoaxialFormulation(insulation_admittance = :lossy, semicon_admittance = :lossy)

file = open(get(ARGS, 1, "cable_320kv_armour_fit_rejection.csv"), "w")
for width in (5, 10, 20) # limits of each input [% of its value]
    problem = @parametric begin
        strand_diameter = 3.66e-3 in percent(-width, width) # [m]
        core_lay_ratio = 15.0 in percent(-width, width)
        inner_semicon_thickness = 2.0e-3 in percent(-width, width) # [m]
        insulation_thickness = 20.0e-3 in percent(-width, width) # [m]
        outer_semicon_thickness = 1.5e-3 in percent(-width, width) # [m]
        water_blocking_thickness = 0.3e-3 in percent(-width, width) # [m]
        sheath_thickness = 3.3e-3 in percent(-width, width) # [m]
        inner_sheath_thickness = 3.0e-3 in percent(-width, width) # [m]
        bedding_thickness = 6.21e-3 in percent(-width, width) # [m]
        armor_wire_diameter = 5.82e-3 in percent(-width, width) # [m]
        armor_lay_ratio = 15.0 in percent(-width, width)
        jacket_thickness = 10.0e-3 in percent(-width, width) # [m]
        core_rho = 1.724e-8 in percent(-width, width) # [Ω·m]
        core_mu_r = 1.0 in percent(-width, width)
        core_alpha = 0.00393 in percent(-width, width) # [1/°C]
        inner_semicon_rho = 1000.0 in percent(-width, width) # [Ω·m]
        inner_semicon_eps_r = 1000.0 in percent(-width, width)
        outer_semicon_rho = 500.0 in percent(-width, width) # [Ω·m]
        outer_semicon_eps_r = 1000.0 in percent(-width, width)
        insulation_rho = 1.0e14 in percent(-width, width) # [Ω·m]
        insulation_eps_r = 2.3 in percent(-width, width)
        insulation_mu_r = 1.0 in percent(-width, width)
        sheath_rho = 2.14e-7 in percent(-width, width) # [Ω·m]
        sheath_mu_r = 1.0 in percent(-width, width)
        sheath_alpha = 0.004 in percent(-width, width) # [1/°C]
        pe_rho = 1.97e14 in percent(-width, width) # [Ω·m]
        pe_eps_r = 2.3 in percent(-width, width)
        pp_rho = 1.0e15 in percent(-width, width) # [Ω·m]
        pp_eps_r = 2.8 in percent(-width, width)
        pp_mu_r = 1.0 in percent(-width, width)
        armor_rho = 1.38e-7 in percent(-width, width) # [Ω·m]
        armor_mu_r = 300.0 in percent(-width, width)
        armor_alpha = 0.0045 in percent(-width, width) # [1/°C]

        copper = Material(:conductor;
            electric = (; rho = core_rho, mu_r = core_mu_r, alpha = core_alpha))
        semicon_inner = Material(:semicon;
            electric = (; rho = inner_semicon_rho, eps_r = inner_semicon_eps_r))
        semicon_outer = Material(:semicon;
            electric = (; rho = outer_semicon_rho, eps_r = outer_semicon_eps_r))
        xlpe = Material(:insulator;
            electric = (; rho = insulation_rho, eps_r = insulation_eps_r,
                mu_r = insulation_mu_r))
        lead = Material(:conductor;
            electric = (; rho = sheath_rho, mu_r = sheath_mu_r, alpha = sheath_alpha))
        pe = Material(:insulator; electric = (; rho = pe_rho, eps_r = pe_eps_r))
        pp = Material(:insulator;
            electric = (; rho = pp_rho, eps_r = pp_eps_r, mu_r = pp_mu_r))
        steel = Material(:conductor;
            electric = (; rho = armor_rho, mu_r = armor_mu_r, alpha = armor_alpha))

        design = @design "cable_320kv_armour_fit_rejection" begin
            @terminal :core begin
                stranded(copper; shape = Circular(strand_diameter / 2),
                    n = (1, 6, 12, 18, 24, 30, 36), lay = LayRatio(core_lay_ratio),
                    boundary = Circular(13strand_diameter / 2), tag = :core)
            end
            screen(below, semicon_inner; t = inner_semicon_thickness, tag = :core_semicon_inner)
            insulation(below, xlpe; t = insulation_thickness, tag = :core_insulation)
            screen(below, semicon_outer; t = outer_semicon_thickness, tag = :core_semicon_outer)
            screen(below, semicon_outer; t = water_blocking_thickness,
                tag = :core_water_blocking)
            @terminal :sheath begin
                sheath(below, lead; t = sheath_thickness)
            end
            jacket(below, pe; t = inner_sheath_thickness, tag = :sheath_inner)
            bedding(below, pp; t = bedding_thickness, tag = :sheath_bedding)
            @terminal :armor begin
                wires(below, steel; shape = Circular(armor_wire_diameter / 2), n = 68,
                    lay = LayRatio(armor_lay_ratio), tag = :armor_wires)
            end
            jacket(below, pp; t = jacket_thickness, tag = :armor_jacket)
        end
        system = @system "cable_320kv_armour_fit_rejection" begin # [m]
            @at design (-0.5, -1.0) core=1 sheath=2 armor=3 # [m]
            @at design (0.5, -1.0) core=4 sheath=5 armor=6
        end
        earth = homogeneous(electric = (; rho = 1000.0, eps_r = 10.0)) # [Ω·m]
        LineParametersProblem(system, earth;
            temperature = 70.0, frequencies) # [°C]
    end

    # Each study is computed once before it is timed, because its first call is compiled.
    compute(problem, formulation, LinearError())
    compute(problem, formulation, MonteCarlo(1; rng = Xoshiro(1), max_rejections = 5000))
    linear = @timed compute(problem, formulation, LinearError())
    random = @timed compute(problem, formulation,
        MonteCarlo(1000; rng = Xoshiro(1), max_rejections = 5000))
    println("±", width, " %: LinearError ", linear.time, " s, ", linear.bytes, " bytes; ",
        "MonteCarlo ", random.time, " s, ", random.bytes, " bytes, ",
        random.value.rejections, " draws rejected")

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
