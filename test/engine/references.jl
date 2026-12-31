# The reference systems against their finite-element rows. The quantities are those of a source
# between two conductors with the others open. The two are a conductor and the earth, two
# conductors of a cable, or the same conductor of two cables. An entry of `Z` has the earth
# return in it, which hides the cable. With the neutral of the sector cable at order 0, the
# inductance of the loop of two cores is 27 % too large. The reactances of the matrix are then
# within 1.4 %.
@testset "the reference systems against their finite-element rows" begin
    # The keywords of the formulation of a case, where they are not the defaults.
    keywords = Dict(
        "three_cores_steel_pipe" => (
            internal_impedance = :schelkunoff1934 => (order = 20,),
            shunt = :series => (order = 20,)),
        "cable_30kv_630mm2_trefoil" => (transposition = true,),
        ("cable_$case" => (bundle = false, kron = false)
        for case in ("30kv_na2xs2y_630mm2_trefoil", "132kv_630mm2_flathor",
            "18kv_1000mm2_trefoil", "380kv_2000mm2_flatver",
            "220kv_milliken_1x2500_252_trefoil", "640kv_2000mm2_bipole"))...)
    folder = joinpath(@__DIR__, "..", "references")
    # The frequencies and the matrices of a file.
    function stored(path)
        rows = [split(line, ',') for line in eachline(path) if startswith(line, "fem")]
        frequencies = sort!(unique(parse(Float64, row[2]) for row in rows))
        n = maximum(parse(Int, row[4]) for row in rows)
        Z, Y = (zeros(ComplexF64, n, n, length(frequencies)) for _ in 1:2)
        for (_, f, matrix, row, column, x, y) in rows
            k = searchsortedfirst(frequencies, parse(Float64, f))
            (matrix == "Z" ? Z : Y)[parse(Int, row), parse(Int, column), k] = complex(
                parse(Float64, x), parse(Float64, y))
        end
        return (; frequencies, Z, Y)
    end
    declared = [case => include(joinpath(folder, case, "problem.jl"))
                for case in readdir(folder) if startswith(case, "cable_")]
    # Each band has its own row. The largest error is often at 10 MHz, and one row for all
    # frequencies would not show an error at 50 Hz.
    bands = (("up to 100 Hz", 0.0, 1.0e2), ("100 Hz to 10 kHz", 1.0e2, 1.0e4),
        ("above 10 kHz", 1.0e4, Inf))
    seen(M, i, j) = i == j ? M[i, i] : M[i, i] + M[j, j] - M[i, j] - M[j, i]
    # A label of a terminal is `cable:<number>:<conductor>`.
    function compared(case, result, fem)
        labels = [split(label, ':')[2:3] for label in result.terminals]
        slices(M) = eachslice(M; dims = 3)
        for (i, (cable, name)) in pairs(labels), (j, (other, partner)) in pairs(labels)

            i <= j && (cable == other || name == partner) || continue
            pair = i == j ? "$name and earth" :
                   cable == other ? "$name and $partner" :
                   "$name and $name of another cable"
            Z, Z_fem = ([seen(M, i, j) for M in slices(M)] for M in (result.Z, fem.Z))
            Y,
            Y_fem = ([inv(seen(inv(M), i, j)) for M in slices(M)]
            for M in (result.Y, fem.Y))
            for (quantity, value, expected) in (("R", real(Z), real(Z_fem)),
                    ("X", imag(Z), imag(Z_fem)), ("Y", Y, Y_fem)),
                (band, low, high) in bands

                k = findall(f -> low < f <= high, fem.frequencies)
                isempty(k) && continue
                @test accurate(case, "$quantity of $pair, $band", value[k], expected[k];
                    by = :finite_elements)
            end
        end
    end
    @testset "$case" for (case, reference) in [REFERENCES; declared]
        fem = stored(joinpath(folder, case, "matrices.csv"))
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, fem.frequencies)
        compared(case,
            compute(problem, CoaxialFormulation(; get(keywords, case, (;))...)), fem)
    end
    # Four layers, of which the equivalent earth of Xue has a negative permittivity.
    @testset "a layered earth under the equivalent earth of Xue" begin
        reference = Dict(REFERENCES)["two_bare_wires"]
        earth = EarthModel((EarthLayer(electric = (; rho = Inf)),
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0), thickness = 5.0),
            EarthLayer(electric = (; rho = 500.0, eps_r = 20.0), thickness = 10.0),
            EarthLayer(electric = (; rho = 50.0, eps_r = 5.0))))
        fem = stored(joinpath(folder, "two_bare_wires", "xue2021.csv"))
        problem = LineParametersProblem(reference.system, earth;
            temperature = reference.temperature, fem.frequencies)
        compared("two_bare_wires, layered earth",
            compute(problem, CoaxialFormulation(equivalent_earth = :xue2021)), fem)
    end
end
