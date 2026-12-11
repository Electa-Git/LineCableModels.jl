@testset "Engine results" begin
    empty = Array{ComplexF64, 3}(undef, 0, 0, 0)
    trace = (Zin = empty, Pin = empty, Zg = empty, Pg = empty)
    Z = fill(complex(1.0e-4, 1.0e-3), 2, 2, 3)
    Y = fill(complex(0.0, 1.0e-9), 2, 2, 3)
    frequencies = [50.0, 1.0e3, 1.0e4]
    labels = ["cable:1:core", "cable:2:core"]
    result = LineParameters{Float64}

    @testset "Z and Y are square, with one slice per frequency and one label per row" begin
        @test size(result(Z, Y, frequencies, labels, 1.0, FEM(), trace).Y) == (2, 2, 3)
        @test_throws DimensionMismatch result(
            Z[:, :, 1:2], Y, frequencies, labels, 1.0, FEM(), trace)
        @test_throws DimensionMismatch result(
            Z, Y[1:1, 1:1, :], frequencies, labels, 1.0, FEM(), trace)
        @test_throws DimensionMismatch result(
            Z, Y, frequencies, labels[1:1], 1.0, FEM(), trace)
        @test_throws DimensionMismatch result(
            Z, Y, frequencies, labels, 1.0, FEM(), (Z = Z[:, :, 1:2],))
    end

    @testset "Z and Y are finite" begin
        @test_throws DomainError result(
            fill(complex(NaN), 2, 2, 3), Y, frequencies, labels, 1.0, FEM(), trace)
    end

    @testset "a Z that is not passive warns once, with its frequencies" begin
        active = copy(Z)
        active[1, 1, 2:3] .= complex(-1.0e-4, 1.0e-3)
        @test_logs (:warn,
            "the series impedance Z is not passive at 2 of 3 frequencies, from 1000.0 Hz " *
            "to 10000.0 Hz; the results may be nonphysical") result(
            active, Y, frequencies, labels, 1.0, FEM(), trace)
        @test_logs result(
            Z, fill(complex(-1.0e-6, 1.0e-9), 2, 2, 3),
            frequencies, labels, 1.0, FEM(), trace)
    end

    # One loop reads the fem and analytical rows of each case at the frequencies of the
    # fem rows.
    for (case, _) in REFERENCES
        path = joinpath(@__DIR__, "..", "references", case, "matrices.csv")
        rows = [split(line, ',')
                for line in eachline(path)
                if startswith(line, "fem") || startswith(line, "analytical")]
        stored = sort(unique(parse(Float64, row[2]) for row in rows if row[1] == "fem"))
        n = maximum(parse(Int, row[4]) for row in rows)
        matrices = Dict((source, quantity) => zeros(ComplexF64, n, n, length(stored))
        for source in ("fem", "analytical"), quantity in ("Z", "Y"))
        for row in rows
            k = findfirst(==(parse(Float64, row[2])), stored)
            k === nothing && continue
            i, j = parse(Int, row[4]), parse(Int, row[5])
            matrix = matrices[(row[1], row[3])]
            matrix[i, j, k] = complex(parse(Float64, row[6]), parse(Float64, row[7]))
        end
        @testset "the stored finite-element Z of $case is passive" begin
            @test_logs result(matrices[("fem", "Z")], matrices[("fem", "Y")], stored,
                ["cable:$i:core" for i in 1:n], 1.0, FEM(), trace)
        end
        # The deviation at a frequency is the largest entry of the difference between the
        # fem and analytical rows, over the largest analytical diagonal entry. Its maximum
        # over the stored frequencies stays within 0.002 of the recorded value. The
        # finite-element test compares the deviation of a new solve with this maximum.
        @testset "the stored finite-element rows of $case deviate as recorded" begin
            facts = Dict(
                "two_bare_wires" => (Z = 0.000376, Y = 0.000735),
                "two_insulated_wires" => (Z = 0.000374, Y = 1.64e-6),
                "coaxial_circular_strands" => (Z = 0.046, Y = 0.122),
                "coaxial_rectangular_strands" => (Z = 0.0491, Y = 0.122),
                "overhead_bare_wires" => (Z = 0.000555, Y = 0.000508),
                "mixed_bare_wires" => (Z = 0.000143, Y = 0.000145),
                "one_bare_wire" => (Z = 1.86e-5, Y = 1.87e-5),
                "one_insulated_sector" => (Z = 0.00832, Y = 0.0178),
                "milliken_solid_segments" => (Z = 0.0236, Y = 0.00415),
                "three_insulated_sectors" => (Z = 0.0574, Y = 0.403),
                "three_cores_steel_pipe" => (Z = 0.000495, Y = 0.000219))
            for quantity in ("Z", "Y")
                fem = matrices[("fem", quantity)]
                analytical = matrices[("analytical", quantity)]
                errors = [maximum(abs, fem[:, :, k] - analytical[:, :, k]) /
                          maximum(abs(analytical[i, i, k]) for i in 1:n)
                          for k in eachindex(stored)]
                @test abs(maximum(errors) - facts[case][Symbol(quantity)]) <= 0.002
            end
        end
    end
end
