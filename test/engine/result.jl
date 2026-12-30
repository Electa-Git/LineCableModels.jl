@testset "Engine results" begin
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
        # The deviation at a frequency is the largest entry of the difference between the
        # fem and analytical rows, over the largest analytical diagonal entry. Its maximum
        # over the stored frequencies stays within 0.002 of the recorded value. The
        # finite-element test compares the deviation of a new solve with this maximum.
        @testset "the stored finite-element rows of $case deviate as recorded" begin
            facts = Dict(
                "two_bare_wires" => (Z = 0.000376, Y = 0.000732),
                "two_insulated_wires" => (Z = 0.000374, Y = 1.38e-6),
                "coaxial_circular_strands" => (Z = 0.046, Y = 0.122),
                "coaxial_rectangular_strands" => (Z = 0.046, Y = 0.122),
                "overhead_bare_wires" => (Z = 0.000555, Y = 0.000507),
                "mixed_bare_wires" => (Z = 0.000143, Y = 0.000136),
                "one_bare_wire" => (Z = 1.86e-5, Y = 1.87e-5),
                "one_insulated_sector" => (Z = 0.00832, Y = 0.0178),
                "milliken_solid_segments" => (Z = 0.034, Y = 0.00415),
                "three_insulated_sectors" => (Z = 0.00795, Y = 0.115),
                "three_cores_steel_pipe" => (Z = 0.000495, Y = 0.00019))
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
