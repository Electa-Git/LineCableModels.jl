using LinearAlgebra: Diagonal, norm

@testset "Symmetrical components" begin
    problem = flat_problem(; frequencies = [50.0, 1.0e3, 1.0e5])
    a = cis(2π / 3)
    T = [1 1 1; 1 a^2 a; 1 a a^2] / sqrt(3)

    # The sequences of an untransposed line are coupled, and its matrices are full.
    # Between sequences the series admittance of the last end is not the transpose of that of the first.
    @testset "one circuit" begin
        model = ExactPi(bothends(compute(problem, CoaxialFormulation()), 1.0e4, :sheath))
        sequences = @inferred fortescue(model)
        for k in eachindex(model.frequencies), side in (:first, :last)

            @test sequences.Yseries[side][:, :, k] ≈
                  inv(T) * model.Yseries[side][:, :, k] * T
            @test sequences.Yshunt[side][:, :, k] ≈ inv(T) * model.Yshunt[side][:, :, k] * T
        end
        @test sequences.terminals ==
              ["$name:cable:1:core,cable:2:core,cable:3:core"
               for name in ("zero", "positive", "negative")]
        @test sequences.line_length == model.line_length
        # The result had the type of `model`, so a second transformation gave other numbers without a
        # message: a resistance of 0.2186 per unit for one of 0.0622, in a cross-bonded cable of 12 km.
        @test_throws MethodError fortescue(sequences)
    end

    # For equal couplings each sequence is a line of its own, with s - m or s + 2m of Z and Y.
    @testset "equal couplings" begin
        line = grounded_cores(compute(problem, CoaxialFormulation()); transposed = true)
        circuit = fortescue(ExactPi(line; line_length = 1.0e4))
        for (row, m) in ((1, 2), (2, -1), (3, -1))
            z = line.Z[1, 1, :] + m * line.Z[1, 2, :]
            y = line.Y[1, 1, :] + m * line.Y[1, 2, :]
            zc, x = sqrt.(z ./ y), sqrt.(z .* y) .* 1.0e4
            @test resistance(circuit).first[row, row, :] ≈ real(zc .* sinh.(x)) rtol = 1e-11
            @test reactance(circuit).last[row, row, :] ≈ imag(zc .* sinh.(x)) rtol = 1e-11
            shunt = tanh.(x ./ 2) ./ zc
            @test conductance(circuit).first[row, row, :] ≈ real(shunt) rtol = 1e-9
            @test susceptance(circuit).last[row, row, :] ≈ imag(shunt) rtol = 1e-11
        end
        for k in eachindex(line.frequencies)
            Ys = circuit.Yseries.first[:, :, k]
            @test norm(Ys - Diagonal(Ys)) < 1e-11 * norm(Ys)
        end
    end

    # The rows of a line follow its cables, here the core and the sheath of each, and each
    # circuit is given by its rows.
    @testset "circuits of a line" begin
        model = NominalPi(
            compute(flat_problem(; frequencies = [50.0]), CoaxialFormulation());
            line_length = 1.0e4)
        cores,
        sheaths = (findall(endswith(name), model.terminals) for name in ("core", "sheath"))
        sequences = @inferred fortescue(model, [cores, sheaths])
        Y = model.Yseries.first[:, :, 1]
        @test sequences.Yseries.first[1:3, 1:3, 1] ≈ T' * Y[cores, cores] * T
        @test sequences.Yseries.first[1:3, 4:6, 1] ≈ T' * Y[cores, sheaths] * T
        @test startswith(sequences.terminals[5], "positive:cable:1:sheath,")
        alone = fortescue(model, [cores, sheaths[1:1], sheaths[2:3]])
        @test alone.Yseries.first[4, 4, 1] ≈ Y[sheaths[1], sheaths[1]]
        @test alone.terminals[4:5] ==
              ["cable:1:sheath", "sequence:0:cable:2:sheath,cable:3:sheath"]
        for circuits in ([cores], [cores, cores], [cores, sheaths, [7]])
            @test_throws ArgumentError fortescue(model, circuits)
        end
    end
end
