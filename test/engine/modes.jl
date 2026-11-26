using LinearAlgebra: Eigen, dot, eigen, norm, normalize, opnorm

@testset "Modes" begin
    Engine = LineCableModels.Engine
    # The slot holds none by default and a formula of the family by its identifier.
    @test CoaxialFormulation().modes === ()
    @test CoaxialFormulation(; modes = :fan2009).modes isa Engine.Modes.Formula{:fan2009}
    @test CoaxialFormulation(; modes = :fan2009) === CoaxialFormulation(; modes = :fan2009)
    @test (@formulation begin
        modes = :wedepohl1996
    end) === CoaxialFormulation(; modes = :wedepohl1996)
    @test_throws "unknown formula of the modes :nope" CoaxialFormulation(; modes = :nope)
    # With a formula in the slot `modes`, `compute` gives the line parameters of the default.
    overhead = Dict(REFERENCES)["overhead_bare_wires"]
    @test compute(overhead, CoaxialFormulation(; modes = :fan2009)).Z ==
          compute(overhead, CoaxialFormulation()).Z
    # Each formula continues the eigenpairs of `A = Y Z` over a step of 0.1 % of the frequency.
    # The predicted pairs come in the reverse of their order, and the formula returns the
    # eigenpairs of the next frequency in that order.
    @testset "$id on $case" for id in Engine.Modes.FORMULAS,
        case in ("overhead_bare_wires", "three_cores_steel_pipe")

        reference = Dict(REFERENCES)[case]
        f = 1.0e4
        problem = LineParametersProblem(reference.system, reference.earth;
            frequencies = [f, 1.001f], temperature = reference.temperature)
        result = compute(problem, CoaxialFormulation())
        A₀ = result.Y[:, :, 1] * result.Z[:, :, 1]
        A = result.Y[:, :, 2] * result.Z[:, :, 2]
        pairs = eigen(A₀)
        order = reverse(axes(A, 2))
        predicted = Eigen(pairs.values[order], pairs.vectors[:, order])
        continued = Engine.Modes.Formula(Val(id))(A, predicted, im * 2π * 1.001f)
        for j in axes(A, 2)
            v = continued.vectors[:, j]
            @test norm(A * v - continued.values[j] * v) <= 1e-12 * opnorm(A) * norm(v)
            overlaps = [abs(dot(normalize(predicted.vectors[:, j]),
                            normalize(continued.vectors[:, c]))) for c in axes(A, 2)]
            @test argmax(overlaps) == j
        end
    end
end
