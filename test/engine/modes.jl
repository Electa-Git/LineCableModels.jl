using LinearAlgebra: Diagonal, Eigen, dot, eigen, norm, normalize, opnorm, svdvals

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
    # With a formula in the slot `modes`, `compute` gives the line in its modes. Under a
    # prescribed Γ, the line parameters are those of `compute` at the point, at every
    # frequency, and the modes are eigenpairs of `Y Z`.
    overhead = Dict(REFERENCES)["overhead_bare_wires"]
    point = (earth_impedance = :martins2026 => (Γ = 0,),
        earth_admittance = :martins2026 => (Γ = 0,))
    plain = compute(overhead, CoaxialFormulation(; point...))
    propagation = compute(overhead, CoaxialFormulation(; point..., modes = :fan2009))
    @test propagation isa PropagationParameters
    @test propagation.parameters.Z == plain.Z && propagation.parameters.Y == plain.Y
    @test propagation.parameters.frequencies == propagation.frequencies ==
          overhead.frequencies
    for k in eachindex(overhead.frequencies)
        A = plain.Y[:, :, k] * plain.Z[:, :, k]
        Ti = propagation.Ti[:, :, k]
        Γ = propagation.Γ[:, k]
        @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-10 * opnorm(A) * norm(Ti)
        # The characteristic admittance and the propagation of the currents.
        Tv = plain.Z[:, :, k] * Ti / Diagonal(Γ)
        @test propagation.Yc[:, :, k] ≈ Ti / Tv
        @test propagation.H[:, :, k] ≈
              Ti * Diagonal(exp.(-Γ .* overhead.system.line_length)) / Ti
    end
    @test alpha(propagation) == real.(propagation.Γ)
    @test beta(propagation) == imag.(propagation.Γ)
    @test velocity(propagation) ≈
          2π .* transpose(overhead.frequencies) ./ imag.(propagation.Γ)
    # The modes of a transposed line keep the real basis of the discrete Fourier transform.
    transposed = compute(overhead,
        CoaxialFormulation(; point..., modes = :fan2009, transposition = true))
    @test all(k -> isapprox(transposed.Ti[:, :, k], [1 1; 1 -1]; atol = 1e-10),
        axes(transposed.Ti, 3))
    # Where none is written, Γx is solved, and the solved modes form the pair at every
    # frequency of the overhead pair. At 0.1 Hz the pair is the one at Γx = 0, to the step of
    # the difference of the residues.
    formulation = CoaxialFormulation(; modes = :fan2009)
    solved = compute(overhead, formulation)
    @test solved.parameters.frequencies == overhead.frequencies
    @test isapprox(solved.parameters.Z[:, :, 1], plain.Z[:, :, 1]; rtol = 1e-6)
    @test isapprox(solved.parameters.Y[:, :, 1], plain.Y[:, :, 1]; rtol = 1e-6)
    # Each solved Γ is a root of the modal equation: the modal matrix at Γx = Γ is singular.
    input = Engine.CoaxialInput(overhead, formulation.options)
    buffers = Engine.initialize_buffers(formulation, overhead, input)
    M = Matrix{ComplexF64}(undef, 2, 2)
    for k in (11, 51, 91)
        f = overhead.frequencies[k]
        media = (first(overhead.earth.layers), buffers.earth.equivalent[k])
        Engine.to_buffer!(formulation, buffers, input, media, f, overhead.temperature)
        for Γ in solved.Γ[:, k]
            buffers.Γx[] = Γ
            buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- Γ^2)
            Engine.modal!(formulation, M, buffers, input, media, im * 2π * f)
            σ = svdvals(M)
            @test σ[end] <= 1e-8 * σ[1]
        end
    end
    # A pair of insulated wires in the earth.
    insulated = Dict(REFERENCES)["two_insulated_wires"]
    @test compute(insulated, formulation).parameters.frequencies == insulated.frequencies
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
