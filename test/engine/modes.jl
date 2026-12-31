using JET
using LinearAlgebra: Diagonal, Eigen, diag, dot, eigen, norm, normalize, opnorm, svdvals

@testset "Modes" begin
    Engine = LineCableModels.Engine
    # The slot holds none by default and a formula of the family by its identifier.
    @test CoaxialFormulation().modes === ()
    @test CoaxialFormulation(; modes = :fan2009).modes isa Engine.Modes.Formula{:fan2009}
    @test CoaxialFormulation(; modes = :fan2009) === CoaxialFormulation(; modes = :fan2009)
    @test (@formulation begin
        modes = :wedepohl1996
    end) === CoaxialFormulation(; modes = :wedepohl1996)
    @test_throws "unknown Modes formula :nope" CoaxialFormulation(; modes = :nope)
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
        Ti = propagation.roots.Ti[:, :, k]
        Γ = propagation.roots.Γ[:, k]
        @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-10 * opnorm(A) * norm(Ti)
        # The characteristic admittance and the propagation of the currents.
        Tv = plain.Z[:, :, k] * Ti / Diagonal(Γ)
        @test propagation.Yc[:, :, k] ≈ Ti / Tv
        @test propagation.H[:, :, k] ≈
              Ti * Diagonal(exp.(-Γ .* overhead.system.line_length)) / Ti
    end
    # Over the length ℓ, the propagation of the currents scales each mode by its decay
    # exp(−α ℓ) and turns it by the phase −β ℓ. At 10 MHz the modes of the overhead pair
    # travel at 0.99 to 1 times the speed of light.
    ℓ = overhead.system.line_length
    for k in (1, 51, 101)
        Ti = propagation.roots.Ti[:, :, k]
        carried = diag(Ti \ propagation.H[:, :, k] * Ti)
        @test abs.(carried) ≈ exp.(-alpha(propagation)[:, k] .* ℓ)
        @test angle.(carried) ≈ -beta(propagation)[:, k] .* ℓ
    end
    @test all(v -> 0.99 < v / 299792458 < 1, velocity(propagation)[:, end])
    # Where the earth formulas write Γ, each formula of the family continues the eigenpairs of
    # `Y Z`, and the pair is the one at the point.
    for id in Engine.Modes.FORMULAS
        tracked = compute(overhead, CoaxialFormulation(; point..., modes = id))
        @test tracked.parameters.Z == plain.Z && tracked.parameters.Y == plain.Y
        for k in (1, 51, 101)
            A = plain.Y[:, :, k] * plain.Z[:, :, k]
            Ti = tracked.roots.Ti[:, :, k]
            Γ = tracked.roots.Γ[:, k]
            @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-10 * opnorm(A) * norm(Ti)
        end
    end
    # Where the earth formulas write a medium, Γ is its propagation constant at each
    # frequency. The pair is the one at that point, and its modes are eigenpairs of `Y Z`.
    medium = EarthLayer(electric = (; rho = Inf, eps_r = 1.0201))
    within = (earth_impedance = :martins2026 => (Γ = medium,),
        earth_admittance = :martins2026 => (Γ = medium,))
    pair = compute(overhead, CoaxialFormulation(; within...))
    guided = compute(overhead, CoaxialFormulation(; within..., modes = :fan2009))
    @test guided.parameters.Z == pair.Z && guided.parameters.Y == pair.Y
    for k in (1, 51, 101)
        A = pair.Y[:, :, k] * pair.Z[:, :, k]
        Ti = guided.roots.Ti[:, :, k]
        Γ = guided.roots.Γ[:, k]
        @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-10 * opnorm(A) * norm(Ti)
    end
    # Carson's formula and the ideal earth do not depend on Γ. The modes are the eigenpairs of
    # `Y Z` with each formula of the slot, and the pair is that of the formulas. Without the
    # method of `Γx` for these formulas, the loop solved the modal equation for them: it refused
    # three formulas of the slot and rebuilt the pair from the modes.
    classical = (earth_impedance = :carson1926, earth_admittance = :ideal)
    carson = compute(overhead, CoaxialFormulation(; classical...))
    for id in Engine.Modes.FORMULAS
        tracked = compute(overhead, CoaxialFormulation(; classical..., modes = id))
        @test tracked.parameters.Z == carson.Z && tracked.parameters.Y == carson.Y
        for k in (1, 51, 101)
            A = carson.Y[:, :, k] * carson.Z[:, :, k]
            Ti = tracked.roots.Ti[:, :, k]
            Γ = tracked.roots.Γ[:, k]
            @test norm(A * Ti - Ti * Diagonal(Γ .^ 2)) <= 1e-10 * opnorm(A) * norm(Ti)
        end
    end
    # Where the loop solves Γ, the slot takes `:fan2009` alone. The other formulas continue
    # eigenvalues, and the computation refuses them before it runs.
    for id in (:chrysochos2014, :vieira2026, :wedepohl1996)
        @test_throws "with no Γ prescribed, the modes take :fan2009" compute(overhead,
            CoaxialFormulation(; modes = id))
    end
    # The modes of a transposed line keep the real basis of the discrete Fourier transform.
    transposed = compute(overhead,
        CoaxialFormulation(; point..., modes = :fan2009, transposition = true))
    @test all(k -> isapprox(transposed.roots.Ti[:, :, k], [1 1; 1 -1]; atol = 1e-10),
        axes(transposed.roots.Ti, 3))
    # Where none is written, Γx is solved, and the solved modes form the pair at every
    # frequency of the overhead pair. At 0.1 Hz the pair is the one at Γx = 0, to the step of
    # the difference of the residues.
    formulation = CoaxialFormulation(; modes = :fan2009)
    solved = compute(overhead, formulation)
    @test solved.parameters.frequencies == overhead.frequencies
    @test isapprox(solved.parameters.Z[:, :, 1], plain.Z[:, :, 1]; rtol = 1e-6)
    @test isapprox(solved.parameters.Y[:, :, 1], plain.Y[:, :, 1]; rtol = 1e-6)
    # Each solved Γ is a root of the modal equation: the modal matrix at Γx = Γ is singular.
    state = Engine.init(overhead, formulation,
        LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation)))
    M = Matrix{ComplexF64}(undef, 2, 2)
    for k in (11, 51, 91)
        f = overhead.frequencies[k]
        media = formulation.equivalent_earth(
            overhead.earth, formulation.earth_properties, f)
        Engine.stepfrequency!(state, f, media)
        γ² = map(medium -> medium.γ², media)
        for Γ in solved.roots.Γ[:, k]
            Engine.modal!(state, M,
                (; f, media, Γ, κ = (sqrt(γ²[1] - Γ^2), sqrt(γ²[2] - Γ^2))))
            σ = svdvals(M)
            @test σ[end] <= 1e-8 * σ[1]
        end
    end
    # The trace of the loop records each mode at each frequency, where the computation keeps
    # it. The loop accepts every mode of the overhead pair, at a relative step within `rtol`.
    traced = compute(overhead, formulation; trace = true)
    @test traced.roots.Γ == solved.roots.Γ
    @test size(traced.trace.relative_step) == size(traced.trace.evaluations) ==
          size(traced.trace.halvings) == size(traced.trace.accepted) ==
          (2, length(overhead.frequencies))
    @test all(traced.trace.accepted) && all(<=(1e-10), traced.trace.relative_step)
    @test all(>(0), traced.trace.evaluations)
    @test all(isempty, solved.trace)
    # Each mode follows its own accepted points. From 630 kHz, the next frequency is 10 MHz,
    # and the roots found there are those of the dense scan. A smaller `step_rtol` takes
    # middle frequencies to the same roots. Without halvings it leaves the modes with no root
    # at 10 MHz, and the frequency has no pair.
    jump = LineParametersProblem(overhead.system, overhead.earth;
        temperature = overhead.temperature,
        frequencies = [overhead.frequencies[1:86]; overhead.frequencies[end]])
    far = compute(jump, formulation; trace = true)
    @test isapprox(far.roots.Γ[:, end], solved.roots.Γ[:, end]; rtol = 1e-9)
    fine = compute(jump, formulation; trace = true, step_rtol = 0.01)
    @test all(>(0), fine.trace.halvings[:, end])
    @test isapprox(fine.roots.Γ[:, end], far.roots.Γ[:, end]; rtol = 1e-9)
    halted = compute(jump, formulation; trace = true, step_rtol = 0.01, max_halvings = 0)
    @test all(iszero, halted.trace.halvings) && !any(halted.trace.accepted[:, end])
    @test all(isnan, halted.roots.Γ[:, end])
    @test last(jump.frequencies) ∉ halted.parameters.frequencies
    # The default `rtol` leaves relative steps up to about 1e-10. Under a smaller one, every
    # accepted root lies within it.
    tight = compute(overhead, formulation; trace = true, rtol = 1e-12)
    @test all(tight.trace.accepted) && all(<=(1e-12), tight.trace.relative_step)
    # Equal cores in a steel pipe have modes whose roots coincide to the last digits. Their
    # vectors are any basis of one subspace. The residues of these modes form one block. Z then
    # does not depend on that basis: frequencies moved by 4 ulps move Z in its last digits.
    # At 0.1 Hz the solved pair is the pair at Γx = 0.
    pipe = Dict(REFERENCES)["three_cores_steel_pipe"]
    low = LineParametersProblem(pipe.system, pipe.earth;
        temperature = pipe.temperature, frequencies = pipe.frequencies[1:3])
    moved = LineParametersProblem(pipe.system, pipe.earth;
        temperature = pipe.temperature, frequencies = low.frequencies .* (1 + 4eps()))
    shared = compute(low, formulation)
    @test isapprox(shared.parameters.Z, compute(moved, formulation).parameters.Z;
        rtol = 1e-9)
    @test isapprox(
        shared.parameters.Z[:, :, 1], compute(low, CoaxialFormulation()).Z[:, :, 1];
        rtol = 1e-7)
    # A pair of insulated wires in the earth.
    insulated = Dict(REFERENCES)["two_insulated_wires"]
    @test compute(insulated, formulation).parameters.frequencies == insulated.frequencies
    # A pair of bare wires of 1 mm radius at 1 m depth in an earth of 1000 Ω·m. The common
    # mode has net current. Up to 50 Hz, the imaginary part of its Γ² over the γ₂² of the
    # earth is below −2.5. There the record keeps both roots and leaves out the pair.
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    wire = build(CableDesign, "bare_wire",
        Terminal(:core, Solid(:core_metal, Circular(1.0e-3), copper)))
    thin = LineParametersProblem(
        build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "thin_bare_wires",
            line_length = 1.0),
        homogeneous(electric = (; rho = 1000, eps_r = 10));
        frequencies = 10.0 .^ range(-1, 2; length = 31))
    leaking = compute(thin, formulation)
    @test leaking.parameters.frequencies == thin.frequencies[29:31]
    # The characteristic admittance of the record takes the roots at the frequencies of its
    # line parameters.
    for (j, k) in enumerate(findall(in(leaking.parameters.frequencies), thin.frequencies))
        Ti = leaking.roots.Ti[:, :, k]
        Tv = leaking.parameters.Z[:, :, j] * Ti / Diagonal(leaking.roots.Γ[:, k])
        @test leaking.Yc[:, :, j] ≈ Ti / Tv
    end
    @test !any(isnan, leaking.roots.Γ)
    @test isapprox(leaking.roots.Γ[:, 1],
        [1.0153596240255478e-3 + 2.6225211251518936e-7im,
            2.2163991974243173e-3 + 1.813890828225368e-7im]; rtol = 1e-9)
    # The same wires 1 m above the earth, of relative permittivity 1. Followed from 0.1 Hz,
    # the root of the common mode crosses the cut of the air between 31.6 and 100 MHz. At
    # 100 MHz its Γ leaves the first quadrant: the record keeps the root and leaves out the
    # pair.
    raised = LineParametersProblem(
        build(CableSystem, [wire, wire], [Placement(0.0, 1.0), Placement(1.0, 1.0)];
            connections = [[:core => 1], [:core => 2]], id = "raised_bare_wires",
            line_length = 1.0),
        homogeneous(electric = (; rho = 1000));
        frequencies = 10.0 .^ range(-1, 8; length = 19))
    crossed = compute(raised, formulation)
    @test crossed.parameters.frequencies == raised.frequencies[1:18]
    @test all(isfinite, crossed.roots.Γ[:, 19]) && imag(crossed.roots.Γ[1, 19]) < 0
    # A coaxial cable with its screen grounded, in an earth of 10 000 Ω·m and relative
    # permittivity 1. Above the relaxation frequency of the earth, the coaxial mode of the
    # insulation, of relative permittivity 8, is slower than the wave of the earth. The
    # imaginary part of its Γ² over γ₂² is positive, and the mode forms its pair at every
    # frequency.
    core = Terminal(:core, Solid(:core_metal, Circular(10.0e-3), copper))
    main = Solid(:core_insulation, offset(core, 8.0e-3),
        Material(:insulator; electric = (; rho = 1.0e14, eps_r = 8.0)))
    sheath = Terminal(:sheath, Solid(:sheath_copper, offset(main, 1.0e-3), copper))
    cable = build(CableDesign, "grounded_screen", core, main, sheath,
        Solid(:jacket, offset(sheath, 3.0e-3),
            Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))))
    slow = LineParametersProblem(
        build(CableSystem, [cable], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :sheath => 0]], id = "grounded_screen",
            line_length = 1.0),
        homogeneous(electric = (; rho = 1.0e4)); frequencies = 10.0 .^
                                                               range(5, 7; length = 5))
    @test compute(slow, formulation).parameters.frequencies == slow.frequencies
    # Two of these cables 1 m apart, with the screens on index 0. Without the Kron reduction
    # the first two rows are the cores and the last two the screens. The solved pair is the pair
    # of the same cables with an index for each conductor, whose rows alternate core and screen.
    apart = [Placement(-0.5, -1.0), Placement(0.5, -1.0)]
    grounded = LineParametersProblem(
        build(CableSystem, [cable, cable], apart;
            connections = [[:core => 1, :sheath => 0], [:core => 2, :sheath => 0]],
            id = "grounded_screens", line_length = 1.0),
        homogeneous(electric = (; rho = 100, eps_r = 10)); frequencies = 10.0 .^
                                                                         range(2, 3; length = 3))
    numbered = LineParametersProblem(
        build(CableSystem, [cable, cable], apart;
            connections = [[:core => 1, :sheath => 2], [:core => 3, :sheath => 4]],
            id = "numbered_screens", line_length = 1.0),
        grounded.earth; frequencies = grounded.frequencies)
    unreduced = CoaxialFormulation(; modes = :fan2009, kron = false)
    rows = compute(grounded, unreduced)
    alternating = compute(numbered, unreduced)
    @test rows.parameters.frequencies == grounded.frequencies
    @test isapprox(
        rows.parameters.Z, alternating.parameters.Z[[1, 3, 2, 4], [1, 3, 2, 4], :];
        rtol = 1e-9)
    @test isapprox(
        rows.parameters.Y, alternating.parameters.Y[[1, 3, 2, 4], [1, 3, 2, 4], :];
        rtol = 1e-9)
    # A search that does not find a root leaves NaN, and its frequency has no pair.
    short = LineParametersProblem(overhead.system, overhead.earth;
        frequencies = [1.0, 10.0], temperature = overhead.temperature)
    lost = compute(short, formulation; max_evals = 1)
    @test all(isnan, lost.roots.Γ) && all(isnan, lost.roots.Ti)
    @test all(isnan, alpha(lost)) && all(isnan, beta(lost)) && all(isnan, velocity(lost))
    @test isempty(lost.parameters.frequencies)
    # The loop of the modes is free of runtime dispatch, with Γ solved and under a
    # prescribed Γ with each formula of the modes.
    for formulation in (formulation,
        (CoaxialFormulation(; point..., modes = id) for id in Engine.Modes.FORMULAS)...)
        options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation))
        JET.@test_opt target_modules=(LineCableModels,) Engine.solve!(
            Engine.init(overhead, formulation, options))
    end
    # The controls of the loop are options of a computation with modes alone, and `trace` of
    # every computation. A computation without modes refuses each control as an unknown
    # option.
    @test keys(LineCableModels.defaults(Engine.LCMBackend, CoaxialFormulation)) == (:trace,)
    @test keys(LineCableModels.defaults(Engine.LCMBackend, typeof(formulation))) ==
          (:trace, :max_evals, :rtol, :step_rtol, :max_halvings)
    @testset "a computation without modes refuses $key" for (key, value) in
                                                            pairs((
        max_evals = 3, rtol = 1e-6,
        step_rtol = 0.5, max_halvings = 3))
        @test_throws "unknown options (:$key,)" compute(
            short, CoaxialFormulation(); key => value)
    end
    # The computation refuses a control outside its range before the loop runs.
    @testset "the loop refuses $key = $value" for (key, value) in
                                                  (
        (:max_evals, 0), (:max_halvings, -1), (:rtol, 0.0),
        (:rtol, Inf), (:step_rtol, 0.0), (:step_rtol, NaN))
        @test_throws "$key must be" compute(short, formulation; key => value)
    end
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
            # Eigenvalues equal to round-off, as the symmetric cores of a pipe give, have no
            # vector of their own. A continued vector can match any vector of its cluster.
            λ = predicted.values[j]
            cluster = findall(μ -> abs(μ - λ) <= 1e-12 * abs(λ), predicted.values)
            overlaps = [abs(dot(normalize(predicted.vectors[:, j]),
                            normalize(continued.vectors[:, c]))) for c in axes(A, 2)]
            @test argmax(overlaps) in cluster
        end
    end
end
