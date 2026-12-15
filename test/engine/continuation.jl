using LinearAlgebra: norm, normalize

@testset "Modes continued on their own" begin
    Engine = LineCableModels.Engine
    formulation = CoaxialFormulation(; modes = :fan2009)
    options = Engine.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = true)
    # Each reference case on five frequencies, two decades apart, and three cases on their own
    # lists: every root is found, within 1e-9 of the roots of `compute` on the whole list,
    # whose searches stop at a relative step of 1e-10. Z and Y come from the residues, which
    # both layers take from the Cauchy sum of `modal!`, stopped where two sums agree within
    # √rtol: they agree within 1e-7.
    sparse = [1, 26, 51, 76, 101]
    for (case, problem) in REFERENCES
        old = compute(problem, formulation)
        lists = case in ("two_bare_wires", "two_insulated_wires", "three_cores_steel_pipe") ?
                (sparse, eachindex(problem.frequencies)) : (sparse,)
        for list in lists
            state = Engine.init(
                LineParametersProblem(problem.system, problem.earth;
                    temperature = problem.temperature,
                    frequencies = problem.frequencies[list]),
                formulation, options)
            for k in eachindex(list)
                Engine.step!(state, k)
            end
            Γ = old.roots.Γ[:, list]
            @test all(state.valid)
            @test maximum(abs.(state.roots.Γ .- Γ) ./ abs.(Γ)) <= 1e-9
            for (k, j) in enumerate(list)
                Z, Y = old.parameters.Z[:, :, j], old.parameters.Y[:, :, j]
                @test maximum(abs, state.Z[:, :, k] - Z) <= 1e-7 * maximum(abs, Z)
                @test maximum(abs, state.Y[:, :, k] - Y) <= 1e-7 * maximum(abs, Y)
            end
            @test all(state.trace.accepted)
        end
    end
    # Two cables buried 0.2 m apart, at 50 Hz, 10 kHz and 1 MHz. Each mode reaches
    # the next frequency by its own halvings, and every root lies within 1e-9 of the roots on
    # 25 frequencies per decade.
    copper = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.0e14, 2.3)
    design = @design "s208" begin
        @terminal :core begin
            core(copper; r = 10e-3)
        end
        insulation(xlpe; t = 5.0e-3)
        @terminal :sheath begin
            sheath(copper; t = 0.5e-3)
        end
        jacket(xlpe; t = 2e-3)
    end
    system = build(CableSystem, [design, design], [Placement(0.0, -1.0), Placement(0.2, -1.0)];
        connections = [[:core => 1, :sheath => 0], [:core => 2, :sheath => 0]], id = "s208",
        line_length = 1.0)
    earth = homogeneous(rho = 100.0, eps_r = 10.0)
    frequencies = [50.0, 1e4, 1e6]
    grid = sort(unique([frequencies; 10.0 .^ range(log10(50.0), 6; length = 108)]))
    dense = compute(LineParametersProblem(system, earth; frequencies = grid), formulation)
    state = Engine.init(LineParametersProblem(system, earth; frequencies), formulation, options)
    for k in eachindex(frequencies)
        Engine.step!(state, k)
    end
    Γ = dense.roots.Γ[:, [findfirst(==(f), grid) for f in frequencies]]
    @test all(state.valid)
    @test maximum(abs.(state.roots.Γ .- Γ) ./ abs.(Γ)) <= 1e-9
    @test any(>(0), state.trace.halvings)
    # Under a prescribed Γ no root is sought: Z and Y are the pair at the point, and the modes
    # are the eigenpairs of `Y Z`, continued by the formula of the slot, as in `compute`. Where
    # two eigenvalues coincide, as two of the three cores in the pipe, the old layer continues
    # them from predicted vectors and the new one from the eigenpairs before, and their order
    # can differ.
    point = :martins2026 => (Γ = EarthLayer(Inf, 1.0, 1.0),)
    prescribed = CoaxialFormulation(;
        earth_impedance = point, earth_admittance = point, modes = :fan2009)
    for case in ("two_insulated_wires", "three_cores_steel_pipe")
        problem = Dict(REFERENCES)[case]
        old = compute(problem, prescribed)
        state = Engine.init(problem, prescribed,
            Engine.ComputationOptions(Engine.LCMBackend, typeof(prescribed)))
        for k in eachindex(problem.frequencies)
            Engine.step!(state, k)
        end
        @test state.Z == old.parameters.Z && state.Y == old.parameters.Y
        for k in eachindex(problem.frequencies)
            @test sort(state.roots.Γ[:, k]; by = reim) == sort(old.roots.Γ[:, k]; by = reim)
        end
    end
    # The value of a search, the eigenvalue followed by its vector, takes no bytes: the
    # eigendecomposition runs in its workspace. At an accepted root it vanishes.
    problem = Dict(REFERENCES)["two_insulated_wires"]
    state = Engine.init(problem, formulation, options)
    Engine.step!(state, 1)
    m = size(state.buffers.M, 1)
    A = zeros(ComplexF64, m, m)
    workspace = (; M = zeros(ComplexF64, m, m), A,
        eigen = Engine.EigenWs(A; lvecs = true, rvecs = true),
        direction = zeros(ComplexF64, m), index = Ref(0))
    p = last(state.eigentracking.previous[1])
    workspace.direction .= normalize(p.q)
    sample = (f = problem.frequencies[1], media = state.media, Γ = sqrt(p.w),
        κ = (p.κ[1], p.κ[2]))
    bytes = (state, sample, workspace) -> @allocated LineCableModels.Engine.objective(
        state, sample, workspace)
    @test abs(Engine.objective(state, sample, workspace)) <=
          1e-9 * maximum(abs, view(state.Z, :, :, 1))
    bytes(state, sample, workspace)
    @test bytes(state, sample, workspace) == 0
end
