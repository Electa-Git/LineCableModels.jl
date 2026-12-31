using LinearAlgebra: norm, normalize

@testset "Modes continued on their own" begin
    Engine = LineCableModels.Engine
    formulation = CoaxialFormulation(; modes = :fan2009)
    options = Engine.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = true)
    # Each reference case on five frequencies, two decades apart, and three cases on their own
    # lists: every root is found, within 1e-9 of the roots of `compute` on the whole list,
    # whose searches stop at a relative step of 1e-10. Z and Y come from the residues at the
    # roots: they agree within 1e-7.
    sparse = [1, 26, 51, 76, 101]
    for (case, problem) in REFERENCES
        whole = compute(problem, formulation)
        lists = case in (
            "two_bare_wires", "two_insulated_wires", "three_cores_steel_pipe") ?
                (sparse, eachindex(problem.frequencies)) : (sparse,)
        for list in lists
            state = Engine.init(
                LineParametersProblem(problem.system, problem.earth;
                    temperature = problem.temperature,
                    frequencies = problem.frequencies[list]),
                formulation, options)
            foreach(_ -> Engine.step!(state), list)
            Γ = whole.roots.Γ[:, list]
            @test all(state.valid)
            @test maximum(abs.(state.roots.Γ .- Γ) ./ abs.(Γ)) <= 1e-9
            for (k, j) in enumerate(list)
                Z, Y = whole.parameters.Z[:, :, j], whole.parameters.Y[:, :, j]
                @test maximum(abs, state.Z[:, :, k] - Z) <= 1e-7 * maximum(abs, Z)
                @test maximum(abs, state.Y[:, :, k] - Y) <= 1e-7 * maximum(abs, Y)
            end
            @test all(state.trace.accepted)
        end
    end
    # Two cables buried 0.2 m apart, at 50 Hz, 10 kHz and 1 MHz. Each mode reaches
    # the next frequency by its own halvings, and every root lies within 1e-9 of the roots on
    # 25 frequencies per decade.
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    design = @design "s208" begin
        @terminal :core begin
            core(copper; r = 10e-3)
        end
        insulation(below, xlpe; t = 5.0e-3)
        @terminal :sheath begin
            sheath(below, copper; t = 0.5e-3)
        end
        jacket(below, xlpe; t = 2e-3)
    end
    system = build(
        CableSystem, [design, design], [Placement(0.0, -1.0), Placement(0.2, -1.0)];
        connections = [[:core => 1, :sheath => 0], [:core => 2, :sheath => 0]], id = "s208",
        line_length = 1.0)
    earth = homogeneous(electric = (; rho = 100.0, eps_r = 10.0))
    frequencies = [50.0, 1e4, 1e6]
    grid = sort(unique([frequencies; 10.0 .^ range(log10(50.0), 6; length = 108)]))
    dense = compute(LineParametersProblem(system, earth; frequencies = grid), formulation)
    state = Engine.init(LineParametersProblem(system, earth; frequencies), formulation, options)
    foreach(_ -> Engine.step!(state), frequencies)
    Γ = dense.roots.Γ[:, [findfirst(==(f), grid) for f in frequencies]]
    @test all(state.valid)
    @test maximum(abs.(state.roots.Γ .- Γ) ./ abs.(Γ)) <= 1e-9
    @test any(>(0), state.trace.halvings)
    # The pair of the list's frequency stays in the first slot of the search through the
    # halvings below it. The second stores the pair of a halving.
    @test state.buffers.search.f[1] == last(frequencies)
    @test state.buffers.search.f[2] < last(frequencies)
    # The value of a search, the eigenvalue followed by its vector, takes no bytes: the
    # eigendecomposition runs in the arrays of the search. At an accepted root it vanishes.
    problem = Dict(REFERENCES)["two_insulated_wires"]
    state = Engine.init(problem, formulation, options)
    Engine.step!(state)
    p = last(state.eigentracking.previous[1])
    state.buffers.search.direction .= normalize(p.q)
    sample = (; p.f, p.media, p.Γ, p.κ)
    bytes = (state,
        sample) -> @allocated LineCableModels.Engine.objective!(state, sample, nothing)
    @test abs(first(Engine.objective!(state, sample, nothing))) <=
          1e-9 * maximum(abs, view(state.Z,:,:,1))
    bytes(state, sample)
    @test bytes(state, sample) == 0
    # Two frequencies one ulp apart, as a list joined with a `range` holds them: each mode
    # keeps one point there, and its roots are those of the list without the first.
    near,
    apart = (compute(
                 LineParametersProblem(problem.system, problem.earth;
                     temperature = problem.temperature, frequencies),
                 formulation)
    for frequencies in ([prevfloat(50.0), 50.0, 1e3], [50.0, 1e3]))
    @test !any(isnan, near.roots.Γ)
    @test maximum(abs.(near.roots.Γ[:, 2:3] .- apart.roots.Γ) ./ abs.(apart.roots.Γ)) <=
          1e-9
end
