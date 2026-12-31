using QuadGK: quadgk
using SpecialFunctions: besselk

function xue_axis(integrand, H, κ₁², κ₂², c)
    b = [v for q in (abs(sqrt(κ₁²)), abs(sqrt(κ₂²)), abs(c), 1 / H)
         for v in (q / 4, q, 4q) if !iszero(q)]
    return first(quadgk(integrand, sort(unique([0.0, b..., Inf]))...;
        rtol = 1.0e-13, atol = 0.0, maxevals = 10^8, order = 11))
end

function xue_entries(cables, earth, s, Γ)
    μ₀ = 4π * 1e-7
    ε₀ = 8.8541878128e-12
    air, layer = map(l -> l.electric, earth.layers)
    ŷ₁ = s * ε₀ * air.εᵣ
    ŷ₂ = 1 / layer.ρ + s * ε₀ * layer.εᵣ
    k_a² = -s * μ₀ * ŷ₁
    k_e² = -s * μ₀ * ŷ₂
    k_v² = -Γ^2
    τ = k_a² / k_e²
    κ₁² = k_v² - k_a²
    κ₂² = k_v² - k_e²
    c = sqrt(κ₂²) * ŷ₁ / ŷ₂
    n = length(cables)
    Zg = zeros(ComplexF64, n, n)
    Pg = zeros(ComplexF64, n, n)
    for i in 1:n, j in 1:n

        r_i = cables[i].radius
        h_i = abs(cables[i].y)
        h_j = abs(cables[j].y)
        H = h_i + h_j
        y = i == j ? r_i : abs(cables[i].x - cables[j].x)
        D = i == j ? r_i : hypot(y, h_i - h_j)
        D′ = hypot(y, H)
        Λ = besselk(0, sqrt(κ₂²) * D) - besselk(0, sqrt(κ₂²) * D′)
        Zg[i, j] = s * μ₀ / (2π) * (Λ +
                    2 * xue_axis(
            λ -> begin
                u₀ = sqrt(λ^2 + k_v² - k_a²)
                u₁ = sqrt(λ^2 + k_v² - k_e²)
                e = exp(-u₁ * H) * cos(y * λ)
                Δ₄ = e * λ^2 / ((u₀ + u₁) * u₁^2)
                Δ₆ = e / ((u₀ + u₁) * u₁^2)
                Δ₇ = e / ((u₀ + τ * u₁) * u₁^2)
                Δ₄ - k_e² * Δ₆ + k_v² * Δ₇
            end, H, κ₁², κ₂², c))
        Pg[i, j] = s / (2π * ŷ₂) * (Λ +
                    2 * xue_axis(
            λ -> begin
                u₀ = sqrt(λ^2 + k_v² - k_a²)
                u₁ = sqrt(λ^2 + k_v² - k_e²)
                e = exp(-u₁ * H) * cos(y * λ)
                Δ₅ = e * λ^2 / ((u₀ + τ * u₁) * u₁^2)
                Δ₆ = e / ((u₀ + u₁) * u₁^2)
                Δ₇ = e / ((u₀ + τ * u₁) * u₁^2)
                Δ₅ - k_e² * Δ₆ + k_v² * Δ₇
            end, H, κ₁², κ₂², c))
    end
    return (Zg, Pg)
end

@testset "Engine xue2018 earth" begin
    Engine = LineCableModels.Engine
    formulation = CoaxialFormulation(earth_impedance = :xue2018,
        earth_admittance = :xue2018)
    for case in ("two_bare_wires", "two_insulated_wires",
        "coaxial_circular_strands", "coaxial_rectangular_strands")
        @testset "$case" begin
            reference = Dict(REFERENCES)[case]
            (; cables) = coaxial_input(reference)
            n = length(cables)
            target_Z = zeros(ComplexF64, n, n, length(reference.frequencies))
            target_P = zeros(ComplexF64, n, n, length(reference.frequencies))
            for line in eachline(joinpath(
                @__DIR__, "..", "references", case, "xue2018.csv"))
                fields = split(line, ',')
                startswith(line, "analytical") || continue
                k = searchsortedfirst(reference.frequencies, parse(Float64, fields[2]))
                target = fields[3] == "Zg" ? target_Z : target_P
                target[parse(Int, fields[4]), parse(Int, fields[5]), k] = complex(
                    parse(Float64, fields[6]), parse(Float64, fields[7]))
            end
            result = compute(reference, formulation; trace = true)
            @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                          maximum(abs(target_Z[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-9
            @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                          maximum(abs(target_P[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-9
            @test (@inferred compute(reference, formulation)) isa Engine.LineParameters
            for (k, frequency) in enumerate(reference.frequencies)
                target_Z[:, :, k],
                target_P[:, :, k] = xue_entries(
                    cables, reference.earth, im * (2π * frequency), 0.0im)
            end
            @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                          maximum(abs(target_Z[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-8
            @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                          maximum(abs(target_P[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-8
        end
    end

    @testset "two_insulated_wires gamma" begin
        frequencies = Dict(REFERENCES)["two_insulated_wires"].frequencies
        # The rows hold Γ_k = j·1.01·2π·f_k/c, with c = 299 792 458 m/s. The lossless medium
        # with εr = 1.01² gives j·1.01·2π·f_k·√(μ₀ε₀), with the μ₀ = 4π·10⁻⁷ H/m of the
        # package: 2.7e-10 away. The bound 1e-9 of the comparison takes that difference.
        medium = EarthLayer(electric = (; rho = Inf, eps_r = 1.0201))
        Γ_k = [Engine.Γx(medium, im * (2π * f)) for f in frequencies]
        gamma = CoaxialFormulation(earth_impedance = :xue2018 => (Γ = medium,),
            earth_admittance = :xue2018 => (Γ = medium,))
        reference = Dict(REFERENCES)["two_insulated_wires"]
        (; cables) = coaxial_input(reference)
        n = length(cables)
        target_Z = zeros(ComplexF64, n, n, length(reference.frequencies))
        target_P = zeros(ComplexF64, n, n, length(reference.frequencies))
        for line in eachline(joinpath(
            @__DIR__, "..", "references", "two_insulated_wires", "xue2018-gamma.csv"))
            fields = split(line, ',')
            startswith(line, "analytical") || continue
            k = searchsortedfirst(reference.frequencies, parse(Float64, fields[2]))
            target = fields[3] == "Zg" ? target_Z : target_P
            target[parse(Int, fields[4]), parse(Int, fields[5]), k] = complex(
                parse(Float64, fields[6]), parse(Float64, fields[7]))
        end
        result = compute(reference, gamma; trace = true)
        @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                      maximum(abs(target_Z[i, i, k]) for i in 1:n)
        for k in eachindex(reference.frequencies)) <= 1.0e-9
        @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                      maximum(abs(target_P[i, i, k]) for i in 1:n)
        for k in eachindex(reference.frequencies)) <= 1.0e-9
        @test (@inferred compute(reference, gamma)) isa Engine.LineParameters
        for (k, frequency) in enumerate(reference.frequencies)
            target_Z[:, :, k],
            target_P[:, :, k] = xue_entries(
                cables, reference.earth, im * (2π * frequency), Γ_k[k])
        end
        @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                      maximum(abs(target_Z[i, i, k]) for i in 1:n)
        for k in eachindex(reference.frequencies)) <= 1.0e-8
        @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                      maximum(abs(target_P[i, i, k]) for i in 1:n)
        for k in eachindex(reference.frequencies)) <= 1.0e-8
    end

    result = compute(Dict(REFERENCES)["two_bare_wires"],
        CoaxialFormulation(earth_impedance = :xue2018 => (Γ = 1e-3im,),
            earth_admittance = :xue2018 => (Γ = 1e-3im,)))
    @test result isa Engine.LineParameters
    @test_throws "treats no pair of a target conductor in the air and a source in the air" compute(
        Dict(REFERENCES)["overhead_bare_wires"], formulation)
    @test_throws "treats no pair of a target conductor in the air and a source in the earth" compute(
        Dict(REFERENCES)["mixed_bare_wires"], CoaxialFormulation(earth_impedance = (
            air = :carson1926, earth = :saad1996, mixed = :xue2018)))
    @test_logs (:warn,
        "the formula :xue2018 holds for mu_r_earth in 1.0 .. 1.0; " *
        "the computation has mu_r_earth in 2.0 .. 2.0") compute(
        LineParametersProblem(Dict(REFERENCES)["two_bare_wires"].system,
            homogeneous(electric = (; rho = 0.1, mu_r = 2.0));
            frequencies = Dict(REFERENCES)["two_bare_wires"].frequencies), formulation)
    @test_throws DomainError CoaxialFormulation(
        earth_impedance = :xue2018 => (integral = (rtol = -1.0,),))

    frequencies = [0.1, 10.0, 100.0]
    Z_delta = Array{ComplexF64, 3}[]
    P_delta = Array{ComplexF64, 3}[]
    for radius in (0.0425, 0.00425)
        copper = Material(:conductor;
            electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
        design = build(CableDesign, "bare_wire",
            Terminal(:core, Solid(:core_metal, Circular(radius), copper)))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
        reference = LineParametersProblem(system, homogeneous(electric = (; rho = 0.1)); frequencies)
        candidate = compute(reference, formulation; trace = true)
        baseline = compute(reference, CoaxialFormulation(); trace = true)
        push!(Z_delta, candidate.trace.Zg - baseline.trace.Zg)
        push!(P_delta, candidate.trace.Pg - baseline.trace.Pg)
    end
    @test all(50 <= maximum(abs, Z_delta[1][:, :, k]) /
                    maximum(abs, Z_delta[2][:, :, k]) <= 110
    for k in eachindex(frequencies))
    @test all(50 <= maximum(abs, P_delta[1][:, :, k]) /
                    maximum(abs, P_delta[2][:, :, k]) <= 110
    for k in eachindex(frequencies))

    reference = Dict(REFERENCES)["two_bare_wires"]
    (; cables) = coaxial_input(reference)
    state = Engine.init(reference, formulation,
        LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation)))
    (; buffers, media) = state
    s = complex(0.0, 2π * 50.0)
    Engine.stepfrequency!(state, 50.0, media)
    γ² = map(medium -> medium.γ², media)
    sample = (; f = 50.0, media, Γ = zero(s), κ = (sqrt(γ²[1]), sqrt(γ²[2])))
    formula = formulation.earth_impedance.earth
    formula(Val(:Z), 1, 1, buffers, cables, sample, s)
    formula(Val(:Z), 1, 2, buffers, cables, sample, s)
    @test only(map((f, b, c, m, z) -> @allocated(f(Val(:Z), 1, 1, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
    @test only(map(
        (f, b, c, m, z) -> @allocated(f(Val(:Z), 1, 2, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
    formula = formulation.earth_admittance.earth
    formula(Val(:P), 1, 1, buffers, cables, sample, s)
    formula(Val(:P), 1, 2, buffers, cables, sample, s)
    @test only(map((f, b, c, m, z) -> @allocated(f(Val(:P), 1, 1, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
    @test only(map(
        (f, b, c, m, z) -> @allocated(f(Val(:P), 1, 2, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
    Γ = 1.0e-3im
    sample = (; f = 50.0, media, Γ, κ = (sqrt(γ²[1] - Γ^2), sqrt(γ²[2] - Γ^2)))
    formula = formulation.earth_impedance.earth
    formula(Val(:Z), 1, 1, buffers, cables, sample, s)
    formula(Val(:Z), 1, 2, buffers, cables, sample, s)
    @test only(map((f, b, c, m, z) -> @allocated(f(Val(:Z), 1, 1, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
    @test only(map(
        (f, b, c, m, z) -> @allocated(f(Val(:Z), 1, 2, b, c, m, z)),
        (formula,), (buffers,), (cables,), (sample,), (s,))) == 0
end
