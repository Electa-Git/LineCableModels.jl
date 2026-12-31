using QuadGK: quadgk
using SpecialFunctions: besselk

function papadopoulos_axis(integrand, H, κ₁², κ₂², c)
    b = [v for q in (abs(sqrt(κ₁²)), abs(sqrt(κ₂²)), abs(c), 1 / H)
         for v in (q / 4, q, 4q) if !iszero(q)]
    return first(quadgk(integrand, sort(unique([0.0, b..., Inf]))...;
        rtol = 1.0e-13, atol = 0.0, maxevals = 10^8, order = 11))
end

function papadopoulos_entries(cables, earth, s)
    μ₀ = 4π * 1e-7
    ε₀ = 8.8541878128e-12
    air, layer = map(l -> l.electric, earth.layers)
    μ₂ = μ₀ * layer.μᵣ
    ŷ₁ = s * ε₀ * air.εᵣ
    ŷ₂ = 1 / layer.ρ + s * ε₀ * layer.εᵣ
    γ₁² = s * μ₀ * ŷ₁
    γ₂² = s * μ₂ * ŷ₂
    kx² = -s^2 * μ₂ * ε₀ * layer.εᵣ
    κ₁² = -s^2 * μ₀ * ε₀ * (layer.μᵣ * layer.εᵣ - air.εᵣ)
    κ₂² = γ₂² + kx²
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
        Zg[i, j] = s * μ₂ / (2π) * (Λ +
                    2 * papadopoulos_axis(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                Δ = a₂ * μ₀ + a₁ * μ₂
                F = μ₀ * exp(-a₂ * H) / Δ
                F * cos(y * λ)
            end, H, κ₁², κ₂², c))
        Pg[i, j] = s / (2π * ŷ₂) * (Λ +
                    2 * papadopoulos_axis(
            λ -> begin
                a₁ = sqrt(λ^2 + κ₁²)
                a₂ = sqrt(λ^2 + κ₂²)
                Δ = a₂ * μ₀ + a₁ * μ₂
                F = μ₀ * exp(-a₂ * H) / Δ
                G = μ₀ * μ₂ * a₂ * (γ₂² - γ₁²) * exp(-a₂ * H) /
                    (Δ * (a₂ * γ₁² * μ₂ + a₁ * γ₂² * μ₀))
                (F + G) * cos(y * λ)
            end, H, κ₁², κ₂², c))
    end
    return (Zg, Pg)
end

@testset "Engine papadopoulos2010 earth" begin
    Engine = LineCableModels.Engine
    formulation = CoaxialFormulation(earth_impedance = :papadopoulos2010,
        earth_admittance = :papadopoulos2010)
    for case in ("two_bare_wires", "two_insulated_wires",
        "coaxial_circular_strands", "coaxial_rectangular_strands")
        @testset "$case" begin
            reference = Dict(REFERENCES)[case]
            (; cables) = coaxial_input(reference)
            n = length(cables)
            target_Z = zeros(ComplexF64, n, n, length(reference.frequencies))
            target_P = zeros(ComplexF64, n, n, length(reference.frequencies))
            for line in eachline(joinpath(
                @__DIR__, "..", "references", case, "papadopoulos2010.csv"))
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
                target_P[:, :, k] = papadopoulos_entries(
                    cables, reference.earth, im * (2π * frequency))
            end
            @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                          maximum(abs(target_Z[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-8
            @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                          maximum(abs(target_P[i, i, k]) for i in 1:n)
            for k in eachindex(reference.frequencies)) <= 1.0e-8
        end
    end

    for (earth, frequencies) in (
        (homogeneous(electric = (; rho = 100.0, eps_r = 10.0)),
            Dict(REFERENCES)["two_bare_wires"].frequencies),
        (homogeneous(electric = (; rho = 100.0, eps_r = 10.0, mu_r = 2.0)),
            [50.0, 1.0e4, 1.0e6]))
        reference = LineParametersProblem(Dict(REFERENCES)["two_bare_wires"].system,
            earth; frequencies)
        (; cables) = coaxial_input(reference)
        n = length(cables)
        target_Z = zeros(ComplexF64, n, n, length(frequencies))
        target_P = zeros(ComplexF64, n, n, length(frequencies))
        result = compute(reference, formulation; trace = true)
        for (k, frequency) in enumerate(frequencies)
            target_Z[:, :, k],
            target_P[:, :, k] = papadopoulos_entries(
                cables, earth, im * (2π * frequency))
        end
        @test maximum(maximum(abs, result.trace.Zg[:, :, k] - target_Z[:, :, k]) /
                      maximum(abs(target_Z[i, i, k]) for i in 1:n)
        for k in eachindex(frequencies)) <= 1.0e-8
        @test maximum(maximum(abs, result.trace.Pg[:, :, k] - target_P[:, :, k]) /
                      maximum(abs(target_P[i, i, k]) for i in 1:n)
        for k in eachindex(frequencies)) <= 1.0e-8
    end

    @test_throws "treats no pair of a target conductor in the air and a source in the air" compute(
        Dict(REFERENCES)["overhead_bare_wires"], formulation)
    @test_throws "treats no pair of a target conductor in the air and a source in the earth" compute(
        Dict(REFERENCES)["mixed_bare_wires"], CoaxialFormulation(earth_impedance = (
            air = :carson1926, earth = :saad1996, mixed = :papadopoulos2010)))
    # The formula does not read the longitudinal wavenumber and has no option `Γ`.
    @test_throws "unknown options (:Γ,)" CoaxialFormulation(
        earth_impedance = :papadopoulos2010 => (Γ = 1e-3im,),
        earth_admittance = :papadopoulos2010 => (Γ = 1e-3im,))
    @test_throws DomainError CoaxialFormulation(
        earth_impedance = :papadopoulos2010 => (integral = (rtol = -1.0,),))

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
end
