using LinearAlgebra: diag
using SpecialFunctions: besseli, besselk

# The targets are the earth-return impedances and potential coefficients of the martins2026
# formula of commit 989af96c of this repository. They come from its state of the cables and its
# pair terms. It ran with Γ = 0 at 0.1 Hz, 1 kHz and 10 MHz. The earth-return terms read only
# the centers and the outer radii of the cables. A wire of the outer radius of a reference cable
# stands for that cable.
#
# `solve!` writes the option Γ of each frequency into the cell `Γx`, and the transverse
# wavenumbers into `earth.κ`. Here the test writes them.
#
# The voltage terms of a target conductor in the air come from the formula that refers every
# voltage to infinite depth. Two of them, of the buried source at 1 kHz and 10 MHz, come
# from the Sommerfeld integral on the path that its coefficients lay. They differ from the
# earlier targets by 2.5e-12 and 5.5e-11.
@testset "Engine martins2026 earth return" begin
    Engine = LineCableModels.Engine
    EarthReturn = Engine.EarthReturn
    formula = EarthReturn.Formula(Val(:martins2026))
    law = LineCableModels.Engine.EarthProperties.Formula(Val(:constant))
    reductions = LineCableModels.FormulationOptions(CoaxialFormulation)
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    # Each case gives the outer radius of each cable in m, the placements and the earth. A row
    # gives the frequency index, the target conductor, the source, Zg in Ω/m and Pg in m/F.
    cases = [
        (name = "two buried bare wires", radii = [0.0425, 0.0425],
            placements = [Placement(0.0, -1.0), Placement(1.0, -1.0)],
            earth = homogeneous(rho = 0.1),
            targets = [
                (1, 1, 1, complex(9.902483492522495e-8, 1.2121689433473995e-6),
                    complex(0.015707450050231154, 0.14446167928422662)),
                (1, 1, 2, complex(9.902367518933091e-8, 8.152914901725596e-7),
                    complex(0.01570719977420252, 0.11176348050276333)),
                (1, 2, 1, complex(9.902367518933091e-8, 8.152914901725596e-7),
                    complex(0.01570719977420252, 0.11176348050276333)),
                (1, 2, 2, complex(9.902483492522495e-8, 1.2121689433473995e-6),
                    complex(0.015707450050231154, 0.14446167928422662)),
                (2, 1, 1, complex(0.0011558607516583858, 0.00605130645920684),
                    complex(143.3699353645225, 529.5639819678003)),
                (2, 1, 2, complex(0.0011020546722511852, 0.0020961818335966057),
                    complex(136.44825405623723, 205.48511340102854)),
                (2, 2, 1, complex(0.0011020546722511852, 0.0020961818335966057),
                    complex(136.44825405623723, 205.48511340102854)),
                (2, 2, 2, complex(0.0011558607516583858, 0.00605130645920684),
                    complex(143.3699353645225, 529.5639819678003)),
                (3, 1, 1, complex(4.544844426202893, 6.668315490675154),
                    complex(361696.7481463518, 530627.5641232601)),
                (3, 1, 2, complex(3.049234249244466e-9, 1.3142318645708507e-8),
                    complex(0.00024270853323619276, 0.0010458189856197416)),
                (3, 2, 1, complex(3.049234249244466e-9, 1.3142318645708507e-8),
                    complex(0.00024270853323619276, 0.0010458189856197416)),
                (3, 2, 2, complex(4.544844426202893, 6.668315490675154),
                    complex(361696.7481463518, 530627.5641232601))]),
        (name = "two buried insulated wires", radii = [0.0435, 0.0435],
            placements = [Placement(0.0, -1.0), Placement(1.0, -1.0)],
            earth = homogeneous(rho = 0.1),
            targets = [
                (1, 1, 1, complex(9.9024829222127e-8, 1.2092464009386368e-6),
                    complex(0.015707449332148307, 0.14422911081841014)),
                (1, 1, 2, complex(9.9023669908643e-8, 8.15291491256627e-7),
                    complex(0.015707199091115405, 0.11176348065858914)),
                (1, 2, 1, complex(9.9023669908643e-8, 8.15291491256627e-7),
                    complex(0.015707199091115405, 0.11176348065858914)),
                (1, 2, 2, complex(9.9024829222127e-8, 1.2092464009386368e-6),
                    complex(0.015707449332148307, 0.14422911081841014)),
                (2, 1, 1, complex(0.001155757316005622, 0.0060221312082045465),
                    complex(143.36092613312238, 527.2437558215356)),
                (2, 1, 2, complex(0.0011019931786662193, 0.002096230872325399),
                    complex(136.44269738806918, 205.49044839616772)),
                (2, 2, 1, complex(0.0011019931786662193, 0.002096230872325399),
                    complex(136.44269738806918, 205.49044839616772)),
                (2, 2, 2, complex(0.001155757316005622, 0.0060221312082045465),
                    complex(143.36092613312238, 527.2437558215356)),
                (3, 1, 1, complex(4.482104201832694, 6.537066704974803),
                    complex(356703.4586915006, 520183.3954029397)),
                (3, 1, 2, complex(2.6421848569228395e-9, 1.3569613838262613e-8),
                    complex(0.00021031846357623935, 0.0010798238585880433)),
                (3, 2, 1, complex(2.6421848569228395e-9, 1.3569613838262613e-8),
                    complex(0.00021031846357623935, 0.0010798238585880433)),
                (3, 2, 2, complex(4.482104201832694, 6.537066704974803),
                    complex(356703.4586915006, 520183.3954029397))]),
        (name = "a buried coaxial cable", radii = [0.0325],
            placements = [Placement(0.0, -1.0)],
            earth = homogeneous(rho = 100, eps_r = 10),
            targets = [
                (1, 1, 1, complex(9.87065668768951e-8, 1.6802290247203666e-6),
                    complex(15.707963959526298, 216.22180652843457)),
                (2, 1, 1, complex(0.0009972186832414378, 0.011004874776329472),
                    complex(157124.35220491793, 1.2411797621293827e6)),
                (3, 1, 1, complex(14.494553142653817, 44.495210201831156),
                    complex(2.392128627368856e9, 2.0597539685276818e9))]),
        (name = "an overhead and a buried bare wire", radii = [0.0425, 0.0425],
            placements = [Placement(0.0, 10.0), Placement(1.0, -1.0)],
            earth = homogeneous(rho = 0.1),
            targets = [
                (1, 1, 1, complex(9.557819741603223e-8, 1.2157922654135523e-6),
                    complex(1.106184904494483e11, 0.05421527595260301)),
                (1, 1, 2, complex(9.724612795792303e-8, 5.152691063542944e-7),
                    complex(0.02110362777842043, 0.06570383194694852)),
                (1, 2, 1, complex(9.724612795792303e-8, 5.152691063542944e-7),
                    complex(0.015328827311826911, 0.07216474182291432)),
                (1, 2, 2, complex(9.902487208722528e-8, 1.2121689341849877e-6),
                    complex(0.015707455132566155, 0.14446167792954243)),
                (2, 1, 1, complex(0.00024718250691909755, 0.008040593031545576),
                    complex(1.1061850013837654e11, -5083.894463013146)),
                (2, 1, 2, complex(0.0004012954220354016, 0.00039217754262097925),
                    complex(1870.7020745895254, -3871.406823440388)),
                (2, 2, 1, complex(0.0004012954220354016, 0.0003921775426209792),
                    complex(42.468854819327596, 34.16368782135864)),
                (2, 2, 2, complex(0.0011560410632760862, 0.006051044237155238),
                    complex(143.3858328907099, 529.5348976634508)),
                (3, 1, 1, complex(27.07868650737109, 58.93192730832597),
                    complex(8.433417931026102e10, -3.855715882373837e10)),
                (3, 1, 2, complex(2.2980295757713057e-10, -4.913284662588591e-10),
                    complex(-1.8279159625026582, -0.7015175118510532)),
                (3, 2, 1, complex(2.2980295757713032e-10, -4.913284662588586e-10),
                    complex(1.822104161182372e-5, -3.91910743991694e-5)),
                (3, 2, 2, complex(4.544844426202893, 6.668315490675154),
                    complex(361696.7481463518, 530627.5641232601))])
    ]
    @testset "the earth-return matrices of $(case.name)" for case in cases
        designs = [build(CableDesign, "wire",
                       Terminal(:core, Region(:core_metal, Circular(r), copper)))
                   for r in case.radii]
        system = build(CableSystem, designs, case.placements;
            connections = [[:core => i] for i in eachindex(designs)], id = "martins2026",
            line_length = 1.0)
        problem = LineParametersProblem(system, case.earth; frequencies = [
            0.1, 1.0e3, 1.0e7])
        @test Engine.validate(problem, formula) === problem
        input = Engine.CoaxialInput(problem, reductions)
        buffers = Engine.initialize_buffers(formula, input,
            (Γx = Ref(zero(ComplexF64)),
                earth = (ŷ = zeros(ComplexF64, 2), ẑ = zeros(ComplexF64, 2),
                    κ = zeros(ComplexF64, 2))))
        Zg = zeros(ComplexF64, length(case.radii), length(case.radii))
        Pg = zeros(ComplexF64, length(case.radii), length(case.radii))
        for (k, f) in enumerate(problem.frequencies)
            media = map(layer -> law(layer, f), problem.earth.layers)
            buffers.earth.ŷ .= map(
                medium -> Engine.admittivity(medium, im * (2 * π * f)), media)
            buffers.earth.ẑ .= map(
                medium -> im * (2 * π * f) * (Engine.μ₀ * medium.mu_r), media)
            buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- buffers.Γx[]^2)
            Engine.to_buffer!(formula, buffers, input, media, im * (2 * π * f))
            Engine.impedance!(
                CoaxialFormulation(), Zg, buffers, input, media, im * (2 * π * f))
            Engine.potential!(
                CoaxialFormulation(), Pg, buffers, input, media, im * (2 * π * f))
            for (index, i, j, z, p) in case.targets
                index == k || continue
                @test isapprox(Zg[i, j], z; rtol = 1e-12)
                @test isapprox(Pg[i, j], p; rtol = 1e-12)
            end
        end
    end

    @testset "the direct and image mean returns a complex value" begin
        κ = complex(0.3, 0.4)
        r, h, D, D′ = 0.0425, 1.0, 1.0, 2.0
        @test @inferred(Engine.Λ(formula, zero(κ), r, zero(r), 2h)) ==
              complex(log(2h / r))
        @test @inferred(Engine.Λ(formula, zero(κ), r, D, D′)) ==
              complex(log(D′ / D))
        @test @inferred(Engine.Λ(formula, κ, r, zero(r), 2h)) ≈
              besselk(0, κ * r) - besseli(0, κ * r) * besselk(0, 2κ * h)
        @test @inferred(Engine.Λ(formula, κ, r, D, D′)) ≈
              besseli(0, κ * r) * (besselk(0, κ * D) - besselk(0, κ * D′))
    end

    # The earth-return matrices of the references at their 101 frequencies, against the stage
    # targets. The coaxial references share the cable, the earth and these matrices.
    frequencies = 10.0 .^ range(-1, 7; length = 101)
    zero_gamma = zeros(ComplexF64, length(frequencies))
    stages = [
        ("two_bare_wires", "stages.csv", 0.0425,
            [Placement(0.0, -1.0), Placement(1.0, -1.0)], homogeneous(rho = 0.1), zero_gamma),
        ("two_insulated_wires", "stages.csv", 0.0435,
            [Placement(0.0, -1.0), Placement(1.0, -1.0)], homogeneous(rho = 0.1), zero_gamma),
        ("coaxial_circular_strands", "stages.csv", 0.0325, [Placement(0.0, -1.0)],
            homogeneous(rho = 100, eps_r = 10), zero_gamma),
        ("overhead_bare_wires", "stages.csv", 0.0425,
            [Placement(0.0, 1.0), Placement(1.0, 1.0)], homogeneous(rho = 0.1), zero_gamma),
        ("mixed_bare_wires", "stages.csv", 0.0425,
            [Placement(0.0, 1.0), Placement(1.0, -1.0)], homogeneous(rho = 0.1), zero_gamma),
        ("two_insulated_wires", "stages-gamma.csv", 0.0435,
            [Placement(0.0, -1.0), Placement(1.0, -1.0)], homogeneous(rho = 0.1),
            [im * 1.01 * 2π * f / 299792458 for f in frequencies])]
    @testset "the earth-return matrices of $case, $file" for (
        case, file, radius, placements, earth, gamma) in stages

        designs = [build(CableDesign, "wire",
                       Terminal(:core, Region(:core_metal, Circular(radius), copper)))
                   for _ in placements]
        system = build(CableSystem, designs, placements;
            connections = [[:core => i] for i in eachindex(designs)], id = case,
            line_length = 1.0)
        problem = LineParametersProblem(system, earth; frequencies)
        input = Engine.CoaxialInput(problem, reductions)
        buffers = Engine.initialize_buffers(formula, input,
            (Γx = Ref(zero(ComplexF64)),
                earth = (ŷ = zeros(ComplexF64, 2), ẑ = zeros(ComplexF64, 2),
                    κ = zeros(ComplexF64, 2))))
        c = length(placements)
        targets = Dict(matrix => zeros(ComplexF64, c, c, length(frequencies))
        for matrix in ("Zg", "Pg"))
        for line in eachline(joinpath(@__DIR__, "..", "references", case, file))
            fields = split(line, ',')
            startswith(line, "analytical") && haskey(targets, fields[3]) || continue
            k = searchsortedfirst(frequencies, parse(Float64, fields[2]))
            targets[fields[3]][parse(Int, fields[4]), parse(
                Int, fields[5]), k] = complex(
                parse(Float64, fields[6]), parse(Float64, fields[7]))
        end
        Zg = zeros(ComplexF64, c, c)
        Pg = zeros(ComplexF64, c, c)
        for (k, f) in enumerate(frequencies)
            media = map(layer -> law(layer, f), problem.earth.layers)
            buffers.Γx[] = gamma[k]
            buffers.earth.ŷ .= map(
                medium -> Engine.admittivity(medium, im * (2 * π * f)), media)
            buffers.earth.ẑ .= map(
                medium -> im * (2 * π * f) * (Engine.μ₀ * medium.mu_r), media)
            buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- buffers.Γx[]^2)
            Engine.to_buffer!(formula, buffers, input, media, im * (2 * π * f))
            Engine.impedance!(
                CoaxialFormulation(), Zg, buffers, input, media, im * (2 * π * f))
            Engine.potential!(
                CoaxialFormulation(), Pg, buffers, input, media, im * (2 * π * f))
            for (matrix, target) in
                ((Zg, targets["Zg"][:, :, k]), (Pg, targets["Pg"][:, :, k]))
                @test maximum(abs, matrix - target) <= 1e-9 * maximum(abs, diag(target))
            end
        end
    end

    @test isapprox(EarthReturn.i0m1(complex(0.6, 0.8)), besseli(0, complex(0.6, 0.8)) - 1;
        rtol = 1e-14)
    @test isapprox(EarthReturn.i0m1(1.0e-3), 1.0e-6 / 4 + 1.0e-12 / 64 + 1.0e-18 / 2304;
        rtol = 1e-15)

    # A cable that touches the interface leaves its circumference in two media.
    wire = build(CableDesign, "wire",
        Terminal(:core, Region(:core_metal, Circular(0.0425), copper)))
    touching = LineParametersProblem(
        build(CableSystem, [wire], [Placement(0.0, -0.0425)]; connections = [[:core => 1]],
            id = "touching", line_length = 1.0),
        homogeneous(rho = 0.1); frequencies = [1.0e3])
    @test_throws DomainError Engine.validate(touching, formula)
    @test_logs (@test_throws "needs the cable 1 of touching in one medium" compute(
        touching,
        CoaxialFormulation(earth_impedance = :martins2026 => (Γ = 1e-3im,),
            earth_admittance = :ideal)))
    buried = LineParametersProblem(
        build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(0.085, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "pair", line_length = 1.0),
        homogeneous(rho = 0.1); frequencies = [1.0e3, 1.0e4, 1.0e5])
    # The formula computes cables in contact, with no guard between them. After the first call,
    # the preparation does not allocate: its LU decomposition writes into the block's pivots.
    contact = LineCableModels.Engine.EarthReturn.Formula(Val(:martins2026))
    input = LineCableModels.Engine.CoaxialInput(buried, reductions)
    buffers = LineCableModels.initialize_buffers(contact, input,
        (Γx = Ref(zero(ComplexF64)),
            earth = (ŷ = zeros(ComplexF64, 2), ẑ = zeros(ComplexF64, 2),
                κ = zeros(ComplexF64, 2))))
    media = map(layer -> law(layer, 1.0e3), buried.earth.layers)
    s = im * (2 * π * 1.0e3)
    buffers.earth.ŷ .= map(medium -> Engine.admittivity(medium, s), media)
    buffers.earth.ẑ .= map(medium -> s * (Engine.μ₀ * medium.mu_r), media)
    buffers.earth.κ .= sqrt.(buffers.earth.ẑ .* buffers.earth.ŷ .- buffers.Γx[]^2)
    LineCableModels.to_buffer!(contact, buffers, input, media, s)
    @test all(isfinite, buffers.martins2026.Zg) && all(isfinite, buffers.martins2026.Pg)
    # The arguments pass through an anonymous function, where their types are concrete.
    @test only(map(
        (f, b, c, m, z) -> @allocated(LineCableModels.to_buffer!(f, b, c, m, z)),
        (contact,), (buffers,), (input,), (media,), (s,))) == 0
end
