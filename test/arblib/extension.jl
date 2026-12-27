using Arblib: Arblib
using LinearAlgebra: norm
using SpecialFunctions: besselix, besselkx, besseljx, besselk

@testset "Arblib extension" begin
    # The power series of K in Arb cancels most at a modulus of about 100, the argument of a
    # screen at 100 kHz. With 64 bits of margin the point 95 + 95im had no correct digit.
    points = (0.7 + 0.4im, 0.3 - 1.1im, 2.5 + 2.5im, 95.0 + 95.0im, 300.0 + 300.0im)
    @testset "the Bessel functions of BigFloat at $z" for z in points
        for f in (besselix, besselkx, besseljx, besselk), ν in (0, 1)

            @test ComplexF64(f(ν, big(z))) ≈ f(ν, z) rtol = 1.0e-13
        end
        # The Wronskian of I and K, and the relations of J to I and of K to its scaled
        # function, hold in each precision.
        for bits in (128, 512)
            setprecision(BigFloat, bits) do
                w = big(z)
                rtol = 64eps(BigFloat)
                @test besselix(0, w) * besselkx(1, w) + besselix(1, w) * besselkx(0, w) ≈
                      exp(w - abs(real(w))) / w rtol = rtol
                @test besseljx(0, w) ≈ besselix(0, im * w) rtol = rtol
                @test besseljx(1, w) ≈ -im * besselix(1, im * w) rtol = rtol
                @test all(isapprox(besselk(ν, w), besselkx(ν, w) * exp(-w); rtol)
                for ν in (0, 1))
            end
        end
    end

    # The earth resistivity alone is a BigFloat, and the problem takes its type. The screen of
    # the coaxial cable and the overhead wires use all four functions.
    @testset "the line parameters of $case in BigFloat" for case in (
        "coaxial_circular_strands", "overhead_bare_wires")
        (; system) = Dict(REFERENCES)[case]
        frequencies = [50.0, 1.6e5]
        problem = LineParametersProblem(system, homogeneous(rho = 100.0); frequencies)
        extended = LineParametersProblem(system, homogeneous(rho = big(100.0)); frequencies)
        standard = compute(problem, CoaxialFormulation())
        result = compute(extended, CoaxialFormulation())
        for (a, b) in ((standard.Z, result.Z), (standard.Y, result.Y))
            @test b isa Array{Complex{BigFloat}, 3}
            @test all(norm(a[:, :, k] - b[:, :, k]) < 1.0e-13 * norm(b[:, :, k])
            for k in axes(b, 3))
        end
    end

    # Julia rounds 2π, sqrt(3) and 2 / 3 to Float64 before they meet a BigFloat. The results
    # then had 16 digits.
    @testset "the constants have the precision of the problem" begin
        copper = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
        f, ω, rtol = 50, 100big(π), 64eps(BigFloat)
        core = Terminal(:core, Solid(:core_metal, Circular(big"10.0e-3"), copper))
        polymer = insulation(core, Material(:insulator, Inf, 2.3); t = big"5.0e-3", tag = :main)
        screen = Terminal(:screen, sheath(polymer, copper; t = big"1.0e-3", tag = :tube))
        cable = build(CableDesign, "cable", core, polymer, screen)
        system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 0]], id = "cable", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0); frequencies = [f])
        C = 2big(π) * LineCableModels.ε₀ * big(2.3) / log(big"1.5")
        @test only(compute(problem, CoaxialFormulation()).Y) ≈ im * ω * C rtol = rtol

        # Two wires 1 m apart and 1 m above the ground, with the complex depth of Gary.
        wire = build(CableDesign, "wire", core)
        system = build(
            CableSystem, [wire, wire], [Placement(0.0, 1.0), Placement(1.0, 1.0)];
            connections = [[:core => 1], [:core => 2]], id = "wires", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0); frequencies = [f])
        Z = compute(problem, CoaxialFormulation(earth_impedance = :gary1976)).Z
        p = sqrt(100 / (im * ω * LineCableModels.μ₀))
        @test Z[1, 2, 1] ≈
              im * ω * LineCableModels.μ₀ / 2big(π) * log(sqrt(1 + (2 + 2p)^2)) rtol = rtol

        # The same wires in the earth by Wedepohl, and one above and one below by Lucca.
        for (id, y₁, y₂) in ((:wedepohl1973, -1.0, -1.0), (:lucca1994, 1.0, -1.0))
            system = build(
                CableSystem, [wire, wire], [Placement(0.0, y₁), Placement(1.0, y₂)];
                connections = [[:core => 1], [:core => 2]], id = "wires", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(rho = 100.0); frequencies = [f])
            formula = id == :lucca1994 ? (@mixed :lucca1994) : id
            Z = compute(problem, CoaxialFormulation(earth_impedance = formula)).Z
            H = 2 + 2p
            term = id == :lucca1994 ?
                   log(sqrt(H^2 + 1) / sqrt(big(5))) -
                   2 * (p / (H^2 + 1))^3 * H * (H^2 - 3) / 3 :
                   -log(exp(big(MathConstants.γ)) / 2p) + 1 // 2 - 4 / 3p
            @test Z[1, 2, 1] ≈ im * ω * LineCableModels.μ₀ / 2big(π) * term rtol = rtol
        end

        # The sides of a trefoil, the angles of three cores, and the mean distance of a square.
        a, b, c = trefoil(wire; spacing = big"0.1")
        @test all(≈(big"0.1"; rtol), (hypot(p.x - q.x, p.y - q.y)
        for (p, q) in ((a, b), (b, c), (c, a))))
        a, b, c = (core.part.shape.at for core in cores((core, core, core); r = big"0.1"))
        @test hypot(b.x - c.x, b.y - c.y) ≈ big"0.1" * sqrt(big(3)) rtol = rtol
        square = LineCableModels.Rectangular(big"0.1", big"0.1", Placement(big(0.0), big(0.0)))
        @test LineCableModels.BaseGeometry.gmd(square, square) ≈
              big"0.1" * exp((log(big(2)) + big(π)) / 3 - 25 // 12) rtol = rtol
    end
end
