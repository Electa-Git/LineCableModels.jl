using Arblib: Arblib
using LinearAlgebra: norm
using LineCableModels.BaseGeometry: Arc, Curve, Segment, perimeter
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
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies)
        extended = LineParametersProblem(
            system,
            homogeneous(electric = (; rho = big(100.0))); frequencies)
        standard = compute(problem, CoaxialFormulation())
        result = compute(extended, CoaxialFormulation())
        for (a, b) in ((standard.Z, result.Z), (standard.Y, result.Y))
            @test b isa Array{Complex{BigFloat}, 3}
            @test all(norm(a[:, :, k] - b[:, :, k]) < 1.0e-13 * norm(b[:, :, k])
            for k in axes(b, 3))
        end
    end

    # The circuit is computed by a series and cascades. For a transposed line, that of each
    # sequence is given by hyperbolic functions.
    @testset "the circuits in BigFloat" begin
        (; system) = Dict(REFERENCES)["overhead_bare_wires"]
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = big(100.0))); frequencies = [
                50.0, 1.6e5])
        line = compute(problem, CoaxialFormulation(transposition = true))
        circuit = fortescue(ExactPi([Section(line, ℓ) for ℓ in (4.0e4, 6.0e4)]))
        @test circuit isa ExactPi{BigFloat}
        for (row, side) in ((1, 1), (2, -1))
            z = line.Z[1, 1, :] + side * line.Z[1, 2, :]
            y = line.Y[1, 1, :] + side * line.Y[1, 2, :]
            zc, x = sqrt.(z ./ y), sqrt.(z .* y) .* 100000
            for side in (:first, :last)
                @test circuit.Yseries[side][row, row, :] ≈ 1 ./ (zc .* sinh.(x)) rtol = 1.0e-65
                @test circuit.Yshunt[side][row, row, :] ≈ tanh.(x ./ 2) ./ zc rtol = 1.0e-65
            end
        end
    end

    # A cable with one number in BigFloat was refused where its parts touch. The tolerance of a
    # contact followed the number type, and was 1e-40 m for a wire. The Float64 numbers 1.5e-3 and
    # 4.5e-3 of a wire and its container are 1e-19 m off a ratio of three.
    @testset "a cable whose parts touch in Float64 builds in BigFloat" begin
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        copper(rho) = Material(:conductor; electric = (; rho, alpha = 0.00393))
        function impedances(cable, connection)
            system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
                connections = [connection], id = "cable", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0)); frequencies = [
                    50.0, 1.0e5])
            (; Z, Y) = compute(problem, CoaxialFormulation(earth_impedance = :saad1996))
            return Z, Y
        end
        function agree(cable, connection, rtol)
            standard = impedances(cable(1.7241e-8), connection)
            extended = impedances(cable(big(1.7241e-8)), connection)
            return all(b isa Array{Complex{BigFloat}, 3} && norm(a - b) <= rtol * norm(b)
            for (a, b) in zip(standard, extended))
        end
        insulated(core) = build(
            CableDesign, "cable", core, insulation(core, polymer; t = 5.0e-3))

        # Seven wires that touch each other and their container.
        function strand(rho; boundary = 4.5e-3, packing = Circular)
            return stranded(copper(rho); shape = Circular(1.5e-3), n = (1, 6),
                lay = LayRatio(12.0), boundary = Circular(boundary), packing)
        end
        @test agree(rho -> insulated(Terminal(:core, strand(rho))), [:core => 1], 1.0e-13)

        # Three cores that touch each other, in a pipe. The radius of the circle of their centers,
        # 56 mm / √3, is given with its Float64 digits.
        function phase(name, rho)
            conductor = Terminal(name, core(copper(rho); r = 19.5e-3))
            return Group(conductor, insulation(conductor, polymer; t = 8.5e-3))
        end
        function pipe(rho)
            bundle = duct(polymer; shape = Circular(62.0e-3),
                components = cores([phase(name, rho) for name in (:a, :b, :c)];
                    r = 32.331615074619044e-3))
            return build(CableDesign, "pipe", bundle,
                Terminal(:pipe, sheath(bundle, copper(1.7241e-8); t = 3.0e-3)))
        end
        @test agree(pipe, [:a => 1, :b => 2, :c => 3, :pipe => 0], 1.0e-13)

        # A sheath given by its radii, whose bore is the outer radius of the insulation in decimals.
        function radii(rho)
            conductor = Terminal(:core, core(copper(rho); r = 5.6e-3))
            return build(CableDesign, "radii", conductor,
                insulation(conductor, polymer; t = 5.5e-3),
                Terminal(:sheath,
                    Solid(:sheath, Tubular(11.1e-3, 11.3e-3), copper(1.7241e-8))))
        end
        @test agree(radii, [:core => 1, :sheath => 0], 1.0e-13)

        # Seven wires pressed into a circle.
        pressed(rho) = strand(rho; boundary = 4.2e-3, packing = PowerDiagram())
        @test agree(rho -> insulated(Terminal(:core, pressed(rho))), [:core => 1], 1.0e-13)

        # A bar with rounded ends and two layers, its coordinates in twelve decimals of a metre. Its
        # curves meet within 4e-13 m. The bar was accepted, and its insulation was refused in
        # both number types.
        function bar(rho)
            decimals(x) = round(x; digits = 12)
            x, y = decimals.((6.0e-3 * cos(0.3), 6.0e-3 * sin(0.3)))
            right = Arc(Placement(x, y, 0.3 - π / 2), 3.0e-3, π)
            left = Arc(Placement(-x, -y, 0.3 + π / 2), 3.0e-3, π)
            ends = [complex(decimals.(reim(z))...)
                    for z in (right(1), left(0), left(1), right(0))]
            outline = LineCableModels.ArcPolygon(Curve{Float64}[
            right, Segment(ends[1], ends[2]), left, Segment(ends[3], ends[4])])
            conductor = Terminal(:core, core(copper(rho), outline))
            inner = insulation(conductor, polymer; t = 2.0e-3)
            return build(
                CableDesign, "bar", conductor, inner, jacket(inner, polymer; t = 1.0e-3))
        end
        @test agree(bar, [:core => 1], 1.0e-13)
    end

    # The arc length of an ellipse was integrated with Float64 nodes, and did not end.
    @testset "the perimeter of an ellipse in BigFloat" begin
        a, b = big"8.0e-3", big"5.0e-3"
        # The series of the perimeter in h = ((a - b) / (a + b))².
        h = ((a - b) / (a + b))^2
        series, c = big(1.0), big(1.0)
        for n in 1:60
            c *= (3 // 2 - n) / big(n)
            series += c^2 * h^n
        end
        @test perimeter(LineCableModels.Elliptic(a, b)) ≈ big(π) * (a + b) * series rtol = eps(BigFloat)^(3 /
                                                                                                          4)
    end

    # Julia rounds 2π, sqrt(3) and 2 / 3 to Float64 before they meet a BigFloat. The results
    # then had 16 digits.
    @testset "the constants have the precision of the problem" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        f, ω, rtol = 50, 100big(π), 64eps(BigFloat)
        core = Terminal(:core, Solid(:core_metal, Circular(big"10.0e-3"), copper))
        polymer = insulation(
            core, Material(:insulator; electric = (; rho = Inf, eps_r = 2.3));
            t = big"5.0e-3", tag = :main)
        screen = Terminal(:screen, sheath(polymer, copper; t = big"1.0e-3", tag = :tube))
        cable = build(CableDesign, "cable", core, polymer, screen)
        system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 0]], id = "cable", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies = [f])
        C = 2big(π) * LineCableModels.ε₀ * big(2.3) / log(big"1.5")
        @test only(compute(problem, CoaxialFormulation()).Y) ≈ im * ω * C rtol = rtol

        # Two wires 1 m apart and 1 m above the ground, with the complex depth of Gary.
        wire = build(CableDesign, "wire", core)
        system = build(
            CableSystem, [wire, wire], [Placement(0.0, 1.0), Placement(1.0, 1.0)];
            connections = [[:core => 1], [:core => 2]], id = "wires", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies = [f])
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
                system, homogeneous(electric = (; rho = 100.0)); frequencies = [f])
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
