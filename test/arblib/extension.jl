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
end
