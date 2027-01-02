using LineCableModels.BaseGeometry: Contour, Segment, Arc, EllipticArc, gmd,
                                    LogEnergyIntegral
using LineCableModels.Commons: defaults, integrate, initialize_buffers

@testset "Contour geometric mean distance" begin
    # On Julia 1.12.7, x86_64 Linux, the gaps were 1.8e-15 and 5.3e-15.
    bar = Contour(Rectangular(10e-3, 5e-3))
    strip = Contour(Rectangular(10e-3, 0.5e-3, Placement(0, 2.75e-3)))
    # Maxwell, Treatise II, §692 (6), and Rosa (1907), Eq. (8), respectively.
    @test abs(log(gmd(bar, bar)) - (-5.697596499345662)) <= 1e-12
    @test abs(log(gmd(bar, strip)) - (-5.481795822821743)) <= 1e-12

    # The armored bipole's sectors 2 and 7 share an edge across the angular origin.
    # Adaptive quadrature of order 15 at a tolerance of 1e-12 gives the logarithm below.
    # On Julia 1.12.7, x86_64 Linux, gmd differs from it by 3.6e-15.
    A = Contour(LineCableModels.SectorShaped(0.00183, 0.0048417248992482015,
        1.0471975511965974, 0, 0, Placement(0, 0, 0)))
    B = Contour(LineCableModels.SectorShaped(0.00183, 0.0048417248992482015,
        1.0471975511965974, 0, 0, Placement(0, 0, 5.235987755982988)))
    @test abs(log(gmd(A, B)) - (-5.690895480626689)) <= 1e-12

    @testset "the moment series of two regions apart agrees with their double contour" begin
        # Both forced, at separations where gmd takes the series. On Julia 1.12.7, x86_64
        # Linux, the gaps were 4.9e-14 at most.
        section = defaults(LogEnergyIntegral)
        sector(x) = LineCableModels.SectorShaped(
            0.00183, 0.0048417, π / 3, 0, 0, Placement(x, 0))
        for (A, B) in
            ((Rectangular(10e-3, 2e-3), x -> Rectangular(10e-3, 2e-3, Placement(x, 0))),
                (sector(0), sector)),
            x in (16e-3, 20e-3, 30e-3)

            C, D = Contour(A), Contour(B(x))
            buffers = (initialize_buffers(LogEnergyIntegral, C, section),
                initialize_buffers(LogEnergyIntegral, D, section))
            I = LogEnergyIntegral(C, D)
            @test abs(integrate(I, Val(:series), section, buffers) -
                      integrate(I, Val(:gauss), section, buffers)) <= 2e-13
        end
    end

    @testset "curve derivatives" begin
        for curve in (Segment(complex(1e-3, -2e-3), complex(4e-3, 5e-3)),
            Arc(Placement(2e-3, -1e-3, 0.4), 3e-3, 1.7),
            EllipticArc(Placement(2e-3, -1e-3, 0.4), 3e-3, 2e-3, 0.2, 1.7, 0.3e-3))
            t, h = 0.37, 1e-4
            coarse = (curve(t + h) - curve(t - h)) / (2h)
            fine = (curve(t + h / 2) - curve(t - h / 2)) / h
            exact = LineCableModels.BaseGeometry.derivative(curve, t)
            # The central difference's O(h²) estimate and Float64 rounding of its points.
            bound = abs(fine - coarse) / 3 + 8eps(Float64) * abs(curve(t)) / h
            @test abs(exact - fine) <= bound
        end
    end
end
