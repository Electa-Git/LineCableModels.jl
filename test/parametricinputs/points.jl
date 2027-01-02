struct Unknown <: LineCableModels.ParametricInputs.AbstractStudy end

@testset "Points of a study" begin
    (; Bounded, Grid, Gridspace, deviation, point,
        points) = LineCableModels.ParametricInputs

    @testset "limits of a quantity" begin
        t = Bounded(16.0e-3, percent(-5, 10))
        @test (t.lower, t.nominal, t.upper) == (16.0e-3 * 0.95, 16.0e-3, 16.0e-3 * 1.1)
        # A percentage is of the magnitude, so the lower limit of a depth is the deeper one.
        y = Bounded(-1.0, percent(-5, 10))
        @test y.lower ≈ -1.05 && y.upper ≈ -0.9
        @test Bounded(big"1.0", limits(0, 2)) isa Bounded{BigFloat}
        @test_throws DomainError Bounded(5.0, limits(10, 1000))
        @test_throws DomainError Bounded(16.0e-3, percent(5, 10))
        @test_throws DomainError Bounded(1.0, limits(0, 10; scale = :log))
        @test_throws ":linear or :log" Bounded(1.0, limits(0, 10; scale = :decades))
    end

    @testset "position between the limits" begin
        linear = Grid((:t,), 1.0, limits(0.5, 3))
        @test point(linear, -1) == 0.5
        @test point(linear, 0) == 1.75
        @test point(linear, 1) == 3
        logarithmic = Grid((:rho,), 100.0, limits(10, 1000; scale = :log))
        @test point(logarithmic, -1) ≈ 10
        @test point(logarithmic, 0) ≈ 100
        @test point(logarithmic, 1) ≈ 1000
        space = Gridspace(linear, logarithmic)
        @test point(space, [-1, 1]) == (t = 0.5, rho = point(logarithmic, 1))
        # On a linear scale the derivative is half of the width, on a logarithmic one x ln(10).
        slope = ForwardDiff.jacobian(ξ -> collect(values(point(space, ξ))), [0.0, 0.0])
        @test slope ≈ [1.25 0; 0 100log(10)]
    end

    space = Gridspace(Grid((:t,), 1.0, limits(0.5, 3)), Grid((:n,), (6, 12)),
        Grid((:rho,), 100.0, limits(10, 1000; scale = :log)))

    @testset "Combinatorial" begin
        @test points(space, Combinatorial()) ==
              [(t = 1.0, n = 6, rho = 100.0), (t = 1.0, n = 12, rho = 100.0)]
        # The nominal value joins the values of `t`, and is the middle value of `rho`.
        every = points(space, Combinatorial(3))
        @test size(every) == (4, 2, 3)
        @test getproperty.(every[:, 1, 1], :t) == [0.5, 1.0, 1.75, 3.0]
        @test every[1, 1, 2].rho === 100.0
        @test getproperty.(every[1, :, 1], :n) == [6, 12]
        # The middle of these limits is 0.0008000000000000001, which is no second value.
        rounded = Gridspace(Grid((:t,), 0.8e-3, percent(-30, 30)))
        @test getproperty.(points(rounded, Combinatorial(3)), :t)[2:(end - 1)] == [0.8e-3]
        @test size(points(space, Combinatorial(3; nominal = false))) == (3, 2, 3)
        some = points(space, Combinatorial(rho = 5))
        @test size(some) == (2, 5)
        @test all(p -> p.t == 1.0, some)
        @test getproperty.(some[1, :], :rho) ≈ [10, 10^1.5, 100, 10^2.5, 1000]
        # A name that is no input, or a list, would leave the study at the nominal values.
        @test_throws "`x`, which is not one of the inputs with limits" points(space, Combinatorial(x = 3))
        @test_throws "`n`, which is not one of the inputs with limits" points(space, Combinatorial(n = 3))
        @test points(Gridspace(), Combinatorial()) == fill((;))
        @test points(Gridspace(Grid((:n,), 6:7)), Combinatorial()) == [(n = 6,), (n = 7,)]
    end

    @testset "MonteCarlo" begin
        draws = points(space, MonteCarlo(1000; rng = Xoshiro(1)))
        @test size(draws) == (2, 1000)
        # Each value of a list has the same draws, because their results are compared.
        @test all(p -> p[1].t == p[2].t && p[1].rho == p[2].rho, eachcol(draws))
        @test all(p -> 0.5 <= p.t <= 3 && 10 <= p.rho <= 1000, draws)
        @test draws == points(space, MonteCarlo(1000; rng = Xoshiro(1)))
        # Half of the draws are below the middle of the scale, 1.75 and 100.
        @test count(p -> p.t < 1.75, draws[1, :]) ≈ 500 atol=60
        @test count(p -> p.rho < 100, draws[1, :]) ≈ 500 atol=60
    end

    @testset "inputs that change together" begin
        soils = Grid((:rho, :eps_r), [(10.0, 30.0), (100.0, 10.0), (1000.0, 5.0)])
        paired = Gridspace(soils, Grid((:t,), 1.0, limits(0.5, 3)))
        for study in (Combinatorial(2; nominal = false), MonteCarlo(2))
            every = points(paired, study)
            @test size(every) == (3, 2)
            @test all(p -> keys(p) == (:rho, :eps_r, :t), every)
            @test all(p -> (p.rho, p.eps_r) == (100.0, 10.0), every[2, :])
        end
    end

    @testset "LinearError" begin
        # Clause 4.3.7 of the GUM: a half-width a has the standard deviation a/√3.
        @test deviation(Bounded(10.0, limits(8, 12))) ≈ 2 / sqrt(3)
        # To first order, the limits x₀ (1 ± ε) have the same value on both scales.
        linear,
        logarithmic = (deviation(Bounded(10.0, limits(9.999, 10.001; scale)))
        for scale in (:linear, :log))
        @test linear ≈ logarithmic rtol=1e-6
        point = points(space, LinearError())
        @test size(point) == (2,)
        @test point[2].n == 12
        @test Measurements.value(point[1].t) == 1.0
        @test Measurements.uncertainty(point[1].t) ≈ 2.5 / (2sqrt(3))
        @test Measurements.uncertainty(point[1].rho) ≈ 100log(100) / (2sqrt(3))
        @test_throws "Unknown has no method" points(space, Unknown())
    end
end
