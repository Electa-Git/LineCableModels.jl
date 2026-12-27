@testset "Materials" begin
    (; Electric, Thermal) = LineCableModels
    copper = Material(:conductor; electric = (; rho = 1.72e-8, alpha = 0.00393),
        thermal = (; rho = 1 / 401))
    relation = CoaxialFormulation().resistivity

    @testset "the class is the type parameter" begin
        @test Material(:conductor; electric = (; rho = 1.7241e-8)) isa
              Material{Float64, :conductor}
        @test Material(:semicon; electric = (; rho = 1000, eps_r = 1000)) isa
              Material{Float64, :semicon}
        @test_throws DomainError Material(:conductr; electric = (; rho = 1.7241e-8))
    end

    @testset "a function returns each property of its record" begin
        electric = Electric(;
            rho = 1, eps_r = 2, mu_r = 3, T0 = 4, alpha = 5, tan_delta = 6)
        thermal = Thermal(; rho = 1, c = 2, eps = 0.3, sigma = 0.4, nu = 5, beta = 6)
        @test map(f -> f(electric),
            (resistivity, permittivity, permeability, reference_temperature,
                temperature_coefficient, loss_tangent)) === (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        @test map(f -> f(thermal),
            (resistivity, heat_capacity, emissivity, absorptivity, viscosity, expansion)) ===
              (1.0, 2.0, 0.3, 0.4, 5.0, 6.0)
        @test resistivity(copper.electric) === 1.72e-8
        @test resistivity(copper.thermal) === 1 / 401
        @test_throws MethodError resistivity(copper)
    end

    @testset "the positional call and `material` build the material of the two records" begin
        expected = Material(:insulator;
            electric = (;
                rho = 1.0e14, eps_r = 2.3, T0 = 25, alpha = 1.0e-4, tan_delta = 4.0e-4),
            thermal = (; rho = 3.5, sigma = 0.4))
        @test Material(:insulator, 1.0e14, 2.3, 1, 25, 1.0e-4;
            rho_thermal = 3.5, tan_delta = 4.0e-4, sigma_solar = 0.4) === expected
        @test material(kind = :insulator, rho = 1.0e14, eps_r = 2.3, T0 = 25,
            alpha = 1.0e-4, rho_thermal = 3.5, tan_delta = 4.0e-4, sigma_solar = 0.4) ===
              expected
        @test Material(:insulator, Inf, 2.3) ===
              Material(:insulator; electric = (; rho = Inf, eps_r = 2.3))
    end

    @testset "a thermal property that is not given is nothing" begin
        @test heat_capacity(copper.thermal) === nothing
        bare = Material(:conductor; electric = (; rho = 1.72e-8))
        @test all(isnothing, (getfield(bare.thermal, k) for k in 1:6))
        @test bare != copper
    end

    @testset "a property outside its domain or in the wrong record throws" begin
        @test_throws MethodError Material(:insulator; electric = (;
            rho = 1.0e14, sigma = 0.4))
        @test_throws MethodError Material(:insulator;
            electric = (; rho = 1.0e14), thermal = (; eps_r = 2.3))
        @test_throws "electric.rho must be positive" Electric(; rho = 0)
        for (name, value) in ((:rho, 0), (:c, 0), (:nu, 0), (:eps, 1.1), (:eps, -0.1),
            (:sigma, -0.1), (:sigma, 40), (:beta, Inf))
            @test_throws "thermal.$name must be" Thermal(; name => value)
        end
    end

    @testset "the resistivity at a temperature by the relation of a formulation" begin
        @test resistivity(relation, copper.electric, 20) === 1.72e-8
        @test resistivity(relation, copper.electric, 90) ≈ 1.72e-8 * (1 + 0.00393 * 70) rtol = 1e-15
        # The temperature can be of a wider number type than the material.
        @test ForwardDiff.derivative(θ -> resistivity(relation, copper.electric, θ), 90.0) ≈
              1.72e-8 * 0.00393 rtol = 1e-15
    end

    @testset "a record of one material is given to another" begin
        alloy = Material(:conductor; electric = (; rho = 1.8e-8), thermal = copper.thermal)
        @test alloy.thermal === copper.thermal
        # The two records of a material have one number type.
        wide = Material(:conductor; electric = (; rho = big"1.8e-8"), copper.thermal)
        @test wide isa Material{BigFloat, :conductor}
        @test wide.thermal == map(BigFloat, copper.thermal)
        warm = Material(:conductor; copper.electric, thermal = (; rho = 2.5e-3 ± 1.0e-4))
        @test eltype(warm.electric) === Measurement{Float64}
    end

    @testset "map keeps the class and the properties that are not given" begin
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3),
            thermal = (; rho = 3.5, c = 2.4e6))
        for (T, f) in ((BigFloat, BigFloat), (Measurement{Float64}, x -> x ± 0.0),
            (ForwardDiff.Dual{Nothing, Float64, 1}, x -> ForwardDiff.Dual(x, 1.0)))
            mapped = map(f, polymer)
            @test mapped isa Material{T, :insulator}
            @test permittivity(mapped.electric) == f(2.3)
            @test heat_capacity(mapped.thermal) == f(2.4e6)
            @test emissivity(mapped.thermal) === nothing
            @test mapped == map(f, polymer) && isequal(mapped, map(f, polymer))
            @test hash(mapped) == hash(map(f, polymer))
            @test mapped != map(f, copper)
        end
        @test convert(Material{BigFloat}, polymer) == map(BigFloat, polymer)
    end
end
