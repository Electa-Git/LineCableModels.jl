@testset "Earth" begin
    @testset "a homogeneous earth is air above one earth layer" begin
        earth = homogeneous(electric = (; rho = 100, eps_r = 10))
        @test earth isa EarthModel{Float64, 2}
        air, soil = earth.layers
        @test air === EarthLayer(; electric = (; rho = Inf, eps_r = 1, mu_r = 1))
        @test soil === EarthLayer(; electric = (; rho = 100, eps_r = 10, mu_r = 1))
        @test air.thickness === soil.thickness === Inf
        # The thermal properties given are those of the earth alone.
        @test first(homogeneous(electric = (; rho = 100), thermal = (; rho = 1)).layers) ===
              air
    end

    @testset "the properties by position or alone build the layer of the two records" begin
        electric = (; rho = 100, eps_r = 10, mu_r = 2)
        @test EarthLayer(100, 10, 2, 5) === EarthLayer(; electric, thickness = 5)
        @test EarthLayer(100, 10, 2) === EarthLayer(; electric)
        @test homogeneous(; electric...) === homogeneous(; electric)
        @test_throws MethodError homogeneous(; electric, mu_r = 2)
    end

    @testset "a layered earth is a stack from the air to a semi-infinite layer" begin
        air = EarthLayer(electric = (; rho = Inf))
        upper = EarthLayer(electric = (; rho = 100, eps_r = 10), thickness = 5.0)
        bottom = EarthLayer(electric = (; rho = 500, eps_r = 10))
        @test EarthModel((air, upper, bottom)).layers === (air, upper, bottom)
        @test_throws "must be air and at least one earth layer" EarthModel((air,))
        @test_throws "layers[1] must be semi-infinite air" EarthModel((upper, bottom))
        @test_throws "layers[2] must be semi-infinite" EarthModel((air, upper))
        @test_throws "layers[3] must be semi-infinite" EarthModel((air, upper, upper))
        @test_throws "finite thickness" EarthModel((air, bottom, bottom))
        @test_throws "EarthLayer.thickness must be positive" EarthLayer(
            electric = (; rho = 100, eps_r = 10), thickness = 0.0)
    end
    # An earth with one uncertain layer above a certain one was refused with a `MethodError`.
    @testset "the layers of an earth model can have different number types" begin
        model = EarthModel((EarthLayer(electric = (; rho = Inf)),
            EarthLayer(electric = (; rho = big"100.0", eps_r = 10), thickness = 5),
            EarthLayer(electric = (; rho = 1000, eps_r = 10))))
        @test model isa EarthModel{BigFloat, 3}
        @test last(model.layers) == EarthLayer(electric = (; rho = big"1000.0", eps_r = 10))
    end
    @testset "the layers of a block build an earth model" begin
        model = @layers begin
            EarthLayer(electric = (; rho = Inf))
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0), thickness = 5.0)
            EarthLayer(electric = (; rho = 1000.0, eps_r = 10.0))
        end
        @test model == EarthModel((EarthLayer(electric = (; rho = Inf)),
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0), thickness = 5.0),
            EarthLayer(electric = (; rho = 1000.0, eps_r = 10.0))))
    end
    @testset "a declared earth model takes a relative permittivity of at least 1" begin
        air = EarthLayer(electric = (; rho = Inf))
        @test_throws "layers[2].electric.eps_r must be at least 1" EarthModel((
            air, EarthLayer(electric = (; rho = 100.0, eps_r = 0.5))))
        @test_throws "layers[1].electric.eps_r must be at least 1" EarthModel((
            EarthLayer(electric = (; rho = Inf, eps_r = 0.5)),
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0))))
        @test_throws DomainError EarthModel((
            air, EarthLayer(electric = (; rho = 100.0, eps_r = 0.5))))
        @test_throws DomainError EarthLayer(electric = (; rho = 52.4, eps_r = -300334.5))
        @test_throws DomainError EarthLayer(electric = (; rho = 100.0, eps_r = Inf))
        @test_throws DomainError EarthLayer(electric = (; rho = 100.0, eps_r = NaN))
    end
    @testset "a declared earth model takes a finite resistivity below the air" begin
        air = EarthLayer(electric = (; rho = Inf))
        layers = (air, EarthLayer(electric = (; rho = Inf, eps_r = 5.0), thickness = 2.0),
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0)))
        @test_throws "layers[2].electric.rho must be finite below the air" EarthModel(layers)
        @test_throws DomainError EarthModel(layers)
    end
end
