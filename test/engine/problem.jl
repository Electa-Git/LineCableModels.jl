@testset "Engine problems" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    wire = build(CableDesign, "bare_wire",
        Terminal(:core, CablePart(:core_metal, Circular(0.0425), copper)))
    earth = homogeneous(rho = 100, eps_r = 10)
    system = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [[:core => 1], [:core => 2]], id = "two_wires", line_length = 1.0)

    @testset "the values take the type the inputs promote to" begin
        problem = LineParametersProblem(system, earth; frequencies = [50, 1000])
        @test problem isa LineParametersProblem{Float64}
        @test problem.temperature === 20.0
    end

    @testset "mapping preserves the two-wire problem" begin
        problem = LineParametersProblem(system, earth; frequencies = [50.0, 1000.0])
        mapped = map(identity, problem)
        @test mapped.temperature == problem.temperature
        @test mapped.frequencies == problem.frequencies
        @test mapped.earth.layers == problem.earth.layers
        for name in (:id, :line_length, :placements, :regions, :terminals)
            @test getfield(mapped.system, name) == getfield(problem.system, name)
        end
        @test length(mapped.system.designs) == length(problem.system.designs)
        for (actual, expected) in zip(mapped.system.designs, problem.system.designs)
            @test actual.tree.items == expected.tree.items
            for name in (:id, :regions, :outer, :terminals)
                @test getfield(actual, name) == getfield(expected, name)
            end
        end
    end

    @testset "a problem mapped to Float32 takes Float64, as a declared one" begin
        problem = LineParametersProblem(system, earth; frequencies = [50.0, 1000.0])
        mapped = map(Float32, problem)
        @test mapped isa LineParametersProblem{Float64}
        @test CableData(mapped.system) isa CableData{Float64}
    end

    @testset "the frequencies increase, positive and finite, at a finite temperature" begin
        for frequencies in
            (Float64[], [0.0, 50.0], [50.0, Inf], [1000.0, 50.0], [50.0, 50.0])
            @test_throws DomainError LineParametersProblem(system, earth; frequencies)
        end
        @test_throws DomainError LineParametersProblem(
            system, earth; temperature = NaN, frequencies = [50.0])
    end

    @testset "a problem needs a live conductor" begin
        grounded = build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 0], [:core => 0]], id = "grounded", line_length = 1.0)
        @test_throws ArgumentError LineParametersProblem(grounded, earth; frequencies = [50.0])
    end

    @testset "a cable crosses the surface of the earth, or touches it" begin
        crossing = build(CableSystem, [wire], [Placement(0.0, -0.02)];
            connections = [[:core => 1]], id = "crossing", line_length = 1.0)
        @test_throws ArgumentError LineParametersProblem(crossing, earth; frequencies = [50.0])
        touching = build(CableSystem, [wire], [Placement(0.0, -0.0425)];
            connections = [[:core => 1]], id = "touching", line_length = 1.0)
        @test LineParametersProblem(touching, earth; frequencies = [50.0]).system ===
              touching
        # The outer radius of 42.5 mm of metal and 1 mm of insulation is 43.5 mm plus one unit
        # in the last place.
        insulated = first(Dict(REFERENCES)["two_insulated_wires"].system.designs)
        @test far(insulated.outer) > 0.0435
        rounded = build(CableSystem, [insulated], [Placement(0.0, -0.0435)];
            connections = [[:core => 1]], id = "rounded", line_length = 1.0)
        @test LineParametersProblem(rounded, earth; frequencies = [50.0]).system === rounded
    end
end
