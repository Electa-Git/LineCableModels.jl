using LinearAlgebra: Diagonal, I

@testset "Line models" begin
    # The exponential of the transmission-line equations over the length ℓ gives the voltages
    # and the currents of the first end from those of the second.
    transfer(Z, Y, ℓ) = exp([zero(Z) ℓ*Z; ℓ*Y zero(Y)])
    # The same matrix of a π circuit at one frequency.
    function transfer(circuit, k)
        S1, S2, Y1, Y2 = (M[:, :, k] for M in (circuit.Yseries..., circuit.Yshunt...))
        A = [S2 \ (Y2 + S2) inv(S2)]
        return [A; (Y1 + S1) * A - [S1 zero(S1)]]
    end
    problem = flat_problem(; frequencies = [50.0, 1.0e3, 1.0e5])

    @testset "exact circuit" begin
        line = grounded_cores(compute(problem, CoaxialFormulation()))
        for ℓ in (1.0, 1.0e3, 1.0e4)
            circuit = @inferred ExactPi(line; line_length = ℓ)
            for k in eachindex(line.frequencies), side in (:first, :last)

                Φ = transfer(line.Z[:, :, k], line.Y[:, :, k], ℓ)
                A, B = Φ[1:3, 1:3], Φ[1:3, 4:6]
                @test circuit.Yseries[side][:, :, k] * B ≈ I rtol = 1e-11
                @test I + B * circuit.Yshunt[side][:, :, k] ≈ A rtol = 1e-11
            end
        end
        circuit = ExactPi(line; line_length = 1.0e4)
        @test circuit.line_length == 1.0e4
        @test circuit.frequencies == line.frequencies
        @test circuit.terminals == line.terminals
    end

    # Between a sheath and the earth the attenuation at 10 kHz is twenty times that between a
    # core and its sheath. Over 100 km the two differ by more than 30 Np. The entries of the
    # series impedance are then those of the more attenuated mode, and its inverse in Float64 gave
    # a current 11 % off. The admittances have to contain both modes.
    @testset "modes of unlike attenuation" begin
        point = :martins2026 => (Γ = 0,)
        modes = compute(
            flat_problem(; frequencies = [1.0e4, 1.0e5]),
            CoaxialFormulation(earth_impedance = point, earth_admittance = point,
                modes = :fan2009))
        low, high = extrema(alpha(modes)[:, 1])
        @test 1.0e5 * (high - low) > 30
        circuit = ExactPi(modes.parameters; line_length = 1.0e5)
        for k in 1:2
            Ti, Γ = modes.roots.Ti[:, :, k], modes.roots.Γ[:, k]
            Tv = modes.parameters.Z[:, :, k] * Ti / Diagonal(Γ)
            x = Γ .* 1.0e5
            @test circuit.Yshunt.first[:, :, k] ≈ Ti * Diagonal(tanh.(x ./ 2)) / Tv rtol = 1e-9
            @test circuit.Yseries.first[:, :, k] ≈ Ti * Diagonal(1 ./ sinh.(x)) / Tv rtol = 1e-9
        end
    end

    # Over 1 m the elements are the parameters per metre. The conductance of the insulation is then
    # below the last digit of the series admittance, and a difference of nodal admittances loses it.
    @testset "nominal circuit" begin
        line = compute(problem, CoaxialFormulation(insulation_admittance = :lossy))
        circuit = @inferred NominalPi(line; line_length = 1.0)
        for side in (:first, :last)
            # With couplings between the rows, the impedance is the inverse of the whole matrix.
            @test @inferred(impedance(circuit))[side] ≈ line.Z
            @test @inferred(resistance(circuit))[side] ≈ real(line.Z)
            @test @inferred(reactance(circuit))[side] ≈ imag(line.Z)
            @test @inferred(admittance(circuit))[side] ≈ line.Y / 2
            @test @inferred(conductance(circuit))[side] ≈ real(line.Y) / 2
            @test @inferred(susceptance(circuit))[side] ≈ imag(line.Y) / 2
        end
    end

    raw = compute(
        flat_problem(; frequencies = [50.0, 1.0e3, 1.0e5]), CoaxialFormulation())

    # The reference multiplies the transfer matrices of the sections. Beyond some 1.5 km at 100 kHz the
    # product in Float64 loses the more attenuated modes, and with them its digits. `orders` contains,
    # for each section, the conductors in the order of the continuous circuits: the three phases, then
    # the three sheath circuits. The conditions of the sheaths at the two ends of the route, zero
    # voltage or zero current, complete the equations.
    function reference(lengths, orders, sheath, k)
        Φ = mapreduce(*, lengths, orders) do ℓ, order
            return transfer(raw.Z[order, order, k], raw.Y[order, order, k], ℓ)
        end
        O, E = zeros(3, 3), Matrix(1.0I, 3, 3)
        condition(at) = at === :earth ? [O E O O] : [O O O E]
        # The unknowns are V and I at the first end, then V and I at the last.
        A = [Matrix(1.0I, 12, 12) -Φ
             condition(sheath[1]) zeros(3, 12)
             zeros(3, 12) condition(sheath[2])
             E zeros(3, 21)
             zeros(3, 12) E zeros(3, 9)]
        x = A \ [zeros(18, 6); Matrix(1.0I, 6, 6)]
        first, last = x[7:9, :], -x[19:21, :]
        return (series = (-first[:, 4:6], -last[:, 1:3]),
            shunt = (first[:, 1:3] + first[:, 4:6], last[:, 1:3] + last[:, 4:6]))
    end
    straight = [1, 3, 5, 2, 4, 6]
    crossed = [[1, 3, 5, 2, 4, 6], [1, 3, 5, 4, 6, 2], [1, 3, 5, 6, 2, 4]]
    ℓ = [400.0, 500.0, 600.0]
    @testset "$label" for (label, route, lengths, orders, sheath) in (
        ("grounded at both ends", bothends(raw, 1500, :sheath), [1500.0], [straight],
            (:earth, :earth)),
        ("grounded at one end", singlepoint(raw, ℓ, :sheath), [1500.0], [straight],
            (:earth, :open)),
        ("cross-bonded", crossbonded(raw, ℓ, :sheath), ℓ, crossed, (:earth, :earth)),
        ("continuous cross-bonding", crossbonded(raw, [ℓ; ℓ] ./ 2, :sheath), [ℓ; ℓ] ./ 2,
            [crossed; crossed], (:earth, :earth)),
        # The second phase takes the first position in the second section, and the third in the
        # third.
        ("transposed cores", transposed(bothends(raw, ℓ, :sheath), :core), ℓ,
            [[1, 3, 5, 2, 4, 6], [5, 1, 3, 2, 4, 6], [3, 5, 1, 2, 4, 6]], (:earth, :earth)),
        ("transposed cables",
            transposed(transposed(bothends(raw, ℓ, :sheath), :core), :sheath),
            ℓ, [[1, 3, 5, 2, 4, 6], [5, 1, 3, 6, 2, 4], [3, 5, 1, 4, 6, 2]],
            (:earth, :earth)))
        circuit = @inferred ExactPi(route)
        @test circuit.terminals == ["cable:1:core", "cable:2:core", "cable:3:core"]
        for k in eachindex(raw.frequencies)
            series, shunt = reference(lengths, orders, sheath, k)
            for side in 1:2
                @test circuit.Yseries[side][:, :, k] ≈ series[side] rtol = 1e-8
                @test circuit.Yshunt[side][:, :, k] ≈ shunt[side] rtol = 1e-8
            end
        end
    end

    # The sheaths of a section are open at its last end, although those of the next section are
    # grounded at the same joint.
    @testset "repeated single-point sections" begin
        section = singlepoint(raw, 500, :sheath)
        one, four = ExactPi(section), ExactPi(repeat(section, 4))
        for k in eachindex(raw.frequencies)
            @test transfer(four, k) ≈ transfer(one, k)^4 rtol = 1e-8
        end
    end

    function overhead(places)
        wire = build(CableDesign,
            "wire",
            Terminal(:phase,
                Solid(:metal, Circular(12.0e-3),
                    Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00403)))))
        system = build(CableSystem, fill(wire, length(places)), places;
            connections = [[:phase => k] for k in eachindex(places)], id = "overhead")
        return compute(
            LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); raw.frequencies),
            CoaxialFormulation())
    end

    # The phases of the second circuit are exchanged in the direction opposite to that of the first.
    @testset "double circuit" begin
        line = overhead([Placement(x, y) for x in (-5.0, 5.0) for y in (30.0, 23.0, 16.0)])
        circuit = ExactPi(transposed(line, ℓ, :phase, [[1, 2, 3], [6, 5, 4]]))
        orders = ([1, 2, 3, 4, 5, 6], [3, 1, 2, 5, 6, 4], [2, 3, 1, 6, 4, 5])
        for k in eachindex(line.frequencies)
            Φ = mapreduce(*, ℓ, orders) do length, order
                return transfer(line.Z[order, order, k], line.Y[order, order, k], length)
            end
            @test transfer(circuit, k) ≈ Φ rtol = 1e-8
        end
        # Exchanged as one circuit of six phases, the positive and negative sequences of each
        # circuit remain coupled.
        @test_throws "Give the conductors of each" transposed(line, ℓ, :phase)
        @test_throws "Give the conductors of each" fortescue(circuit)
    end

    # With the sheaths grounded at each joint, three transposed sections of equal length have the
    # couplings of the mean of the matrices. The order of the phases differs at the two ends, and so do
    # the couplings of the shunt admittances there. Their sum is that of the mean.
    @testset "transposition with grounded joints" begin
        mean = ExactPi(grounded_cores(raw; transposed = true); line_length = 1500.0)
        circuit = ExactPi(transposed(repeat(bothends(raw, 500.0, :sheath), 3), :core))
        @test circuit.Yseries.first ≈ mean.Yseries.first rtol = 1e-5
        @test sum(circuit.Yshunt) ≈ sum(mean.Yshunt) rtol = 1e-5
    end

    # A cable with an overhead line behind it, of which the conductors have other rows.
    @testset "cable and overhead line" begin
        line = overhead([Placement(x, 12.0) for x in (-4.0, 0.0, 4.0)])
        cable = bothends(raw, 3.0e3, :sheath)
        circuit = @inferred ExactPi([cable; Section(line, 9.0e3, [1, 3, 5])])
        @test circuit.line_length == 12.0e3
        @test circuit.terminals == ["cable:1:core", "cable:2:core", "cable:3:core"]
        for k in eachindex(raw.frequencies)
            Φ = transfer(ExactPi(cable), k) *
                transfer(line.Z[:, :, k], line.Y[:, :, k], 9.0e3)
            @test transfer(circuit, k) ≈ Φ rtol = 1e-8
        end
        labels = ExactPi([Section(line, 9.0e3, [2, 1, 1])]).terminals
        @test labels == ["cable:2:phase+cable:3:phase", "cable:1:phase"]
    end

    # The two poles of one cable, and the same poles of two cables in parallel. The name of a pole
    # has the sign that joins the labels of a bundle.
    @testset "a terminal named pole+" begin
        poles = (Symbol("pole+"), Symbol("pole-"))
        copper = Material(:conductor; electric = (; rho = 1.7241e-8))
        inner = Terminal(poles[1], Solid(:inner, Circular(10.0e-3), copper))
        insulation = Solid(:insulation, offset(inner, 10.0e-3),
            Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3)))
        design = build(CableDesign, "bipole", inner, insulation,
            Terminal(poles[2], Solid(:outer, offset(insulation, 2.0e-3), copper)))
        system = build(
            CableSystem, [design, design], [Placement(x, -1.0) for x in (0.0, 1.0)];
            connections = [[poles[1] => 1, poles[2] => 2] for _ in 1:2], id = "bipole")
        line = compute(
            LineParametersProblem(system, homogeneous(electric = (; rho = 100.0));
                frequencies = [50.0]), CoaxialFormulation())
        @test only(bothends(line, 1.0e3, poles[1])).first == [0, 2]
        @test only(bothends(line, 1.0e3, poles[2])).first == [1, 0]
    end

    @testset "connections" begin
        @test_throws "no conductor of the line is a terminal :screen" bothends(raw, 1.0, :screen)
        @test_throws ArgumentError crossbonded(raw, ℓ, :screen)
        @test_throws ArgumentError crossbonded(raw, ℓ, :sheath, [[1, 2]])
        @test_throws ArgumentError transposed(raw, ℓ, :core, [[1, 2, 3], [3]])
        # Without a joint nothing is exchanged, and the sheaths are in solid bonding.
        @test_throws "a route of one section" crossbonded(raw, 1500.0, :sheath)
        @test_throws "a route of one section" transposed(raw, 1500.0, :core)
        @test_throws DimensionMismatch Section(raw, 1.0, [1, 2, 3])
        for length in (0.0, -1.0, Inf)
            @test_throws DomainError ExactPi(raw; line_length = length)
            @test_throws DomainError bothends(raw, (1.0, length), :sheath)
        end
        other = compute(
            flat_problem(; frequencies = [60.0]), CoaxialFormulation())
        @test_throws ArgumentError ExactPi([Section(raw, 1.0), Section(other, 1.0)])
    end

    # The whole chain in a `map` over the frequency.
    @testset "inference" begin
        function sequence_circuits(f, lengths = (500, 480.0, 510))
            line = compute(
                flat_problem(; frequencies = [f]), CoaxialFormulation())
            return fortescue(ExactPi(repeat(crossbonded(line, lengths, :sheath), 2)))
        end
        @test map(sequence_circuits, [50.0, 100.0]) isa Vector{ExactPi{Float64, :sequences}}
        for lengths in (Tuple{Int, Float64, Int}, Vector{Float64}, Vector{Int})
            @test isconcretetype(Base.promote_op(sequence_circuits, Float64, lengths))
        end
    end
end
