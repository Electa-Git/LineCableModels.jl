# The interiors of the coaxial formulation: the members in the bore of a conductor, at the
# harmonic orders that the option order keeps. Each bound comes from a measurement on Julia
# 1.12.7 with one thread.
using SpecialFunctions: besselkx

# A design of members in the fill of a steel pipe, with the pipe's coating.
function piped_design(id, members, fill, steel, coating)
    return build(CableDesign, id,
        Enclosure(Region(:fill, Circular(30.0e-3), fill), Tuple(members)),
        Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
        Region(:coating, Offset(2.0e-3), coating))
end

# The result of a system on a homogeneous earth at four frequencies, with its matrices inside
# the cables.
# The formulas that compute at an order take `order`, the impedances and the potentials alike.
function interior_result(designs, placements, connections; order = 0, kw...)
    system = build(CableSystem, designs, placements; connections, id = "interior",
        line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
        frequencies = [50.0, 1.0e3, 1.0e5, 1.0e6])
    formulation = CoaxialFormulation(; internal_impedance = :schelkunoff1934 => (; order),
        insulation_impedance = :ametani1980 => (; order), shunt = :series => (; order), kw...)
    return compute(problem, formulation; trace = true)
end

# The matrix of the loops of the conductors `rows` with the conductor `k` as their return.
looped(M, k, rows) = [M[i, j] - M[i, k] - M[k, j] + M[k, k] for i in rows, j in rows]

@testset "Engine interiors" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    air = material(kind = :insulator, rho = Inf)
    paper = Material(:insulator, 1.0e14, 3.5)
    oil = Material(:insulator, 1.0e14, 2.2)
    single = [:a => 1, :pipe => 2]

    # A sub-cable declared before a core gives the same pipe matrices as its wires declared directly.
    # Measured: 0 for Z and 1.66e-17 for Y at order 0.
    # Measured: 1.44e-20 for Z and 3.13e-17 for Y at order 20.
    @testset "a sub-cable before a core gives the pipe matrices of its wires declared directly" begin
        wires = [Stack(Terminal(name, Region(name, Circular(1.5e-3), copper)),
                     Region(Symbol(name, :_insulation), Offset(0.5e-3), polymer))
                 for name in (:w1, :w2)]
        cable = Stack(
            Enclosure(Region(:t_fill, Circular(6.0e-3), air),
                (Placement(3.0e-3, 0.0) => wires[1],
                    Placement(-3.0e-3, 0.0) => wires[2])),
            Region(:t_jacket, Offset(1.0e-3), air))
        core = Stack(Terminal(:core, Region(:core, Circular(6.0e-3), copper)),
            Region(:core_insulation, Offset(2.0e-3), polymer))
        members = ([Placement(-12.0e-3, 0.0) => cable,
                Placement(14.0e-3, 0.0) => core],
            [Placement(-9.0e-3, 0.0) => wires[1],
                Placement(-15.0e-3, 0.0) => wires[2],
                Placement(14.0e-3, 0.0) => core])
        for order in (0, 20)
            results = [interior_result(
                           [piped_design("pipe", rows, air, steel, polymer)],
                           [Placement(0, -1)], [[
                               :w1 => 1, :w2 => 2, :core => 3, :pipe => 4]]; order)
                       for rows in members]
            @test isapprox(results[1].Z, results[2].Z; rtol = 1.0e-15)
            @test isapprox(results[1].Y, results[2].Y; rtol = 1.0e-15)
        end
    end

    # In a jacket without metal, the sub-cable's wires and the core compute as three cables.
    # Measured: 1.22e-20 for Z and 0 for Y at order 0.
    @testset "a sub-cable before a core in a jacket gives the matrices of its wires declared directly" begin
        wires = [Stack(Terminal(name, Region(name, Circular(1.5e-3), copper)),
                     Region(Symbol(name, :_insulation), Offset(0.5e-3), polymer))
                 for name in (:w1, :w2)]
        cable = Stack(
            Enclosure(Region(:t_fill, Circular(6.0e-3), air),
                (Placement(3.0e-3, 0.0) => wires[1],
                    Placement(-3.0e-3, 0.0) => wires[2])),
            Region(:t_jacket, Offset(1.0e-3), air))
        core = Stack(Terminal(:core, Region(:core, Circular(6.0e-3), copper)),
            Region(:core_insulation, Offset(2.0e-3), polymer))
        members = ([Placement(-12.0e-3, 0.0) => cable,
                Placement(14.0e-3, 0.0) => core],
            [Placement(-9.0e-3, 0.0) => wires[1],
                Placement(-15.0e-3, 0.0) => wires[2],
                Placement(14.0e-3, 0.0) => core])
        designs = [build(CableDesign, "jacketed",
                       Stack(
                           Enclosure(Region(:fill, Circular(30.0e-3), air), Tuple(rows)),
                           Region(:jacket, Offset(2.0e-3), polymer))) for rows in members]
        results = [interior_result([design], [Placement(0, -1)],
                       [[:w1 => 1, :w2 => 2, :core => 3]]) for design in designs]
        @test size(results[1].trace.Zg) == (3, 3, 4)
        @test isapprox(results[1].Z, results[2].Z; rtol = 1.0e-15)
        @test isapprox(results[1].Y, results[2].Y; rtol = 1.0e-15)
    end

    # A core of radius `a` lies at `b` from the axis of a bore of radius `c`, in one dielectric.
    # Its coefficient is `acosh((a^2 + c^2 - b^2) / (2a * c)) / (2π * ε)`, and its insulation
    # has the filler's medium. Measured: 4.4e-16 at 12 mm and order 20, 6.0e-15 at 17 mm and
    # order 40.
    @testset "the potential of a member off its bore's axis is exact" begin
        core = Stack(Terminal(:a, Region(:a, Circular(10.0e-3), copper)),
            Region(:a_insulation, Offset(1.0e-3), polymer))
        axis = interior_result(
            [piped_design("axis", [Placement(0.0, 0.0) => core], polymer, steel, polymer)],
            [Placement(0, -1)], [single])
        P0 = looped(axis.trace.Pin[:, :, 1], 2, 1:1)[1, 1]
        for (b, order, bound) in ((12.0e-3, 20, 1.0e-15), (17.0e-3, 40, 1.0e-14))
            design = piped_design(
                "offset", [Placement(b, 0.0) => core], polymer, steel, polymer)
            result = interior_result([design], [Placement(0, -1)], [single]; order)
            P = looped(result.trace.Pin[:, :, 1], 2, 1:1)[1, 1]
            @test isapprox(P / P0, acosh((1.0e-3 - b^2) / 6.0e-4) / log(3); rtol = bound)
        end
    end

    # On its bore's axis a member returns no field above order 0, and its cable is the same
    # cable declared concentric. Measured with a coaxial member: 1.3e-17 for Z, 4.5e-16 for Y.
    @testset "a member on its bore's axis is the concentric cable" begin
        concentric = build(CableDesign, "axis",
            Terminal(:a, Region(:a, Circular(10.0e-3), copper)),
            Region(:a_insulation, Offset(2.0e-3), polymer), Region(:fill, Offset(18.0e-3), air),
            Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
            Region(:coating, Offset(2.0e-3), polymer))
        expected = interior_result([concentric], [Placement(0, -1)], [single])
        core = Stack(Terminal(:a, Region(:a, Circular(10.0e-3), copper)),
            Region(:a_insulation, Offset(2.0e-3), polymer))
        design = piped_design("axis", [Placement(0.0, 0.0) => core], air, steel, polymer)
        for order in (0, 1, 20)
            result = interior_result([design], [Placement(0, -1)], [single]; order)
            @test isapprox(result.Z, expected.Z; rtol = 1.0e-14)
            @test isapprox(result.Y, expected.Y; rtol = 1.0e-14)
        end
    end

    # A jacket of the filler's medium leaves the field of every order unchanged. Measured:
    # 3.6e-18 for Z and 3.8e-17 for Y at order 20.
    @testset "a layer of the filler's medium is transparent" begin
        results = map((true, false)) do jacketed
            members = [Placement(x,
                           0.0) => Stack(
                           Terminal(name, Region(name, Circular(8.0e-3), copper)),
                           Region(Symbol(name, :_insulation), Offset(3.0e-3), paper),
                           (jacketed ?
                            (Region(Symbol(name, :_jacket), Offset(2.0e-3), oil),) :
                            ())...)
                       for (x, name) in ((14.0e-3, :a), (-14.0e-3, :b))]
            interior_result([piped_design("jacket", members, oil, steel, polymer)],
                [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]; order = 20)
        end
        @test isapprox(results[1].Z, results[2].Z; rtol = 1.0e-15)
        @test isapprox(results[1].Y, results[2].Y; rtol = 1.0e-15)
    end

    # A jacket of relative permittivity 1e12 shields like a metal of its outer radius.
    # At every frequency, the two pipes differ by 2.315e-12 in relative norm.
    # This is the physical difference between the perfect jacket and the solid conductor
    # with its 1 µm film (2.3149e-12 at 512 bits).
    @testset "a jacket of a perfect dielectric is the equipotential at its outer radius" begin
        perfect = Material(:insulator, 1.0e14, 1.0e12)
        layered = [Placement(x,
                       0.0) => Stack(
                       Terminal(name, Region(name, Circular(8.0e-3), copper)),
                       Region(Symbol(name, :_jacket), Offset(4.0e-3), perfect))
                   for (x, name) in ((13.0e-3, :a), (-13.0e-3, :b))]
        solid = [Placement(x,
                     0.0) => Stack(
                     Terminal(name, Region(name, Circular(12.0e-3), copper)),
                     Region(Symbol(name, :_film), Offset(1.0e-6), oil))
                 for (x, name) in ((13.0e-3, :a), (-13.0e-3, :b))]
        connections = [:a => 1, :b => 2, :pipe => 3]
        results = [interior_result([piped_design("limit", members, oil, steel, polymer)],
                       [Placement(0, -1)], [connections]; order = 20)
                   for members in (layered, solid)]
        for k in 1:4
            @test isapprox(looped(results[1].trace.Pin[:, :, k], 3, 1:2),
                looped(results[2].trace.Pin[:, :, k], 3, 1:2); rtol = 3.0e-12)
        end
    end

    # At order 0 each member's loop with the pipe takes the logarithms of the axes. Measured:
    # 5.6e-16 over the 101 frequencies of the reference case.
    @testset "at order 0 the members take the logarithms of their axes" begin
        problem = Dict(REFERENCES)["three_cores_steel_pipe"]
        schelkunoff = LineCableModels.Engine.InternalImpedance.Formula(Val(:schelkunoff1934))
        result = compute(problem, CoaxialFormulation(); trace = true)
        input = LineCableModels.Engine.CoaxialInput(problem, CoaxialFormulation().options)
        tubes = input.material
        centers = [complex(position...) for position in input.positions[2:4]]
        c = input.r_in[4]
        for (k, f) in enumerate(problem.frequencies)
            s = im * (2π * f)
            ŷ = [LineCableModels.admittivity(tube.rho, tube.eps_r, s) for tube in tubes]
            bore = schelkunoff(c, input.r_ex[4], ŷ[4],
                s * (LineCableModels.μ₀ * tubes[4].mu_r)).inner
            expected = [bore + (i == j ?
                         schelkunoff(0.0, input.r_ex[i], ŷ[i],
                            s * (LineCableModels.μ₀ * tubes[i].mu_r)).outer +
                         s * LineCableModels.μ₀ / 2π * log(c / input.r_ex[i]) :
                         s * LineCableModels.μ₀ / 2π *
                         log(c / abs(centers[i] - centers[j])))
                        for i in 1:3, j in 1:3]
            @test isapprox(looped(result.trace.Zin[:, :, k], 4, 1:3), expected;
                rtol = 1.0e-15)
        end
    end

    # Ametani 1980 gives the impedance between two inner conductors of a pipe in his
    # equations (34) to (36). He takes the conductors as filaments and the wall as thicker
    # than its penetration depth.
    #
    # A wire of 1e8 Ω·m and zero permittivity carries a uniform current and returns no field.
    # With a relative permittivity of 1, its displacement current moves the impedance by
    # 2.1e-13 at 1 MHz. A wall of 100 mm is 20 penetration depths at 50 Hz. Measured: 3.2e-16
    # over the four frequencies. With copper wires the two differ by 0.36 % at 1 MHz, the
    # proximity effect that he leaves out.
    @testset "the impedance between two filaments in a thick pipe is Ametani's" begin
        wire = Material(:conductor, 1.0e8, 0, 1, 20, 0.0)
        c, order = 30.0e-3, 20
        d = (complex(18.0e-3), 12.0e-3 * cis(1.9))
        members = [Placement(reim(d[k])...) => Stack(
                       Terminal(name, Region(name, Circular(1.0e-3), wire)),
                       Region(Symbol(name, :_insulation), Offset(1.0e-3), polymer))
                   for (k, name) in enumerate((:a, :b))]
        design = build(CableDesign, "thick",
            Enclosure(Region(:fill, Circular(c), air), Tuple(members)),
            Terminal(:pipe, Region(:pipe, Offset(100.0e-3), steel)),
            Region(:coating, Offset(2.0e-3), polymer))
        result = interior_result(
            [design], [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]; order)
        # The sums stop at the order of the computation.
        C = [real((d[1] * conj(d[2]) / c^2)^n) for n in 1:order]
        Q = log(c / abs(d[1] - d[2])) - sum(C[n] / n for n in 1:order)
        for (k, f) in enumerate(result.frequencies)
            s = im * (2π * f)
            x = c * sqrt(s * LineCableModels.μ₀ * steel.mu_r *
                     LineCableModels.admittivity(steel.rho, steel.eps_r, s))
            expected = s * LineCableModels.μ₀ / 2π *
                       (steel.mu_r * besselkx(0, x) / (x * besselkx(1, x)) + Q +
                        2 * steel.mu_r *
                        sum(C[n] / (n * (1 + steel.mu_r) +
                             x * besselkx(n - 1, x) / besselkx(n, x))
                        for n in 1:order))
            @test isapprox(looped(result.trace.Zin[:, :, k], 3, 1:2)[1, 2], expected;
                rtol = 1.0e-15)
        end
    end

    # The equivalent tubes of the sectors overlap. Their expansions diverge above order 0,
    # and order 0 computes them.
    @testset "the sector cable computes at order 0 and is refused above it" begin
        problem = Dict(REFERENCES)["three_insulated_sectors"]
        @test size(compute(problem, CoaxialFormulation()).Z) == (4, 4, 101)
        @test_throws "the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them" compute(
            problem, CoaxialFormulation(shunt = :series => (order = 1,)))
    end

    # A bare member in contact with its bore, or with another bare member, is metal of two
    # terminals in contact. The potential coefficient between the two is zero there, and the
    # images of the contact do not converge to it. Order 0 computes the cable.
    @testset "a bare member in contact with metal is refused above order 0" begin
        wires = [Stack(Terminal(name, Region(name, Circular(5.0e-3), copper)))
                 for name in (:a, :b)]
        on_bore = piped_design("bore", [Placement(25.0e-3, 0.0) => wires[1]], air, steel,
            polymer)
        on_member = piped_design("member",
            [Placement(5.0e-3, 0.0) => wires[1], Placement(-5.0e-3, 0.0) => wires[2]], air,
            steel, polymer)
        @test size(interior_result([on_bore], [Placement(0, -1)], [single]).Z) == (2, 2, 4)
        @test size(interior_result(
            [on_member], [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]).Z) ==
              (3, 3, 4)
        @test_throws ArgumentError("the conductor cable:1:a, of radius 0.005 m at 0.025 m from the axis, touches its bore cable:1:pipe, of inner radius 0.03 m: the expansions about the axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them") interior_result(
            [on_bore], [Placement(0, -1)], [single]; order = 20)
        @test_throws ArgumentError("the conductor cable:1:a, of radius 0.005 m, touches the conductor cable:1:b, of radius 0.005 m, at 0.01 m between their axes in the interior of cable:1:pipe: the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula and in the shunt formula computes them") interior_result(
            [on_member], [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]; order = 20)
    end

    # Paper insulations in oil touch each other: their bodies touch, and the cable computes.
    @testset "members whose bodies touch compute" begin
        offset = 2 * 28.0e-3 / sqrt(3)
        members = [Placement(offset * cos(θ),
                       offset * sin(θ)) => Stack(
                       Terminal(name, Region(name, Circular(19.5e-3), copper)),
                       Region(Symbol(name, :_insulation), Offset(8.5e-3), paper))
                   for (name, θ) in zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3))]
        design = build(CableDesign, "touching",
            Enclosure(Region(:fill, Circular(62.0e-3), oil), Tuple(members)),
            Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
            Region(:coating, Offset(5.0e-3), polymer))
        result = interior_result([design], [Placement(0, -1)],
            [[:a => 1, :b => 2, :c => 3, :pipe => 4]]; order = 20)
        @test all(isapprox(result.Y[:, :, k], transpose(result.Y[:, :, k]); rtol = 1.0e-14)
        for k in 1:4)
    end

    # The tubes of three sector cores lie 0.82 mm apart, and the tubes with their insulation
    # overlap by 0.58 mm. A filler of two regions of the insulation's paper has the medium
    # of the insulation. The body of a core is then its tube, and the cable computes. In a
    # filler of oil the insulation is a body. Measured on Julia 1.12.7: the weighted sums
    # of the fractions of the two regions of paper give a relative permittivity of
    # 3.4999999999999996 for 3.5.
    @testset "an insulation of the material of a filler of two regions is no body" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = first(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        designs = map((paper, oil)) do filler
            members = Tuple(Placement(7.0e-3 * cos(φ),
                                7.0e-3 * sin(φ),
                                φ) => Stack(
                                Terminal(name, Region(:core, core, copper)),
                                Region(:insulation, Offset(0.7e-3), paper))
            for (φ, name) in zip((0, 2π / 3, 4π / 3), (:a, :b, :c)))
            build(CableDesign, "sectors",
                Region(:center, Circular(0.3e-3), filler),
                Enclosure(Region(:fill, Tubular(0.3e-3, 25.0e-3), filler),
                    members),
                Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
                Region(:coating, Offset(5.0e-3), polymer))
        end
        connections = [:a => 1, :b => 2, :c => 3, :pipe => 4]
        @test size(interior_result(
            [designs[1]], [Placement(0, -1)], [connections]; order = 1).Z) == (4, 4, 4)
        @test_throws "the body of the member cable:1:a" interior_result(
            [designs[2]], [Placement(0, -1)], [connections]; order = 1)
    end

    # Insulated cores in a common jacket, with no conductor around them, are cables of the
    # system. Each has its own earth return.
    let
        angles, names = (0, 2π / 3, 4π / 3), (:a, :b, :c)
        cores = [Stack(Terminal(name, Region(name, Circular(3.0e-3), copper)),
                     Region(Symbol(name, :_insulation), Offset(1.0e-3), polymer))
                 for name in names]
        design = build(CableDesign, "three_cores",
            Stack(
                Enclosure(Region(:fill, Circular(13.0e-3), air),
                    Tuple(Placement(8.0e-3 * cos(φ), 8.0e-3 * sin(φ)) => core
                    for (φ, core) in zip(angles, cores))),
                Region(:jacket, Offset(2.0e-3), polymer)))
        @testset "members that no conductor surrounds are cables of their own" begin
            problem = LineParametersProblem(
                build(CableSystem, [design], [Placement(0, -1)];
                    connections = [[:a => 1, :b => 2, :c => 3]], id = "interior", line_length = 1.0),
                homogeneous(rho = 100.0, eps_r = 10.0); frequencies = [50.0])
            input = LineCableModels.Engine.CoaxialInput(problem, CoaxialFormulation().options)
            @test isempty(input.members[1])
            @test isempty(input.enclosed[1])
            @test all(isempty, input.exterior_ranges)
            result = interior_result([design], [Placement(0, -1)], [[
                :a => 1, :b => 2, :c => 3]])
            apart = interior_result(
                [build(CableDesign, string(name), core)
                 for (name, core) in zip(names, cores)],
                [Placement(8.0e-3 * cos(φ), -1 + 8.0e-3 * sin(φ)) for φ in angles],
                [[name => k] for (k, name) in enumerate(names)])
            @test size(result.trace.Zg) == (3, 3, 4)
            @test result.trace.Zg == apart.trace.Zg && result.trace.Pg == apart.trace.Pg
            @test result.Z == apart.Z && result.Y == apart.Y
        end

        @testset "the buried members present mD on their centers and tube radii" begin
            system = build(CableSystem, [design], [Placement(0, -1)];
                connections = [[:a => 1, :b => 2, :c => 3]], id = "interior", line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                frequencies = [50.0, 1.0e3, 1.0e5, 1.0e6])
            input = LineCableModels.Engine.CoaxialInput(problem, CoaxialFormulation().options)
            presented = LineCableModels.Engine.domain(input, problem).mD
            deepest = last(problem.earth.layers)
            m_high = sqrt(2π * last(problem.frequencies) * LineCableModels.μ₀ *
                          deepest.mu_r / deepest.rho)
            reach = maximum([input.radius;
                             [hypot(input.x[i] - input.x[j], input.y[i] - input.y[j])
                              for i in eachindex(input.x) for j in 1:(i - 1)]])
            @test isapprox(maximum(presented), m_high * reach; rtol = 1.0e-12)
        end
    end

    # Construction 10: sector cores with no conductor around them.
    @testset "the sector cores of a cable without metal compute as cables" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = first(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        design = build(CableDesign, "three_sector_cores",
            Stack(
                Enclosure(Region(:fill, Circular(11.0e-3), air),
                    Tuple(Placement(c * cos(φ),
                              c * sin(φ),
                              φ) => Stack(
                              Terminal(name, Region(:core, core, copper)),
                              Region(:insulation, Offset(1.0e-3), polymer))
                    for (φ, name) in zip((0, 2π / 3, 4π / 3),
                        (:phase_a, :phase_b, :phase_c)))),
                Region(:jacket, Offset(3.0e-3), polymer)))
        result = interior_result([design], [Placement(0, -1)],
            [[:phase_a => 1, :phase_b => 2, :phase_c => 3]])
        @test size(result.trace.Zg) == (3, 3, 4)
        @test all(iszero, result.trace.Zin[1, 2:3, :]) &&
              all(iszero, result.trace.Pin[1, 2:3, :])
        # The earth terms between two cores are those of the earth formulas between their
        # axes. The mutual terms of Papadopoulos read the axes alone, so wires on the axes of
        # the cores have the same. Measured: 2.4e-16 for Zg and 1.4e-16 for Pg.
        earth = (earth_impedance = :papadopoulos2010, earth_admittance = :papadopoulos2010)
        cores = interior_result([design], [Placement(0, -1)],
            [[:phase_a => 1, :phase_b => 2, :phase_c => 3]]; earth...)
        wires = interior_result(
            [build(CableDesign, string(name),
                 Terminal(name, Region(name, Circular(1.0e-3), copper)),
                 Region(:insulation, Offset(1.0e-3), polymer)) for name in (:a, :b, :c)],
            [Placement(c * cos(φ), -1 + c * sin(φ)) for φ in (0, 2π / 3, 4π / 3)],
            [[:a => 1], [:b => 2], [:c => 3]]; earth...)
        for j in 1:3, i in 1:(j - 1), k in 1:4
            @test isapprox(cores.trace.Zg[i, j, k], wires.trace.Zg[i, j, k]; rtol = 1.0e-15)
            @test isapprox(cores.trace.Pg[i, j, k], wires.trace.Pg[i, j, k]; rtol = 1.0e-15)
        end
    end

    # A cable of two insulated wires in a sheath is a member of a pipe, beside a coaxial cable.
    # The sheath shields the wires completely from the potentials outside it. Measured: 4.4e-16
    # against the cable alone at order 20. The loops of the wires with their sheath have the
    # impedances of the cable alone. Measured: 2.8e-16 at order 20.
    @testset "a member with members of its own computes at every order" begin
        wires = [Placement(x,
                     0.0) => Stack(Terminal(name, Region(name, Circular(2.0e-3), copper)),
                     Region(Symbol(name, :_insulation), Offset(1.0e-3), polymer))
                 for (x, name) in ((3.5e-3, :w1), (-3.5e-3, :w2))]
        inner = Stack(
            Enclosure(Region(:inner_fill, Circular(8.0e-3), polymer),
                Tuple(wires)),
            Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
            Region(:inner_jacket, Offset(1.0e-3), polymer))
        b = Stack(Terminal(:b, Region(:b, Circular(6.0e-3), copper)),
            Region(:b_insulation, Offset(3.0e-3), polymer),
            Terminal(:b_screen, Region(:b_screen, Offset(1.0e-3), copper)),
            Region(:b_jacket, Offset(2.0e-3), polymer))
        nested = piped_design("nested",
            [Placement(-14.0e-3, 0.0) => inner, Placement(15.0e-3, 0.0) => b], air, steel,
            polymer)
        connections = [
            :w1 => 1, :w2 => 2, :sheath => 3, :b => 4, :b_screen => 5, :pipe => 6]
        @test_logs interior_result([nested], [Placement(0, -1)], [connections])
        result = @test_logs (:warn,
            "the coaxial formulation computes the impedances and potentials above order 0 of the interior of cable:1:sheath as shielded by that conductor from the interior around it: the field that crosses that conductor is left out") interior_result(
            [nested], [Placement(0, -1)], [connections]; order = 20)
        alone = interior_result([build(CableDesign, "alone", inner)], [Placement(0, -1)],
            [[:w1 => 1, :w2 => 2, :sheath => 3]]; order = 20)
        for k in 1:4
            @test isapprox(looped(result.trace.Pin[:, :, k], 3, 1:2),
                looped(alone.trace.Pin[:, :, k], 3, 1:2); rtol = 1.0e-15)
            @test isapprox(looped(result.trace.Zin[:, :, k], 3, 1:2),
                looped(alone.trace.Zin[:, :, k], 3, 1:2); rtol = 1.0e-15)
        end
        problem = LineParametersProblem(
            build(CableSystem, [nested], [Placement(0, -1)]; connections = [connections],
                id = "nested", line_length = 1.0), homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [50.0])
        input = LineCableModels.Engine.CoaxialInput(problem, CoaxialFormulation().options)
        @test input.enclosed == [1:6, 1:3, 1:1, 2:2, 4:5]
        @test input.exterior_ranges == [1:0, 7:7, 3:3, 3:3, 7:7]
        @test input.members == [[2, 5], [3, 4], Int[], Int[], Int[]]
        @test input.stacks == [6:6, 3:3, 1:1, 2:2, 4:5]
    end

    # A pipe-type cable of three cores is a member of a larger pipe, off its axis. Inside
    # its own pipe the cable is the cable alone. From its outer surface outward, that pipe
    # is the same tube with a filler in its bore. A conductor inside the inner pipe has the
    # terms of the cable alone, with the tube's own term in place of the pipe's. Measured as
    # the largest entry: 2.4e-16 for Z and 6.4e-15 for the inverse of Y at order 0, 2.1e-16
    # and 1.2e-14 at order 20.
    @testset "a pipe inside a pipe is the inner cable alone and its pipe as a tube" begin
        phase = Terminal(:core,
            Stack(core(copper; r = 2.0e-3), insulation(polymer; t = 1.0e-3)))
        wall = (Terminal(:inner_pipe, sheath(steel; t = 1.0e-3, tag = :inner_pipe)),
            jacket(polymer; t = 1.0e-3, tag = :inner_jacket))
        inner = Assembly(
            duct(oil; shape = Circular(8.0e-3), tag = :inner_fill,
                components = cores(phase; r = 3.6e-3, names = (:a, :b, :c))), wall...)
        tube = Stack(filler(oil; shape = Circular(8.0e-3)), wall...)
        place, at = Placement(12.0e-3, 5.0e-3), [Placement(0, -1)]
        shielded = (:warn,
            "the coaxial formulation computes the impedances and potentials above order 0 of the interior of cable:1:inner_pipe as shielded by that conductor from the interior around it: the field that crosses that conductor is left out")
        # Under a shunt of order 20 and impedances of order 0, the warning states that the
        # formulation computes the potentials alone above order 0.
        system = build(CableSystem,
            [piped_design("nested", [place => inner], air, steel, polymer)], at;
            connections = [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4, :pipe => 5]], id = "interior",
            line_length = 1.0)
        @test_logs (:warn,
            "the coaxial formulation computes the potentials above order 0 of the interior of cable:1:inner_pipe as shielded by that conductor from the interior around it: the field that crosses that conductor is left out") compute(
            LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                frequencies = [50.0]),
            CoaxialFormulation(; shunt = :series => (order = 20,)))
        for (order, logs) in ((0, ()), (20, (shielded,)))
            nested = @test_logs logs... interior_result(
                [piped_design("nested", [place => inner], air, steel, polymer)], at,
                [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4, :pipe => 5]]; order)
            alone = interior_result([build(CableDesign, "alone", inner)], at,
                [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4]]; order)
            hollow = interior_result(
                [piped_design("hollow", [place => tube], air, steel, polymer)], at,
                [[:inner_pipe => 1, :pipe => 2]]; order)
            @test size(nested.Z) == (5, 5, 4)
            for (N, A, H) in ((nested.Z, alone.Z, hollow.Z),
                map(result -> stack(inv, eachslice(result.Y; dims = 3)),
                    (nested, alone, hollow)))
                @test N[1:4, 1:4, :] ≈ A .- A[4:4, 4:4, :] .+ H[1:1, 1:1, :] rtol = 1.0e-12
                @test N[1:4, 5:5, :] ≈ repeat(H[1:1, 2:2, :], 4) rtol = 1.0e-12
                @test N[5, 5, :] ≈ H[2, 2, :] rtol = 1.0e-12
            end
        end
    end

    # A formula of order 0 alone serves an interior at order 0. It has no option `order`, and
    # the impedances take one order for the surfaces and the layers.
    @testset "the members above order 0 need surfaces at every order" begin
        problem = Dict(REFERENCES)["three_cores_steel_pipe"]
        @test size(compute(problem, CoaxialFormulation(internal_impedance = :wedepohl1973)).Z) ==
              (4, 4, 101)
        @test_throws ArgumentError CoaxialFormulation(
            internal_impedance = :wedepohl1973 => (order = 1,))
        @test_throws ArgumentError(
            "the internal-impedance formula :wedepohl1973 has order 0 and the insulation-impedance formula :ametani1980 has order 1; the impedances of an interior take the surfaces and the layers at one order") CoaxialFormulation(
            internal_impedance = :wedepohl1973, insulation_impedance = :ametani1980 => (order = 1,))
        @test_throws ArgumentError CoaxialFormulation(
            internal_impedance = :schelkunoff1934 => (order = 20,))
        # The potentials do not read the surfaces of the conductors.
        @test size(compute(problem,
            CoaxialFormulation(internal_impedance = :wedepohl1973,
                shunt = :series => (order = 20,))).Z) == (4, 4, 101)
        for (slot, id) in (:internal_impedance => :schelkunoff1934,
            :insulation_impedance => :ametani1980, :shunt => :series)
            @test_throws DomainError CoaxialFormulation(; slot => id => (order = -1,))
        end
    end

    # Every formula with a form at an order takes the option, and no other does.
    @testset "the option order agrees with the formula callables" begin
        for (family, signature) in (
            (LineCableModels.Engine.InternalImpedance,
                Tuple{Int, Float64, Float64, ComplexF64, ComplexF64}),
            (LineCableModels.Engine.InsulationImpedance,
                Tuple{Int, Float64, Float64, ComplexF64, ComplexF64}),
            (LineCableModels.Engine.Shunt,
                Tuple{Int, Float64, Float64, ComplexF64, ComplexF64}))
            for id in family.FORMULAS
                f = family.Formula(Val(id))
                @test hasproperty(f.options, :order) == hasmethod(f, signature)
            end
        end
    end

    # The orders enter the interior of a bore alone. Separate cables compute alike at every
    # order, since the earth formulas take each cable as a current on its axis.
    @testset "separate cables compute alike at every order" begin
        problem = first(REFERENCES)[2]
        @test_logs compute(problem, CoaxialFormulation(internal_impedance = :wedepohl1973))
        base = compute(problem, CoaxialFormulation())
        for order in (1, 20)
            result = @test_logs compute(problem,
                CoaxialFormulation(internal_impedance = :schelkunoff1934 => (; order),
                    insulation_impedance = :ametani1980 => (; order),
                    shunt = :series => (; order)))
            @test result.Z == base.Z && result.Y == base.Y
        end
    end
end
