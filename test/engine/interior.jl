# The interiors of the coaxial formulation: the members in the bore of a conductor, at the
# harmonic orders that the option order keeps. Each bound comes from a measurement on Julia
# 1.12.7 with one thread.
using SpecialFunctions: besselkx
using LineCableModels: resolve

# A design of members in the fill of a steel pipe, with the pipe's coating. Each member is a
# part with the place of its origin.
function piped_design(id, members, fill, steel, coating)
    bore = Enclosure(:fill, Circular(30.0e-3), fill,
        [resolve(place, member) for (place, member) in members])
    pipe = Terminal(:pipe, Solid(:pipe, offset(bore, 3.0e-3), steel))
    return build(CableDesign, id, bore, pipe,
        Solid(:coating, offset(pipe, 2.0e-3), coating))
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

    # A sub-cable whose fill and jacket are of the pipe's own air has no surface in it, and gives
    # the pipe matrices of its wires declared directly.
    @testset "a sub-cable before a core gives the pipe matrices of its wires declared directly" begin
        wires = map((:w1, :w2)) do name
            metal = Terminal(name, Solid(name, Circular(1.5e-3), copper))
            Group(metal,
                Solid(Symbol(name, :_insulation), offset(metal, 0.5e-3), polymer))
        end
        bundle = Enclosure(:t_fill, Circular(6.0e-3), air,
            [resolve(Placement(3.0e-3, 0.0), wires[1]),
                resolve(Placement(-3.0e-3, 0.0), wires[2])])
        cable = Group(bundle, Solid(:t_jacket, offset(bundle, 1.0e-3), air))
        metal = Terminal(:core, Solid(:core, Circular(6.0e-3), copper))
        core = Group(metal, Solid(:core_insulation, offset(metal, 2.0e-3), polymer))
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

    # The same in a jacket without metal.
    @testset "a sub-cable before a core in a jacket gives the matrices of its wires declared directly" begin
        wires = map((:w1, :w2)) do name
            metal = Terminal(name, Solid(name, Circular(1.5e-3), copper))
            Group(metal,
                Solid(Symbol(name, :_insulation), offset(metal, 0.5e-3), polymer))
        end
        bundle = Enclosure(:t_fill, Circular(6.0e-3), air,
            [resolve(Placement(3.0e-3, 0.0), wires[1]),
                resolve(Placement(-3.0e-3, 0.0), wires[2])])
        cable = Group(bundle, Solid(:t_jacket, offset(bundle, 1.0e-3), air))
        metal = Terminal(:core, Solid(:core, Circular(6.0e-3), copper))
        core = Group(metal, Solid(:core_insulation, offset(metal, 2.0e-3), polymer))
        members = ([Placement(-12.0e-3, 0.0) => cable,
                Placement(14.0e-3, 0.0) => core],
            [Placement(-9.0e-3, 0.0) => wires[1],
                Placement(-15.0e-3, 0.0) => wires[2],
                Placement(14.0e-3, 0.0) => core])
        designs = map(members) do rows
            room = Enclosure(:fill, Circular(30.0e-3), air,
                [resolve(place, member) for (place, member) in rows])
            build(CableDesign, "jacketed",
                Group(room, Solid(:jacket, offset(room, 2.0e-3), polymer)))
        end
        for order in (0, 20)
            results = [interior_result([design], [Placement(0, -1)],
                           [[:w1 => 1, :w2 => 2, :core => 3]]; order) for design in designs]
            @test size(results[1].trace.Zg) == (3, 3, 4)
            @test isapprox(results[1].Z, results[2].Z; rtol = 1.0e-15)
            @test isapprox(results[1].Y, results[2].Y; rtol = 1.0e-15)
        end
    end

    # A core of radius `a` lies at `b` from the axis of a bore of radius `c`, in one dielectric.
    # Its coefficient is `acosh((a^2 + c^2 - b^2) / (2a * c)) / (2π * ε)`, and its insulation
    # has the filler's medium. Measured: 4.4e-16 at 12 mm and order 20, 6.0e-15 at 17 mm and
    # order 40.
    @testset "the potential of a member off its bore's axis is exact" begin
        metal = Terminal(:a, Solid(:a, Circular(10.0e-3), copper))
        core = Group(metal, Solid(:a_insulation, offset(metal, 1.0e-3), polymer))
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
        metal = Terminal(:a, Solid(:a, Circular(10.0e-3), copper))
        main = Solid(:a_insulation, offset(metal, 2.0e-3), polymer)
        room = Solid(:fill, offset(main, 18.0e-3), air)
        pipe = Terminal(:pipe, Solid(:pipe, offset(room, 3.0e-3), steel))
        concentric = build(CableDesign, "axis", metal, main, room, pipe,
            Solid(:coating, offset(pipe, 2.0e-3), polymer))
        expected = interior_result([concentric], [Placement(0, -1)], [single])
        core = Group(metal, main)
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
            members = map(((14.0e-3, :a), (-14.0e-3, :b))) do (x, name)
                metal = Terminal(name, Solid(name, Circular(8.0e-3), copper))
                main = Solid(Symbol(name, :_insulation), offset(metal, 3.0e-3), paper)
                Placement(x,
                    0.0) => Group(metal, main,
                    (jacketed ?
                     (Solid(Symbol(name, :_jacket), offset(main, 2.0e-3), oil),) :
                     ())...)
            end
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
        layered,
        solid = map(((8.0e-3, :_jacket, 4.0e-3, perfect),
            (12.0e-3, :_film, 1.0e-6, oil))) do (r, layer, t, medium)
            map(((13.0e-3, :a), (-13.0e-3, :b))) do (x, name)
                metal = Terminal(name, Solid(name, Circular(r), copper))
                Placement(x, 0.0) => Group(metal,
                    Solid(Symbol(name, layer), offset(metal, t), medium))
            end
        end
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
        input = coaxial_input(problem).data
        tubes = getproperty.(conductors(input), :material)
        centers = [complex(position...)
                   for position in LineCableModels.centroid.(only(input.members).members)]
        c = conductors(input)[4].r_in
        for (k, f) in enumerate(problem.frequencies)
            s = im * (2π * f)
            ŷ = [LineCableModels.admittivity(tube.electric.ρ, tube.electric.εᵣ, s)
                 for tube in tubes]
            bore = schelkunoff(c, conductors(input)[4].r_ex, ŷ[4],
                s * (LineCableModels.μ₀ * tubes[4].electric.μᵣ)).inner
            expected = [bore + (i == j ?
                         schelkunoff(0.0, conductors(input)[i].r_ex, ŷ[i],
                            s * (LineCableModels.μ₀ * tubes[i].electric.μᵣ)).outer +
                         s * LineCableModels.μ₀ / 2π * log(c / conductors(input)[i].r_ex) :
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
        members = map(d, (:a, :b)) do z, name
            metal = Terminal(name, Solid(name, Circular(1.0e-3), wire))
            resolve(Placement(reim(z)...),
                Group(metal,
                    Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), polymer)))
        end
        room = Enclosure(:fill, Circular(c), air, collect(members))
        pipe = Terminal(:pipe, Solid(:pipe, offset(room, 100.0e-3), steel))
        design = build(CableDesign, "thick", room, pipe,
            Solid(:coating, offset(pipe, 2.0e-3), polymer))
        result = interior_result(
            [design], [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]; order)
        # The sums stop at the order of the computation.
        C = [real((d[1] * conj(d[2]) / c^2)^n) for n in 1:order]
        Q = log(c / abs(d[1] - d[2])) - sum(C[n] / n for n in 1:order)
        for (k, f) in enumerate(result.frequencies)
            s = im * (2π * f)
            x = c * sqrt(s * LineCableModels.μ₀ * steel.electric.μᵣ *
                     LineCableModels.admittivity(steel.electric.ρ, steel.electric.εᵣ, s))
            expected = s * LineCableModels.μ₀ / 2π *
                       (steel.electric.μᵣ * besselkx(0, x) / (x * besselkx(1, x)) + Q +
                        2 * steel.electric.μᵣ *
                        sum(C[n] / (n * (1 + steel.electric.μᵣ) +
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
        @test_throws "the expansions about their axes diverge above order 0; `order = 0` in the shunt formula computes them" compute(
            problem, CoaxialFormulation(shunt = :series => (order = 1,)))
    end

    # A bare member in contact with its bore, or with another bare member, is metal of two
    # terminals in contact. The potential coefficient between the two is zero there, and the
    # images of the contact do not converge to it. Order 0 computes the cable.
    @testset "a bare member in contact with metal is refused above order 0" begin
        wires = [Group(Terminal(name, Solid(name, Circular(5.0e-3), copper)))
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
        @test_throws ArgumentError("the conductor cable:1:a, of radius 0.005 m at 0.025 m from the axis, touches its bore cable:1:pipe, of inner radius 0.03 m: the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula computes them") interior_result(
            [on_bore], [Placement(0, -1)], [single]; order = 20)
        @test_throws ArgumentError("the conductor cable:1:a, of radius 0.005 m, touches the conductor cable:1:b, of radius 0.005 m, at 0.01 m between their axes in the interior of cable:1:pipe: the expansions about their axes diverge above order 0; `order = 0` in the insulation-impedance formula computes them") interior_result(
            [on_member], [Placement(0, -1)], [[:a => 1, :b => 2, :pipe => 3]]; order = 20)
    end

    # Paper insulations in oil touch each other: their bodies touch, and the cable computes.
    @testset "members whose bodies touch compute" begin
        d = 2 * 28.0e-3 / sqrt(3)
        members = map([:a, :b, :c], [0.0, 2π / 3, 4π / 3]) do name, θ
            metal = Terminal(name, Solid(name, Circular(19.5e-3), copper))
            resolve(Placement(d * cos(θ), d * sin(θ)),
                Group(metal,
                    Solid(Symbol(name, :_insulation), offset(metal, 8.5e-3), paper)))
        end
        room = Enclosure(:fill, Circular(62.0e-3), oil, members)
        pipe = Terminal(:pipe, Solid(:pipe, offset(room, 3.0e-3), steel))
        design = build(CableDesign, "touching", room, pipe,
            Solid(:coating, offset(pipe, 5.0e-3), polymer))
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
        c = real(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        designs = map((paper, oil)) do filler
            members = map([0, 2π / 3, 4π / 3], [:a, :b, :c]) do φ, name
                metal = Terminal(name, Solid(:core, core, copper))
                resolve(Placement(7.0e-3 * cos(φ), 7.0e-3 * sin(φ), φ),
                    Group(metal, Solid(:insulation, offset(metal, 0.7e-3), paper)))
            end
            room = Enclosure(:fill, Tubular(0.3e-3, 25.0e-3), filler, members)
            pipe = Terminal(:pipe, Solid(:pipe, offset(room, 3.0e-3), steel))
            build(CableDesign, "sectors", Solid(:center, Circular(0.3e-3), filler),
                room, pipe, Solid(:coating, offset(pipe, 5.0e-3), polymer))
        end
        connections = [:a => 1, :b => 2, :c => 3, :pipe => 4]
        @test size(interior_result(
            [designs[1]], [Placement(0, -1)], [connections]; order = 1).Z) == (4, 4, 4)
        @test_throws "the body of the member cable:1:a" interior_result(
            [designs[2]], [Placement(0, -1)], [connections]; order = 1)
    end

    # Insulated cores in a common jacket, with no conductor around them, are the members of one
    # cable, and the earth begins at the outer surface of that cable. Up to be00c7e57 each core
    # was a cable of its own in the earth.
    let
        angles, names = (0, 2π / 3, 4π / 3), (:a, :b, :c)
        cores = map(names) do name
            metal = Terminal(name, Solid(name, Circular(3.0e-3), copper))
            Group(metal,
                Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), polymer))
        end
        room = Enclosure(:fill, Circular(13.0e-3), air,
            [resolve(Placement(8.0e-3 * cos(φ), 8.0e-3 * sin(φ)), core)
             for (φ, core) in zip(angles, cores)])
        design = build(CableDesign, "three_cores",
            Group(room, Solid(:jacket, offset(room, 2.0e-3), polymer)))
        @testset "members that no conductor surrounds have the earth return of their cable" begin
            problem = LineParametersProblem(
                build(CableSystem, [design], [Placement(0, -1)];
                    connections = [[:a => 1, :b => 2, :c => 3]], id = "interior", line_length = 1.0),
                homogeneous(rho = 100.0, eps_r = 10.0); frequencies = [50.0])
            (; data, cables, metals) = coaxial_input(problem)
            @test length.(data.members) == [3]
            @test only(cables).radius ≈ 15.0e-3 &&
                  getproperty.(metals, :radius) ≈ fill(4.0e-3, 3)
            result = interior_result([design], [Placement(0, -1)], [[
                :a => 1, :b => 2, :c => 3]])
            apart = interior_result(
                [build(CableDesign, string(name), core)
                 for (name, core) in zip(names, cores)],
                [Placement(8.0e-3 * cos(φ), -1 + 8.0e-3 * sin(φ)) for φ in angles],
                [[name => k] for (k, name) in enumerate(names)])
            # One wire in insulation out to the outer radius of the cable.
            metal = Terminal(:wire, Solid(:wire, Circular(3.0e-3), copper))
            alone = interior_result(
                [build(CableDesign, "alone", metal,
                    Solid(:insulation, offset(metal, 12.0e-3), polymer))],
                [Placement(0, -1)], [[:wire => 1]])
            @test size(result.trace.Zg) == (3, 3, 4) && size(result.trace.Pg) == (1, 1, 4)
            @test all(result.trace.Zg .== alone.trace.Zg)
            @test result.trace.Pg == alone.trace.Pg
            # Laid apart, the cores have earth where the cable has its filler and its jacket. The
            # difference is 1.1e-6 at 50 Hz and 2.0e-4 at 1 MHz.
            for (k, bound) in ((1, 1.0e-5), (4, 1.0e-3))
                @test result.Z[:, :, k] ≈ apart.Z[:, :, k] rtol = bound
            end
        end

        # The distances between the cores of one cable are in its interior, and the earth formulas
        # do not take them.
        @testset "the buried cables present mD on their radii and the distances between their cores" begin
            system = build(CableSystem, [design, design],
                [Placement(-0.02, -1), Placement(0.02, -1)];
                connections = [[:a => 1, :b => 2, :c => 3], [:a => 4, :b => 5, :c => 6]],
                id = "interior", line_length = 1.0)
            problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                frequencies = [50.0, 1.0e3, 1.0e5, 1.0e6])
            input = coaxial_input(problem)
            (; metals) = input
            presented = LineCableModels.Engine.domain(input, problem).mD
            deepest = last(problem.earth.layers).electric
            m_low,
            m_high = (sqrt(2π * f * LineCableModels.μ₀ * deepest.μᵣ / deepest.ρ)
            for f in extrema(problem.frequencies))
            reach = maximum(hypot(metals[i].x - metals[j].x, metals[i].y - metals[j].y)
            for i in 1:3, j in 4:6)
            @test isapprox(maximum(presented), m_high * reach; rtol = 1.0e-12)
            @test isapprox(minimum(presented), m_low * 15.0e-3; rtol = 1.0e-12)
        end
    end

    # Construction 10: sector cores with no conductor around them. The terms between two cores are
    # those of the air and of the jacket, from the distance between their axes to the outer
    # radius of the cable. The equal circles of two sectors overlap, so an order above 0 is
    # refused, as it is with a screen around the sectors.
    @testset "the sector cores of a cable without metal compute at order 0" begin
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
        c = real(LineCableModels.centroid(sector))
        core = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(-c, 0))
        room = Enclosure(:fill, Circular(11.0e-3), air,
            map([0, 2π / 3, 4π / 3], [:phase_a, :phase_b, :phase_c]) do φ, name
                metal = Terminal(name, Solid(:core, core, copper))
                resolve(Placement(c * cos(φ), c * sin(φ), φ),
                    Group(metal, Solid(:insulation, offset(metal, 1.0e-3), polymer)))
            end)
        design = build(CableDesign, "three_sector_cores",
            Group(room, Solid(:jacket, offset(room, 3.0e-3), polymer)))
        result = interior_result([design], [Placement(0, -1)],
            [[:phase_a => 1, :phase_b => 2, :phase_c => 3]])
        @test size(result.trace.Zg) == (3, 3, 4)
        coefficient(material) = 1 / (2π * LineCableModels.ε₀ * material.electric.εᵣ)
        P = coefficient(air) * log(11.0e-3 / (sqrt(3) * c)) +
            coefficient(polymer) * log(14 / 11)
        for (k, f) in enumerate((50.0, 1.0e3, 1.0e5, 1.0e6))
            Z = im * f * LineCableModels.μ₀ * log(14.0e-3 / (sqrt(3) * c))
            @test all(z -> isapprox(z, Z; rtol = 1.0e-12), result.trace.Zin[1, 2:3, k])
            @test all(p -> isapprox(p, P; rtol = 1.0e-9), result.trace.Pin[1, 2:3, k])
        end
        @test_throws "the body of the member cable:1:phase_a" interior_result(
            [design], [Placement(0, -1)],
            [[:phase_a => 1, :phase_b => 2, :phase_c => 3]]; order = 1)
    end

    # A three-core cable without metal around its cores, 1 m deep: cores of 2 mm radius, each in
    # 1 mm of PVC, in a filler and a jacket of PVC of 8.8 mm radius. Up to be00c7e57 each core
    # was alone in the earth. The capacitance to positive-sequence voltages was 686 pF/m, for
    # 354.6 pF/m in a finite element solution, and the cable had two capacitances in a duct, one
    # for each way to declare it there.
    let
        pvc = Material(:insulator, 1.0e14, 5.0)
        round_cable = function (names)
            wires = map(names, (0, 2π / 3, 4π / 3)) do name, φ
                metal = Terminal(name, Solid(name, Circular(2.0e-3), copper))
                resolve(Placement(3.5e-3 * cos(φ), 3.5e-3 * sin(φ)),
                    Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), pvc)))
            end
            room = Enclosure(:filler, Circular(7.0e-3), pvc, collect(wires))
            return Group(room, Solid(:jacket, offset(room, 1.8e-3), pvc))
        end
        names = (:a, :b, :c)
        cable = round_cable(names)
        design = build(CableDesign, "three_cores", cable)

        # The finite element solution has 284.099 pF/m on the diagonal and -70.545 pF/m between
        # two cores.
        @testset "a cable without metal has the capacitance of its filler and its jacket" begin
            result = interior_result([design], [Placement(0, -1)],
                [[:a => 1, :b => 2, :c => 3]]; order = 10)
            C = imag.(result.Y[:, :, 1]) ./ (2π * 50.0)
            @test C[1, 1] ≈ 284.099e-12 rtol = 1.0e-4
            @test C[1, 2] ≈ -70.545e-12 rtol = 1.0e-4
        end

        @testset "a cable without metal is the same in a duct as its part and as its layers" begin
            wall(room) = Terminal(:pipe, Solid(:pipe, offset(room, 2.0e-3), steel))
            around = Solid(:room, offset(cable, 1.2e-3), air)
            room = Enclosure(:room, Circular(10.0e-3), air, [cable])
            designs = [build(CableDesign, "layers", cable, around, wall(around)),
                build(CableDesign, "part", room, wall(room))]
            for order in (0, 10)
                layers,
                part = (interior_result([duct], [Placement(0, -1)],
                            [[:a => 1, :b => 2, :c => 3, :pipe => 4]]; order)
                for duct in designs)
                @test layers.Z ≈ part.Z rtol = 1.0e-12
                @test layers.Y ≈ part.Y rtol = 1.0e-12
            end
        end

        # A cable of two three-core cables in one PVC sheath, whose filler is the PVC of their
        # jackets. No surface bounds the two cables there, so the sheath has six cores. A user who
        # enters the six cores gets the `Y` and the `Z` of one who enters the two cables.
        @testset "two cables in a sheath of their own jackets are its six cores" begin
            others = (:d, :e, :f)
            wires(x, names) =
                map(names, (0, 2π / 3, 4π / 3)) do name, φ
                    metal = Terminal(name, Solid(name, Circular(2.0e-3), copper))
                    resolve(Placement(x + 3.5e-3 * cos(φ), 3.5e-3 * sin(φ)),
                        Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), pvc)))
                end
            pair = [resolve(Placement(-9.0e-3, 0.0), cable),
                resolve(Placement(9.0e-3, 0.0), round_cable(others))]
            cores = [wires(-9.0e-3, names)..., wires(9.0e-3, others)...]
            connections = [[name => k for (k, name) in enumerate((names..., others...))]]
            for order in (0, 10)
                cables,
                single = map((pair, cores)) do parts
                    room = Enclosure(:room, Circular(19.0e-3), pvc, parts)
                    sheathed = build(CableDesign, "sheathed", room,
                        Solid(:sheath, offset(room, 2.0e-3), pvc))
                    interior_result([sheathed], [Placement(0, -1)], connections; order)
                end
                @test cables.Z ≈ single.Z rtol = 1.0e-14
                @test cables.Y ≈ single.Y rtol = 1.0e-14
            end
        end

        # The currents of one cable induce in the cores of another, 20 mm away, what they would
        # without the fillers and the jackets, because these do not change the magnetic field.
        # With the currents of each cable on its axis, in place of its cores, these entries would
        # be 2.6 % away from the finite element solution. Balanced currents would induce nothing.
        @testset "the cores of two cables without metal couple from their own places" begin
            others = (:d, :e, :f)
            places = [Placement(-10.0e-3, -1.0), Placement(10.0e-3, -1.0)]
            connections = [[:a => 1, :b => 2, :c => 3], [:d => 4, :e => 5, :f => 6]]
            pair = [design, build(CableDesign, "others", round_cable(others))]
            wires = [build(CableDesign, string(name),
                         Terminal(name, Solid(name, Circular(2.0e-3), copper)),
                         Solid(:insulation, offset(Circular(2.0e-3), 1.0e-3), pvc))
                     for name in (names..., others...)]
            apart = interior_result(wires,
                [Placement(at.x + 3.5e-3 * cos(φ), at.y + 3.5e-3 * sin(φ))
                 for at in places for φ in (0, 2π / 3, 4π / 3)],
                [[name => k] for (k, name) in enumerate((names..., others...))])
            for order in (0, 10)
                result = interior_result(pair, places, connections; order)
                @test result.Z[1:3, 4:6, :] ≈ apart.Z[1:3, 4:6, :] rtol = 1.0e-12
            end
        end

        # The charges of a cable lie on its axis for the other cable, because its cores screen
        # each other. With the charge of each core at its own place, as its current is for `Z`,
        # the capacitance between the cores a and d of these two cables was 65 pF/m at order 0 in
        # the duct, where no capacitance between two conductors is positive. In the air, that of
        # the core a was 293 pF/m at order 12, for 199 pF/m in the converged solution of a wide
        # duct. At the orders 1 to 4, the truncated series leaves up to 1.8 pF/m between two cores
        # in the duct.
        @testset "the charges of a cable without metal lie on its axis for the cable beside it" begin
            others = round_cable((:d, :e, :f))
            room = Enclosure(:room, Circular(20.0e-3), air,
                [resolve(Placement(-9.5e-3, 0.0), cable),
                    resolve(Placement(9.5e-3, 0.0), others)])
            wall = Terminal(:pipe, Solid(:pipe, offset(room, 2.0e-3), steel))
            connection = [:a => 1, :b => 2, :c => 3, :d => 4, :e => 5, :f => 6, :pipe => 7]
            overhead = [Placement(-10.0e-3, 0.5), Placement(10.0e-3, 0.5)]
            for order in (0, 12)
                duct = interior_result(
                    [build(CableDesign, "duct", room, wall)], [Placement(0, -1)], [connection]; order)
                lines = interior_result(
                    [design, build(CableDesign, "others", others)], overhead,
                    [connection[1:3], connection[4:6]]; order)
                for result in (duct, lines)
                    C = imag.(result.Y[1:6, 1:6, 1]) ./ (2π * 50.0)
                    @test all(C[i, j] < 0 for i in 1:6, j in 1:6 if i != j)
                end
                order == 12 &&
                    @test imag(lines.Y[1, 1, 1]) / (2π * 50.0) ≈ 199.3e-12 rtol = 0.06
            end
        end
    end

    # A single-core cable with a screen, on the axis of a plastic duct filled with air. The air and
    # the duct are entered as two layers around the cable, or the cable as a part of the duct.
    # Neither has metal around the screen, so the screen is the outermost metal for the earth in
    # both, and the two have one `Z` and one `Y`.
    @testset "a screened cable is the same in a plastic duct as its part and as its layers" begin
        metal = Terminal(:core, Solid(:core, Circular(8.0e-3), copper))
        layer = Solid(:insulation, offset(metal, 5.0e-3), polymer)
        shield = Terminal(:screen, Solid(:screen, offset(layer, 0.5e-3), copper))
        cable = Group(metal, layer, shield, Solid(:jacket, offset(shield, 2.0e-3), polymer))
        around = Solid(:room, offset(cable, 10.0e-3), air)
        room = Enclosure(:room, Circular(25.5e-3), air, [cable])
        layers = build(CableDesign, "layers", cable, around,
            Solid(:duct, offset(around, 3.0e-3), polymer))
        part = build(CableDesign, "part", room, Solid(:duct, offset(room, 3.0e-3), polymer))
        for order in (0, 10)
            a,
            b = (interior_result([design], [Placement(0, -1)],
                     [[:core => 1, :screen => 2]]; order) for design in (layers, part))
            @test a.Z ≈ b.Z rtol = 1.0e-14
            @test a.Y ≈ b.Y rtol = 1.0e-14
        end
    end

    # Two flat cables of two cores lie on each other in a steel pipe. The circle around a flat
    # jacket reaches into the other cable. The jackets change the electric field and not the
    # magnetic one. The orders above 0 are refused for `Y` alone.
    @testset "a jacket limits the orders of the potentials and not those of the impedances" begin
        flat = function (names, y)
            wires = map(names, (-3.5e-3, 3.5e-3)) do name, x
                metal = Terminal(name, Solid(name, Circular(2.0e-3), copper))
                resolve(Placement(x, 0.0),
                    Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), paper)))
            end
            room = Enclosure(:filler, Rectangular(14.0e-3, 7.0e-3), polymer, collect(wires))
            return Placement(0.0, y) => Group(room, Solid(:jacket, offset(room, 1.0e-3), polymer))
        end
        design = piped_design(
            "flat", [flat((:a, :b), 5.0e-3), flat((:c, :d), -5.0e-3)], air,
            steel, polymer)
        connections = [[:a => 1, :b => 2, :c => 3, :d => 4, :pipe => 5]]
        shunt(order) = interior_result(
            [design], [Placement(0, -1)], connections; order = 10,
            shunt = :series => (; order))
        @test size(shunt(0).Z) == (5, 5, 4)
        @test_throws "`order = 0` in the shunt formula computes them" shunt(10)
    end

    # A cable of two insulated wires in a sheath is a member of a pipe, beside a coaxial cable.
    # The sheath shields the wires completely from the potentials outside it. Measured: 4.4e-16
    # against the cable alone at order 20. The loops of the wires with their sheath have the
    # impedances of the cable alone. Measured: 2.8e-16 at order 20.
    @testset "a member with members of its own computes at every order" begin
        wires = map([(3.5e-3, :w1), (-3.5e-3, :w2)]) do (x, name)
            metal = Terminal(name, Solid(name, Circular(2.0e-3), copper))
            resolve(Placement(x, 0.0),
                Group(metal,
                    Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), polymer)))
        end
        bundle = Enclosure(:inner_fill, Circular(8.0e-3), polymer, wires)
        shield = Terminal(:sheath, Solid(:sheath, offset(bundle, 1.0e-3), copper))
        inner = Group(bundle, shield,
            Solid(:inner_jacket, offset(shield, 1.0e-3), polymer))
        metal = Terminal(:b, Solid(:b, Circular(6.0e-3), copper))
        main = Solid(:b_insulation, offset(metal, 3.0e-3), polymer)
        earthed = Terminal(:b_screen, Solid(:b_screen, offset(main, 1.0e-3), copper))
        b = Group(metal, main, earthed,
            Solid(:b_jacket, offset(earthed, 2.0e-3), polymer))
        nested = piped_design("nested",
            [Placement(-14.0e-3, 0.0) => inner, Placement(15.0e-3, 0.0) => b], air, steel,
            polymer)
        connections = [
            :w1 => 1, :w2 => 2, :sheath => 3, :b => 4, :b_screen => 5, :pipe => 6]
        @test_logs interior_result([nested], [Placement(0, -1)], [connections])
        result = @test_logs (:warn,
            "the coaxial formulation computes the impedances above order 0 of the interior of cable:1:sheath as shielded by that conductor from the interior around it: the field that crosses that conductor is left out") interior_result(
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
        cable = only(coaxial_input(problem).data.members)
        @test length(cable) == 6 && length.(cable.members) == [3, 2]
        @test length.(first(cable.members).members) == [1, 1]
        @test isempty(last(cable.members).members)
    end

    # A pipe-type cable of three cores is a member of a larger pipe, off its axis. Inside
    # its own pipe the cable is the cable alone. From its outer surface outward, that pipe
    # is the same tube with a filler in its bore. A conductor inside the inner pipe has the
    # terms of the cable alone, with the tube's own term in place of the pipe's. Measured as
    # the largest entry: 2.4e-16 for Z and 6.4e-15 for the inverse of Y at order 0, 2.1e-16
    # and 1.2e-14 at order 20.
    @testset "a pipe inside a pipe is the inner cable alone and its pipe as a tube" begin
        phases = map((:a, :b, :c)) do name
            metal = core(copper; r = 2.0e-3)
            Group(Terminal(name, metal), insulation(metal, polymer; t = 1.0e-3))
        end
        bundle = duct(oil; shape = Circular(8.0e-3), tag = :inner_fill,
            components = cores(phases; r = 3.6e-3))
        pipe = Terminal(:inner_pipe, sheath(bundle, steel; t = 1.0e-3, tag = :inner_pipe))
        wall = (pipe, jacket(pipe, polymer; t = 1.0e-3, tag = :inner_jacket))
        inner = Group(bundle, wall...)
        tube = Group(filler(oil, Circular(8.0e-3)), wall...)
        place, at = Placement(12.0e-3, 5.0e-3), [Placement(0, -1)]
        shielded = (:warn,
            "the coaxial formulation computes the impedances above order 0 of the interior of cable:1:inner_pipe as shielded by that conductor from the interior around it: the field that crosses that conductor is left out")
        # The electric field does not cross metal. A shunt of order 20 alone does not warn.
        system = build(CableSystem,
            [piped_design("nested", [place => inner], air, steel, polymer)], at;
            connections = [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4, :pipe => 5]], id = "interior",
            line_length = 1.0)
        @test_logs compute(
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
