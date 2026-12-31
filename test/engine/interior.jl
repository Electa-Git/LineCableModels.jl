# The interiors of the coaxial formulation: the members in the bore of a conductor, at the
# harmonic orders that the option order keeps. Each bound comes from a measurement on Julia
# 1.12.7 with one thread.
using LinearAlgebra: Symmetric, eigvals
using SpecialFunctions: besselkx
using LineCableModels: resolve
include("../references/outlines.jl")
include("../references/sections.jl")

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
# The formulas that compute at an order take `order`, the impedances and the potentials alike. `()` is the default,
# the orders that the distances between the conductors require.
function interior_result(designs, placements, connections; order = 0, kw...)
    system = build(CableSystem, designs, placements; connections, id = "interior",
        line_length = 1.0)
    problem = LineParametersProblem(
        system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
        frequencies = [50.0, 1.0e3, 1.0e5, 1.0e6])
    formulation = CoaxialFormulation(; internal_impedance = :schelkunoff1934 => (; order),
        shunt = :series => (; order), kw...)
    return compute(problem, formulation; trace = true)
end

# The matrix of the loops of the conductors `rows` with the conductor `k` as their return.
looped(M, k, rows) = [M[i, j] - M[i, k] - M[k, j] + M[k, k] for i in rows, j in rows]

# The capacitances of the conductors `n` at 50 Hz [pF/m].
capacitance(result, n) = 1e12 .* imag.(result.Y[n, n, 1]) ./ (2π * 50.0)

# The warning for circles in the place of conductors, in the impedances or in the potential coefficients.
function circles(terms, names = "")
    (:warn,
        Regex("computes the $terms of the cable .* with circles in the place of $names"))
end

@testset "Engine interiors" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))
    paper = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 3.5))
    oil = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.2))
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
        # A bare wire of 2 mm lies 0.5 mm from the pipe. The bore needs 133 orders, and with 60 the
        # coefficient is 11 % too large.
        wire = Terminal(:a, Solid(:a, Circular(2.0e-3), copper))
        near(x;
            kw...) = looped(
            interior_result(
                [piped_design(
                    "near", [Placement(x, 0.0) => wire], polymer, steel, polymer)],
                [Placement(0, -1)], [single]; kw...).trace.Pin[:, :, 1], 2, 1:1)[1, 1]
        exact = acosh((2.0e-3^2 + 30.0e-3^2 - 27.5e-3^2) / (2 * 2.0e-3 * 30.0e-3))
        @test near(27.5e-3; order = ()) / near(0.0) ≈ exact / log(15) rtol = 1.0e-5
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
        perfect = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 1.0e12))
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
        result = compute(problem,
            CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 0,)); trace = true)
        input = coaxial_input(problem).data
        tubes = getproperty.(conductors(input), :material)
        centers = [complex(position...)
                   for position in LineCableModels.centroid.(only(input.members).members)]
        c = conductors(input)[4].r_in
        for (k, f) in enumerate(problem.frequencies)
            s = im * (2π * f)
            ŷ = [LineCableModels.admittivity(tube.electric.ρ, tube.electric.εᵣ, s)
                 for tube in tubes]
            bore = schelkunoff(ring(c, conductors(input)[4].r_ex), ŷ[4],
                s * (LineCableModels.μ₀ * tubes[4].electric.μᵣ)).inner
            expected = [bore + (i == j ?
                         schelkunoff(ring(0.0, conductors(input)[i].r_ex), ŷ[i],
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
        wire = Material(:conductor; electric = (; rho = 1.0e8, eps_r = 0))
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

    # Three sectors of 120° in a round neutral, whose 30 wires are a tube in the model. The charges on the outlines have
    # the tube too. `engine/references.jl` compares the cable with the finite elements, which have the wires.
    @testset "the sector cable has the images of its cores in the neutral" begin
        problem = Dict(REFERENCES)["three_insulated_sectors"]
        problem = LineParametersProblem(problem.system, problem.earth; frequencies = [1.0e3])
        default = @test_logs compute(problem, CoaxialFormulation())
        higher = compute(
            problem, CoaxialFormulation(internal_impedance = :schelkunoff1934 => (order = 20,)))
        @test higher.Z ≈ default.Z rtol = 1.0e-6
        C = 1e12 .* imag.(default.Y[1, [1, 2, 4], 1]) ./ (2π * 1.0e3)
        # The cores in their filler, whose outline touches the tube.
        R = outline_capacitances(first(only(problem.system.designs).tree.parts))
        @test accurate("sector cable, neutral as a tube", "capacitances of a core", C,
            [R[1, 1], R[1, 2], -sum(R[1, :])]; by = :outlines)
    end

    # Sector cores against a solution by charges on the outlines. With the charge of each core on its axis,
    # the first capacitance of the first cable was 52 % too small in positive sequence.
    let
        t = 1.6e-3
        pvc, rubber,
        xlpe,
        room_air = (Material(:insulator; electric = (; rho = Inf, eps_r = ε))
        for ε in (8.0, 5.0, 2.4, 1.0))
        names = [:a, :b, :c, :d]
        sector(span) = LineCableModels.SectorShaped(
            0, 13.2e-3, deg2rad(span - 1.0), t / sind(span / 2), 1.0e-3, Placement(0, 0))
        function insulated(name, shape, at; t = t, around = pvc)
            metal = Terminal(name, Solid(name, shape, copper))
            return resolve(
                at, Group(metal, Solid(Symbol(name, :_insulation), offset(metal, t), around)))
        end
        # Cores of the angles `spans`, side by side about a center at the distance `x` from the axis.
        bundle(spans, x = 0.0; around = pvc) =
            map(eachindex(spans)) do k
                φ = deg2rad(sum(spans[1:k]) - (spans[k] + spans[1]) / 2)
                insulated(names[k], sector(spans[k]), Placement(x, 0.0, φ); around)
            end
        function capacitances(parts, bore, filler, conductors; order = (), warned = ())
            room = Enclosure(:filler, bore, filler, parts)
            wall = Terminal(:screen, Solid(:screen, offset(room, 1.0e-3), copper))
            design = build(CableDesign, "sectors", room, wall,
                Solid(:jacket, offset(wall, 2.0e-3), polymer))
            result = @test_logs warned... interior_result([design], [Placement(0, -1)],
                [[name => k for (k, name) in enumerate([conductors; :screen])]];
                shunt = :series => (; order))
            return capacitance(result, eachindex(conductors))
        end
        reference(parts, bore, filler) = outline_capacitances(Enclosure(:filler, bore, filler, parts))
        diagonal(C) = [C[k, k] for k in axes(C, 1)]
        quarters = (90.0, 90.0, 90.0, 90.0)

        # The backs have 2.4 % more capacitance to the bore than the outlines, and the first capacitance is 1 % high.
        @testset "sector cores have the capacitances of their outlines" begin
            for (case, around, filler) in (("four sector cores", pvc, pvc),
                ("four sector cores, XLPE in rubber", xlpe, rubber),
                # The insulation has five times the permittivity of the air around it, and the
                # field in it is not that of a layer alone.
                ("four sector cores, rubber in air", rubber, room_air))
                cable = (bundle(quarters; around), Circular(15.8e-3), filler)
                C, R = capacitances(cable..., names), reference(cable...)
                @test accurate(case, "self capacitance", C[1, 1], R[1, 1]; by = :outlines)
                @test accurate(case, "between neighbors", C[1, 2], R[1, 2]; by = :outlines)
                @test accurate(
                    case, "between opposite cores", C[1, 3], R[1, 3]; by = :outlines)
            end
            halves = map(names[1:2], (0.0, Float64(π))) do name, φ
                shape = LineCableModels.SectorShaped(
                    0, 8.0e-3, deg2rad(178.0), 0, 1.0e-3, Placement(0, 0))
                insulated(name, shape, Placement(1.65e-3 * cos(φ), 0.0, φ))
            end
            C = capacitances(halves, Circular(12.25e-3), pvc, names[1:2])
            R = reference(halves, Circular(12.25e-3), pvc)
            @test accurate(
                "two half-round cores", "capacitances of a core", C[1, :], R[1, :];
                by = :outlines)
        end

        @testset "conductors with an insulation of a higher permittivity than the filler" begin
            bars = [insulated(name, Rectangular(10.0e-3, 2.0e-3),
                        Placement(0.0, y); t = 0.6e-3, around = rubber)
                    for (name, y) in ((:a, 1.7e-3), (:b, -1.7e-3))]
            C = capacitances(bars, Circular(8.0e-3), room_air, names[1:2])
            R = reference(bars, Circular(8.0e-3), room_air)
            @test accurate(
                "two bars, rubber in air", "capacitances of a bar", C[1, :], R[1, :];
                by = :outlines)
            # The first core has 1.4 mm of insulation, and the others have 1 mm.
            cores = map(1:3, (1.4e-3, 1.0e-3, 1.0e-3)) do k, t
                shape = LineCableModels.SectorShaped(
                    0, 13.2e-3, deg2rad(119.0), t / sind(60), 1.0e-3, Placement(0, 0))
                insulated(names[k], shape, Placement(0, 0, 2π / 3 * (k - 1)); t)
            end
            C = capacitances(cores, Circular(15.1e-3), room_air, names[1:3])
            R = reference(cores, Circular(15.1e-3), room_air)
            @test accurate(
                "sector cores of unequal insulations in air", "capacitances", C, R;
                by = :outlines)
        end

        # Each core has its own distance to the bore, its own angle and its own insulation.
        @testset "sector cores that are no regular star have their own capacitances" begin
            # Two cores have a field between them beyond the inner end of the core of 45°. Without it the
            # capacitance of this core was 11 % too large.
            for (case, cores, bore) in (
                ("four sector cores beside the axis", bundle(quarters, 1.0e-3), 16.8e-3),
                ("sector cores of 150°, 105° and 105°",
                    bundle((150.0, 105.0, 105.0)), 15.8e-3),
                ("three sector cores of 105° and one of 45°",
                    bundle((105.0, 105.0, 105.0, 45.0)), 15.8e-3))
                n = length(cores)
                C = capacitances(cores, Circular(bore), pvc, names[1:n])
                R = reference(cores, Circular(bore), pvc)
                @test accurate(
                    case, "self capacitances", diagonal(C), diagonal(R); by = :outlines)
                neighbors = [CartesianIndex(k, mod1(k + 1, n)) for k in 1:n]
                @test accurate(case, "between neighbors", C[neighbors], R[neighbors];
                    by = :outlines)
            end
        end

        # The jacket is no equipotential: the wall of the duct is nearer to one core. On the axis, the cable
        # is a part of the duct or its innermost layers, with one result.
        @testset "a sector cable without metal in a duct" begin
            filler = Enclosure(
                :filler, Circular(15.8e-3), rubber, bundle(quarters; around = rubber))
            cable = Group(filler, Solid(:jacket, offset(filler, 2.0e-3), rubber))
            on,
            beside = map((0.0, 2.1e-3), ("on", "beside")) do x, place
                duct = ([resolve(Placement(x, 0.0), cable)], Circular(20.0e-3), room_air)
                C, R = capacitances(duct..., names), reference(duct...)
                case = "sector cable $place the axis of a duct"
                @test accurate(
                    case, "self capacitances", diagonal(C), diagonal(R); by = :outlines)
                @test accurate(case, "between neighbors", C[1, 2], R[1, 2]; by = :outlines)
                return C
            end
            around = Solid(:room, offset(cable, 2.2e-3), room_air)
            wall = Terminal(:screen, Solid(:screen, offset(around, 1.0e-3), copper))
            layers = build(CableDesign, "layers", cable, around, wall,
                Solid(:coating, offset(wall, 2.0e-3), polymer))
            result = @test_logs interior_result(
                [layers], [Placement(0, -1)],
                [[name => k for (k, name) in enumerate([names; :screen])]];
                shunt = :series => NamedTuple())
            @test capacitance(result, 1:4) ≈ on rtol = 1.0e-9
        end

        # The charge of a core moves along a semicon as along metal. With the semicon as a layer of the flat sides,
        # the capacitances were 18 to 22 % too small.
        @testset "the semicon over the insulation of a sector is its outline" begin
            semicon = Material(:semicon; electric = (; rho = 0.01, eps_r = 1000.0))
            shape = boundary(last(insulated(:a, sector(90.0), Placement(0, 0); t = 0.8e-3).parts))
            screened = map(enumerate(names)) do (k, name)
                metal = Terminal(name, Solid(name, sector(90.0), copper))
                layer = Solid(:insulation, offset(metal, 0.8e-3), pvc)
                resolve(Placement(0, 0, π / 2 * (k - 1)),
                    Group(metal, layer, Solid(:semicon, offset(layer, 0.4e-3), semicon)))
            end
            filled = map(enumerate(names)) do (k, name)
                resolve(Placement(0, 0, π / 2 * (k - 1)),
                    Terminal(name, Solid(name, offset(shape, 0.4e-3).outer, copper)))
            end
            C = capacitances(screened, Circular(15.8e-3), pvc, names)
            outer = capacitances(filled, Circular(15.8e-3), pvc, names)
            layers = annuli(CableData(build(CableDesign, "core", first(screened))))[2:3]
            series = sum(log(layer.r_ex / layer.r_in) / layer.material.electric.εᵣ
            for layer in layers) /
                     (2π * 1e12 * LineCableModels.ε₀)
            @test inv(C) .- inv(outer) ≈ Diagonal(fill(series, 4)) rtol = 1.0e-9
        end

        # A wire between the backs is no sector, a sector without a neighbor has no flat gap, and a flat bar is no
        # sector. The charges are then on the segments of the outlines, as in the reference. With
        # circles in the place of the bars, the matrix had a negative eigenvalue.
        @testset "conductors to which the closed form does not apply have their outlines" begin
            bars = [insulated(name, Rectangular(6.0e-3, 1.0e-3), Placement(0.0, y); t = 0.3e-3)
                    for (name, y) in ((:a, 0.9e-3), (:b, -0.9e-3))]
            pilot = insulated(:d, Circular(0.5e-3),
                Placement(17.0e-3 * cosd(60), 17.0e-3 * sind(60)); t = 0.5e-3)
            for (case, parts, bore) in (
                ("three sector cores and a pilot wire",
                    [bundle((120.0, 120.0, 120.0)); pilot],
                    18.5e-3),
                ("three sector cores of 90°", bundle(quarters)[1:3], 15.8e-3),
                ("two bars in PVC", bars, 5.0e-3))
                C = capacitances(parts, Circular(bore), pvc, names[eachindex(parts)])
                R = reference(parts, Circular(bore), pvc)
                @test accurate(case, "capacitances of a conductor", C[1, :], R[1, :];
                    by = :outlines)
                @test minimum(eigvals(Symmetric(C))) > 0
            end
        end

        # Each core has its own copper screen, and the screens touch each other and the sheath. Two flat sides in contact have
        # one middle, at which the logarithm between them had no number. The capacitance between metals in contact has no limit,
        # and that of a core and its own screen has one.
        @testset "sector cores whose screens touch compute" begin
            touching = map(enumerate(names[1:3])) do (k, name)
                shape = LineCableModels.SectorShaped(
                    0, 14.0e-3, 2π / 3, 2.9e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
                metal = Terminal(name, Solid(name, shape, copper))
                layer = Solid(Symbol(name, :_insulation), offset(metal, 2.8e-3), paper)
                screen = Symbol(name, :_screen)
                resolve(Placement(0, 0, 2π / 3 * (k - 1)),
                    Group(metal, layer, Terminal(screen, Solid(screen, offset(layer, 0.1e-3), copper))))
            end
            conductors = [:a, :a_screen, :b, :b_screen, :c, :c_screen]
            C = capacitances(touching, Circular(16.9e-3), paper, conductors;
                warned = (circles("impedances"),
                    (:warn,
                        r":a_screen and :screen, :b_screen and :screen, :c_screen and :screen touch")))
            R = outline_capacitances(first(touching).parts[1:2]...)
            @test accurate("sector cores in screens that touch",
                "capacitance of a core and its screen", C[1, 1], only(R); by = :outlines)
            @test abs(C[1, 3]) < 1.0e-6
        end

        # The corners of a bare bar lie on its filler, and the cover has another permittivity.
        @testset "a bare bar whose corners touch its cover computes" begin
            bar = Group(Terminal(:a, Solid(:a, Rectangular(24.0e-3, 10.0e-3), copper)))
            room = Enclosure(:filler, Circular(13.0e-3), xlpe, [bar])
            cover = Solid(:cover, offset(room, 2.0e-3), rubber)
            design = build(CableDesign, "bar", room, cover)
            result = @test_logs (:warn, r":a and :cover touch") interior_result(
                [design], [Placement(0, -1)], [[:a => 1]]; shunt = :series => NamedTuple())
            @test accurate("bare bar under a cover", "capacitance to earth",
                only(capacitance(result, 1:1)), only(outline_capacitances(room, cover));
                by = :outlines)
        end
    end

    # The charge of a round core moves along the semicon over its insulation. The orders come from the distances
    # between the semicons. With those between the metals, C is 348.3 pF/m where the semicons touch. All of them
    # are then at the potential of the screen, and each core has the 369.0 pF/m of its own insulation.
    @testset "the harmonic orders of screened cores are those of their semicons" begin
        semicon,
        xlpe = Material(:semicon; electric = (; rho = 1.0, eps_r = 1000.0)),
        Material(:insulator; electric = (; rho = Inf, eps_r = 2.4))
        for (gap, own, mutual) in ((0.0, 369.0, 0.0), (0.3e-3, 323.6, -12.65))
            r = (11.8e-3 + gap / 2) / sin(π / 3)
            cores = map((:a, :b, :c), (0, 2π / 3, 4π / 3)) do name, φ
                metal = Terminal(name, Solid(name, Circular(7.2e-3), copper))
                inner = Solid(:inner, offset(metal, 0.6e-3), semicon)
                layer = Solid(:insulation, offset(inner, 3.4e-3), xlpe)
                resolve(Placement(r * cos(φ), r * sin(φ)),
                    Group(metal, inner, layer, Solid(:outer, offset(layer, 0.6e-3), semicon)))
            end
            room = Enclosure(
                :filler, Circular(r + 11.8e-3 + gap),
                Material(:insulator; electric = (; rho = Inf, eps_r = 5.0)),
                collect(cores))
            design = build(CableDesign, "screened", room,
                Terminal(:screen, Solid(:screen, offset(room, 0.3e-3), copper)))
            contact = iszero(gap) ? ((:warn,),) : ()
            result = @test_logs contact... interior_result([design], [Placement(0, -1)],
                [[:a => 1, :b => 2, :c => 3, :screen => 4]]; order = (),
                semicon_admittance = :lossy)
            C = capacitance(result, 1:3)
            bound = iszero(gap) ? 0.02 : 2.0e-3
            @test C[1, 1] ≈ own rtol = bound
            @test C[1, 2] ≈ mutual atol = bound * own
        end
    end

    # Three round cores in a trunk of steel. The trunk has a circle in its place, of the order 0, and the cores have
    # harmonics. With the option `order`, every round outline has that order, and the trunk keeps the order 0.
    @testset "a given order leaves an outline that is no circle at order 0" begin
        cores = map(((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))) do (name, x)
            metal = Terminal(name, Solid(name, Circular(5.0e-3), copper))
            resolve(Placement(x, 0.0),
                Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 3.0e-3), polymer)))
        end
        room = Enclosure(:room, Rectangular(60.0e-3, 30.0e-3), air, collect(cores))
        design = build(CableDesign, "trunk", room,
            Terminal(:trunk, Solid(:trunk, offset(room, 3.0e-3), steel)))
        default,
        given = map(((), 20)) do order
            @test_logs circles("impedances", ":room\$") circles("potential coefficients", ":room\$") interior_result(
                [design], [Placement(0, -1)], [[:a => 1, :b => 2, :c => 3, :trunk => 4]]; order)
        end
        @test given.Z ≈ default.Z rtol = 1.0e-5
        @test given.Y ≈ default.Y rtol = 1.0e-5
    end

    # A core with two half shells around it. The axis of a shell lies in the core, where a
    # circle has no room. The computation stopped with "log was called with a negative real argument".
    @testset "two half shells around a core compute" begin
        xlpe,
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 2.4)),
        Material(:insulator; electric = (; rho = Inf, eps_r = 5.0))
        metal = Terminal(:core, Solid(:core, Circular(4.0e-3), copper))
        shells = map(((:n, 0.0), (:e, π))) do (name, φ)
            shape = LineCableModels.SectorShaped(
                5.2e-3, 6.2e-3, deg2rad(170.0), 0, 0, Placement(0, 0))
            resolve(Placement(0, 0, φ), Group(Terminal(name, Solid(name, shape, copper))))
        end
        room = Enclosure(:filler, Circular(6.3e-3), pvc,
            [Group(metal, Solid(:insulation, offset(metal, 1.0e-3), xlpe)); shells...])
        jacket = Solid(:jacket, offset(room, 1.5e-3), pvc)
        design = build(CableDesign, "split", room, jacket)
        result = @test_logs interior_result(
            [design], [Placement(0, -1)], [[:core => 1, :n => 2, :e => 3]]; order = ())
        C = capacitance(result, 1:3)
        R = outline_capacitances(room, jacket)
        @test accurate("core in two half shells", "capacitances", C, R; by = :outlines)
    end

    # Two bars of 10 by 2 mm, 2.2 mm apart, against the current resolved in their sections. With circles in their place
    # the loop had 179.1 nH/m at every frequency. Below 50 Hz the current is uniform, and the loop has one inductance.
    # With `K₀` alone as the Green's function of the metal, it has -75 nH/m at 10 mHz.
    @testset "two bars have the impedance of their sections" begin
        bars = map(((:a, 2.1e-3), (:b, -2.1e-3))) do (name, y)
            Terminal(name, Solid(name, Rectangular(10.0e-3, 2.0e-3, Placement(0.0, y, 0.0)), copper))
        end
        room = Enclosure(:room, Circular(9.0e-3), air, collect(bars))
        system = build(CableSystem, [build(CableDesign, "bars", room)], [Placement(0, -1)];
            connections = [[:a => 1, :b => 2]], id = "bars", line_length = 1.0)
        frequencies = [0.01, 50.0, 1.0e3, 1.0e6]
        result = @test_logs compute(
            LineParametersProblem(
                system,
                homogeneous(electric = (; rho = 100.0, eps_r = 10.0)); frequencies),
            CoaxialFormulation())
        shapes = [bar.part.shape for bar in bars]
        for (k, f) in enumerate(frequencies)
            # The cells at the edges are thinner than the depth of penetration at 1 MHz, 66 µm.
            R = section_impedances(shapes, copper.electric.ρ, f; n = (44, 22), growth = 1.4)
            Z, R = only(looped(result.Z[:, :, k], 2, 1:1)), only(looped(R, 2, 1:1))
            @test accurate(
                "two bars in air", "R of the loop", real(Z), real(R); by = :sections)
            @test accurate(
                "two bars in air", "X of the loop", imag(Z), imag(R); by = :sections)
        end
    end

    # The current is uniform in the steel below 1 Hz, and the inductance has one value.
    @testset "two steel bars have one inductance at low frequency" begin
        bars = map(((:a, 2.1e-3), (:b, -2.1e-3))) do (name, y)
            Terminal(name, Solid(name, Rectangular(10.0e-3, 2.0e-3, Placement(0.0, y, 0.0)), steel))
        end
        room = Enclosure(:room, Circular(9.0e-3), air, collect(bars))
        system = build(CableSystem, [build(CableDesign, "bars", room)], [Placement(0, -1)];
            connections = [[:a => 1, :b => 2]], id = "bars", line_length = 1.0)
        result = compute(
            LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                frequencies = [
                    0.01, 1.0]),
            CoaxialFormulation())
        L = [imag(looped(result.Z[:, :, k], 2, 1:1)[1, 1]) / f
             for (k, f) in enumerate((0.01, 1.0))]
        @test L[1] ≈ L[2] rtol = 1.0e-3
    end

    # Three round cores under a foil, with a bare drain wire on the foil. The wire and the foil are
    # metal in contact, and the capacitance between the two has no limit as the order grows. That of
    # a core has one.
    @testset "a bare wire in contact with metal computes" begin
        cores = map((:a, :b, :c), (π, 5π / 3, π / 3)) do name, φ
            metal = Terminal(name, Solid(name, Circular(1.0e-3), copper))
            resolve(Placement(2.0e-3 * cos(φ), 2.0e-3 * sin(φ)),
                Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 0.7e-3), polymer)))
        end
        drain = resolve(Placement(3.35e-3, 0.0),
            Group(Terminal(:drain, Solid(:drain, Circular(0.4e-3), copper))))
        room = Enclosure(:filler, Circular(3.75e-3), polymer, [cores...; drain])
        design = build(CableDesign, "drained", room,
            Terminal(:foil, Solid(:foil, offset(room, 0.05e-3), copper)))
        connections = [[:a => 1, :b => 2, :c => 3, :drain => 4, :foil => 5]]
        # One warning for the impedances and one for the potential coefficients, and none with the option `order`.
        a,
        b = (@test_logs(warned...,
                 interior_result([design], [Placement(0, -1)], connections; order))
        for (order, warned) in (((), ((:warn,), (:warn,))), (20, ())))
        @test accurate("three cores and a drain wire", "self capacitance of a core",
            only(capacitance(a, 1:1)), outline_capacitances(room)[1, 1]; by = :outlines)
        @test a.Z[:, :, 2] ≈ b.Z[:, :, 2] rtol = 1.0e-4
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
                homogeneous(electric = (; rho = 100.0, eps_r = 10.0)); frequencies = [50.0])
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
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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

    # Construction 10: sector cores with no conductor around them. No layer reflects the magnetic field, and the loop of
    # two cores is that of the current resolved in their sections.
    @testset "the impedances of sector cores without metal are those of their sections" begin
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
        result = @test_logs interior_result(
            [design], [Placement(0, -1)],
            [[:phase_a => 1, :phase_b => 2, :phase_c => 3]]; order = ())
        @test size(result.trace.Zg) == (3, 3, 4)
        shapes = [resolve(Placement(0, 0, φ), sector) for φ in (0, 2π / 3, 4π / 3)]
        for (k, f) in ((1, 50.0), (2, 1.0e3))
            R = section_impedances(shapes, copper.electric.ρ, f; n = (30, 30))
            Z, R = only(looped(result.Z[:, :, k], 2, 1:1)), only(looped(R, 2, 1:1))
            @test accurate(
                "three sector cores without metal", "R of the loop", real(Z), real(R);
                by = :sections)
            @test accurate(
                "three sector cores without metal", "X of the loop", imag(Z), imag(R);
                by = :sections)
        end
    end

    # A three-core cable without metal around its cores, 1 m deep: cores of 2 mm radius, each in
    # 1 mm of PVC, in a filler and a jacket of PVC of 8.8 mm radius. Up to be00c7e57 each core
    # was alone in the earth. The capacitance to positive-sequence voltages was 686 pF/m, for
    # 354.6 pF/m in a finite element solution, and the cable had two capacitances in a duct, one
    # for each way to declare it there.
    let
        pvc = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 5.0))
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

    # Two flat cables of two cores lie on each other in a steel pipe. The flat jackets change the electric
    # field and not the magnetic one. In `Y` each filler and each jacket has a circle in its place, with a
    # warning. In `Z` the round cores have their proximity effect.
    @testset "a flat jacket leaves the proximity effect of its cores" begin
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
        bare = piped_design("bare",
            [Placement(x, y) => Terminal(name, Solid(name, Circular(2.0e-3), copper))
             for (name, x, y) in ((:a, -3.5e-3, 5.0e-3), (:b, 3.5e-3, 5.0e-3),
                (:c, -3.5e-3, -5.0e-3), (:d, 3.5e-3, -5.0e-3))], air, steel, polymer)
        warned = (:warn, r"cable flat with circles in the place of")
        jacketed = @test_logs warned warned warned interior_result(
            [design], [Placement(0, -1)], connections; order = ())
        wires = @test_logs interior_result([bare], [Placement(0, -1)], connections; order = ())
        @test jacketed.Z ≈ wires.Z rtol = 1.0e-14
        C = imag.(jacketed.Y[:, :, 1])
        @test minimum(eigvals(Symmetric((C + C') / 2))) > 0
    end

    # The same two flat cables, in a bedding of the material of their fillers and jackets under a screen. No surface
    # bounds them there, and the cable is that of its four cores. With a circle in the place of each flat jacket, the
    # capacitance between the first and the last core was -16.1 pF/m, for -7.5 between the outlines.
    @testset "a flat jacket of the material of the bedding is no surface" begin
        core(name,
            x,
            y) = (metal = Terminal(name, Solid(name, Circular(2.0e-3), copper));
            resolve(Placement(x, y),
                Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), paper))))
        flat = function (names, y)
            room = Enclosure(:filler, Rectangular(14.0e-3, 7.0e-3), polymer,
                [core(name, x, 0.0) for (name, x) in zip(names, (-3.5e-3, 3.5e-3))])
            return resolve(Placement(0.0, y),
                Group(room, Solid(:jacket, offset(room, 1.0e-3), polymer)))
        end
        jacketed = [flat((:a, :b), 4.6e-3), flat((:c, :d), -4.6e-3)]
        bare = [core(name, x, y)
                for (name, x, y) in ((:a, -3.5e-3, 4.6e-3), (:b, 3.5e-3, 4.6e-3),
            (:c, -3.5e-3, -4.6e-3), (:d, 3.5e-3, -4.6e-3))]
        a,
        b = map((jacketed, bare)) do parts
            room = Enclosure(:bedding, Circular(13.0e-3), polymer, parts)
            design = build(CableDesign, "bedded", room,
                Terminal(:screen, Solid(:screen, offset(room, 0.3e-3), copper)))
            @test_logs interior_result([design], [Placement(0, -1)],
                [[:a => 1, :b => 2, :c => 3, :d => 4, :screen => 5]]; order = ())
        end
        @test a.Z ≈ b.Z rtol = 1.0e-14
        @test a.Y ≈ b.Y rtol = 1.0e-14
    end

    # A cable of two insulated wires in a sheath is a member of a pipe, beside a coaxial cable.
    # The sheath shields the wires completely from the potentials outside it. Measured: 4.4e-16
    # against the cable alone at order 20.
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
        result = @test_logs interior_result(
            [nested], [Placement(0, -1)], [connections]; order = 20)
        alone = interior_result([build(CableDesign, "alone", inner)], [Placement(0, -1)],
            [[:w1 => 1, :w2 => 2, :sheath => 3]]; order = 20)
        for k in 1:4
            @test isapprox(looped(result.trace.Pin[:, :, k], 3, 1:2),
                looped(alone.trace.Pin[:, :, k], 3, 1:2); rtol = 1.0e-15)
        end
        # The magnetic field passes the sheath of 1 mm at 50 Hz and hardly at 1 MHz.
        apart(k) = maximum(
            abs, looped(result.trace.Zin[:, :, k], 3, 1:2) -
                 looped(alone.trace.Zin[:, :, k], 3, 1:2)) /
                   maximum(abs, looped(alone.trace.Zin[:, :, k], 3, 1:2))
        @test apart(1) > 1.0e-4 > 1.0e-8 > apart(4)
        problem = LineParametersProblem(
            build(CableSystem, [nested], [Placement(0, -1)]; connections = [connections],
                id = "nested", line_length = 1.0),
            homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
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
        for order in (0, 20)
            nested = @test_logs interior_result(
                [piped_design("nested", [place => inner], air, steel, polymer)], at,
                [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4, :pipe => 5]]; order)
            alone = interior_result([build(CableDesign, "alone", inner)], at,
                [[:a => 1, :b => 2, :c => 3, :inner_pipe => 4]]; order)
            hollow = interior_result(
                [piped_design("hollow", [place => tube], air, steel, polymer)], at,
                [[:inner_pipe => 1, :pipe => 2]]; order)
            @test size(nested.Z) == (5, 5, 4)
            # Above order 0 a part of the magnetic field passes the inner pipe. At 1 MHz its 1 mm of steel is
            # more than 25 depths of penetration.
            ks = order == 0 ? (1:4) : (4:4)
            for (N, A, H) in ((nested.Z[:, :, ks], alone.Z[:, :, ks], hollow.Z[:, :, ks]),
                map(result -> stack(inv, eachslice(result.Y; dims = 3)),
                    (nested, alone, hollow)))
                @test N[1:4, 1:4, :] ≈ A .- A[4:4, 4:4, :] .+ H[1:1, 1:1, :] rtol = 1.0e-12
                @test N[1:4, 5:5, :] ≈ repeat(H[1:1, 2:2, :], 4) rtol = 1.0e-12
                @test N[5, 5, :] ≈ H[2, 2, :] rtol = 1.0e-12
            end
        end
    end

    # A formula without surfaces at an order computes a cable at order 0 and has no option `order`. The potential
    # coefficients do not read the surfaces of the conductors.
    @testset "the members above order 0 need surfaces at every order" begin
        problem = Dict(REFERENCES)["three_cores_steel_pipe"]
        at(order) = CoaxialFormulation(internal_impedance = :schelkunoff1934 => (; order))
        result = compute(problem, CoaxialFormulation(internal_impedance = :wedepohl1973))
        @test result.Y == compute(problem, at(0)).Y
        # The formula differs from the Bessel functions by less than the orders above 0 change.
        @test maximum(abs, result.Z - compute(problem, at(0)).Z) <
              maximum(abs, result.Z - compute(problem, at(())).Z)
        for (slot, id) in (:internal_impedance => :wedepohl1973,
            :insulation_impedance => :ametani1980)
            @test_throws ArgumentError CoaxialFormulation(; slot => id => (order = 1,))
        end
        for (slot, id) in (:internal_impedance => :schelkunoff1934, :shunt => :series)
            @test_throws DomainError CoaxialFormulation(; slot => id => (order = -1,))
        end
    end

    # Every formula of the surfaces of the conductors with a form at an order takes the option, and no other does.
    @testset "the option order agrees with the formula callables" begin
        InternalImpedance = LineCableModels.Engine.InternalImpedance
        for id in InternalImpedance.FORMULAS
            f = InternalImpedance.Formula(Val(id))
            @test hasproperty(f.options, :order) ==
                  hasmethod(f, Tuple{Int, Tubular{Float64}, ComplexF64, ComplexF64})
        end
    end

    # Four conductors of 10 mm with 0.5 mm of insulation touch each other on the bottom of a steel pipe of
    # 50 mm. A three-core cable without metal lies on the axis of a narrow duct: its own circle has no image in
    # the duct, and its cores have. At the order 10, the impedances of the first are 0.9 % off, at 50 Hz and at
    # 100 kHz. With the images of the circles alone, the potentials of the second were 9.5 % off.
    @testset "the distances between the conductors give the default orders" begin
        a, t, c = 5.0e-3, 0.5e-3, 25.0e-3
        q = c - a - t - 0.02e-3
        step = 2.002 * asin((a + t) / q)
        core(name,
            a,
            t,
            z,
            around) = (metal = Terminal(name, Solid(name, Circular(a), copper));
            resolve(Placement(reim(z)...),
                Group(metal, Solid(Symbol(name, :_insulation), offset(metal, t), around))))
        parts = [core(name, a, t, q * cis(-π / 2 + (k - 2.5) * step), polymer)
                 for (k, name) in enumerate((:a, :b, :c, :d))]
        room = Enclosure(:room, Circular(c), air, parts)
        bottom = build(CableDesign, "bottom", room,
            Terminal(:pipe, Solid(:pipe, offset(room, 5.0e-3), steel)))
        filler = Enclosure(:filler, Circular(7.0e-3), polymer,
            [core(name, 2.0e-3, 1.0e-3, 3.5e-3 * cis(2π / 3 * k), polymer)
             for (k, name) in enumerate((:a, :b, :c))])
        inner = Enclosure(:room, Circular(9.0e-3), air,
            [Group(filler, Solid(:jacket, offset(filler, 1.8e-3), polymer))])
        narrow = build(CableDesign, "narrow", inner,
            Terminal(:pipe, Solid(:pipe, offset(inner, 2.0e-3), steel)))
        off(M, high) = maximum(abs, M - high) / maximum(abs, high)
        for (design, names) in
            ((bottom, (:a, :b, :c, :d, :pipe)), (narrow, (:a, :b, :c, :pipe)))
            at(order) = interior_result([design], [Placement(0, -1)],
                [[name => k for (k, name) in enumerate(names)]]; order).trace
            default, high = at(()), at(90)
            @test off(default.Zin, high.Zin) < 1.0e-6
            @test off(default.Pin, high.Pin) < 1.0e-4
        end
    end

    # The outer surface of an insulation in a filler of another permittivity reflects the field of the charges. With the
    # orders of the metals alone, the default `Y` of cores in contact was 1.1e-4 off for XLPE in air and 1.6e-2 for
    # alumina. Alumina needs 70 orders. The default has 60, with one warning, and is 1.7e-6 off.
    @testset "the surfaces of the insulations determine the orders of the charges" begin
        cable(room,
            around...) = (parts = Any[room];
            for (tag, t, medium) in around
                push!(parts, Solid(tag, offset(last(parts), t), medium))
            end;
            build(CableDesign, "surfaces", parts...,
                Terminal(:screen, Solid(:screen, offset(last(parts), 0.3e-3), copper))))
        core(name, z, a,
            layers...) = (parts = Any[Terminal(name, Solid(name, Circular(a), copper))];
            for (l, (t, medium)) in enumerate(layers)
                push!(parts, Solid(Symbol(name, l), offset(last(parts), t), medium))
            end;
            resolve(Placement(reim(z)...), Group(parts...)))
        three(d,
            layers...) = [core(name, d * cis(2π * k / 3), 2.0e-3, layers...)
                          for (k, name) in enumerate((:a, :b, :c))]
        room(c, medium, parts) = Enclosure(:room, Circular(c), medium, parts)
        names = [:a => 1, :b => 2, :c => 3, :screen => 0]
        Y(design,
            order;
            names = names) = interior_result([design], [Placement(0, -1)],
            [names]; order).Y[:, :, 1]
        off(a, b) = maximum(abs, a - b) / maximum(abs, b)
        rubber,
        alumina = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0)),
        Material(:insulator; electric = (; rho = Inf, eps_r = 9.8))

        d = 6.0e-3 / sqrt(3)
        for (medium, warned, high, bound) in ((polymer, (), 60, 1.0e-6),
            (alumina, ((:warn,),), 90, 1.0e-5))
            cores = three(d, (1.0e-3, medium))
            design = cable(room(d + 3.02e-3, air, cores))
            default = @test_logs warned... Y(design, ())
            @test off(default, @test_logs Y(design, high)) < bound
        end

        # One cable entered in two ways: the polymer between the rubber cores as the filler alone, and as a sheath
        # on each core and a tape under the screen. Where the outermost layer of each core and the innermost layer
        # around the filler alone had orders, `Y` of the two differed by 3.0e-5.
        d = 6.4e-3 / sqrt(3)
        layered,
        bare = three(d, (1.0e-3, rubber), (0.2e-3, polymer)), three(d, (1.0e-3, rubber))
        a = Y(cable(room(d + 3.2e-3, polymer, layered), (:tape, 0.05e-3, polymer)), ())
        b = Y(cable(room(d + 3.25e-3, polymer, bare)), ())
        @test off(a, b) < 1.0e-7

        # An insulated wire on the wall of a pipe. The wall needs 153 orders and the wire 20. With at most 60 for the
        # insulation, the capacitance of the wire was 1.1e-4 off.
        wire = core(:a, 27.0e-3, 2.0e-3, (1.0e-3, polymer))
        design = cable(room(30.0e-3, air, [wire]))
        default,
        high = (Y(design, order; names = [:a => 1, :screen => 0]) for order in ((), 250))
        @test default[1, 1] ≈ high[1, 1] rtol = 1.0e-5
    end

    # Two cores of 2 mm radius, 7 mm apart, lie under a screen of 0.1 mm with a bore of 7 mm, beside a third core in
    # a steel pipe. The mutual impedances of the loop of the two with the loop of the third and the pipe, in
    # µΩ/m, are those of a solution of the field by series, one for each filler, without the package. Up to
    # dd8e56f02 any metal around the two cores made it zero, at every frequency.
    @testset "the magnetic field passes a thin screen" begin
        pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 5.0))
        foil = Material(:conductor; electric = (; rho = 1.7241e-8))
        wall = Material(:conductor; electric = (; rho = 1.38e-7))
        core(name) = (metal = Terminal(name, Solid(name, Circular(2.0e-3), foil));
            Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 1.0e-3), pvc)))
        pair = Enclosure(:filler, Circular(7.0e-3), pvc,
            [resolve(Placement(-3.5e-3, 0.0), core(:a)),
                resolve(Placement(3.5e-3, 0.0), core(:b))])
        screen = Terminal(:screen, Solid(:screen, offset(pair, 0.1e-3), foil))
        room = Enclosure(:room, Circular(20.0e-3), air,
            [
                resolve(Placement(-9.0e-3, 0.0),
                    Group(pair, screen, Solid(:jacket, offset(screen, 1.7e-3), pvc))),
                resolve(Placement(8.0e-3, 0.0), core(:c))])
        design = build(CableDesign, "foil", room,
            Terminal(:pipe, Solid(:pipe, offset(room, 2.0e-3), wall)))
        result = @test_logs interior_result([design], [Placement(0, -1)],
            [[:a => 1, :b => 2, :screen => 3, :c => 4, :pipe => 5]]; order = ())
        mutual(Z) = 1e6 * (Z[2, 4] - Z[2, 5] - Z[1, 4] + Z[1, 5])
        for (k, exact) in ((1, 0.70 + 26.21im), (2, 140.4 + 401.8im), (3, 2963 + 70im))
            @test mutual(result.Z[:, :, k]) ≈ exact rtol = 5.0e-4
            @test result.Z[:, :, k] ≈ transpose(result.Z[:, :, k]) rtol = 1.0e-12
        end
    end

    # Three round cores of 4 mm radius and a bare flat strip under a screen. At 10 MHz the currents lie on
    # the outlines, and the inductances are those of the inverse of the capacitances in one dielectric.
    # The loop of two cores has 162 nH/m. Where one flat outline took the proximity effect from every core, the loop had 355 nH/m.
    @testset "a flat conductor leaves the harmonics of the round cores beside it" begin
        parts = map(enumerate((:a, :b, :c))) do (k, name)
            metal = Terminal(name, Solid(name, Circular(4.0e-3), copper))
            resolve(Placement(reim(5.6e-3 * cis(2π / 3 * k + π / 2))...),
                Group(metal, Solid(Symbol(name, :_insulation), offset(metal, 0.8e-3), polymer)))
        end
        strip = resolve(Placement(0.0, -9.0e-3),
            Group(Terminal(:strip, Solid(:strip, Rectangular(6.0e-3, 1.0e-3), copper))))
        room = Enclosure(:room, Circular(11.5e-3), polymer, [parts; strip])
        screen = Terminal(:screen, Solid(:screen, offset(room, 1.0e-3), copper))
        problem = LineParametersProblem(
            build(CableSystem, [build(CableDesign, "strip", room, screen)],
                [Placement(0, -1)];
                connections = [[:a => 1, :b => 2, :c => 3, :strip => 4, :screen => 5]],
                id = "strip", line_length = 1.0),
            homogeneous(electric = (; rho = 100.0, eps_r = 10.0)); frequencies = [1.0e7])
        result = @test_logs compute(
            problem, CoaxialFormulation())
        L = LineCableModels.μ₀ * LineCableModels.ε₀ * polymer.electric.εᵣ *
            inv(1e-12 .* outline_capacitances(room))
        @test accurate(
            "three cores beside a flat strip", "X of the loop of two cores at 10 MHz",
            imag(only(looped(result.Z[:, :, 1], 2, 1:1))), 2π * 1.0e7 *
                                                           only(looped(L, 2, 1:1));
            by = :outlines)
    end

    # The arrays of the interior are allocated once, before the first frequency. The regions of a cable have different
    # types. Where the terms of a layer are selected by the type of its region at run time, the steel pipe took up to 98 kB
    # at each frequency.
    @testset "the interior of a cable allocates nothing at a frequency" begin
        Engine = LineCableModels.Engine
        function inside!(state)
            (; formulation, buffers) = state
            Engine.impedance!(formulation.internal_impedance,
                formulation.insulation_impedance, buffers.Zin, state)
            Engine.potential!(formulation.shunt, buffers.Pin, state)
            return nothing
        end
        bytes(state) = (inside!(state); @allocated inside!(state))
        for case in ("three_cores_steel_pipe", "three_insulated_sectors")
            problem, formulation = Dict(REFERENCES)[case], CoaxialFormulation()
            state = @test_logs min_level=Base.CoreLogging.Error Engine.init(
                problem, formulation,
                Engine.ComputationOptions(LineCableModels.LCMBackend, CoaxialFormulation))
            media = formulation.equivalent_earth(problem.earth, formulation.earth_properties, 1.0e3)
            Engine.stepfrequency!(state, 1.0e3, media)
            @test bytes(state) == 0
        end
    end

    # The potential coefficients are computed at the first frequency alone where they do not change: metal around every cable,
    # and lossless dielectrics. A leaky insulation, a lossy semicon or a cable without a screen in the earth has others at each frequency.
    @testset "a frequency of a scan has the admittances of that frequency alone" begin
        leaky = Material(:insulator; electric = (; rho = 1.0e6, eps_r = 5.0))
        # The conductance and the susceptance of this semicon are equal at 18 kHz.
        semicon = Material(:semicon; electric = (; rho = 1.0e5, eps_r = 10.0))
        function twin(around, wall; inner = around)
            cores = map((:a, :b), (-3.5e-3, 3.5e-3)) do name, x
                metal = Terminal(name, Solid(name, Circular(2.0e-3), copper))
                layer = Solid(Symbol(name, :_inner), offset(metal, 0.5e-3), inner)
                resolve(Placement(x, 0.0),
                    Group(metal, layer, Solid(Symbol(name, :_insulation), offset(layer, 0.5e-3), around)))
            end
            room = Enclosure(:filler, Circular(7.0e-3), around, collect(cores))
            return build(CableDesign, "twin", room, wall(room))
        end
        screen(room) = Terminal(:screen, Solid(:screen, offset(room, 0.5e-3), copper))
        jacket(room) = Solid(:jacket, offset(room, 1.0e-3), polymer)
        frequencies = [50.0, 1.0e4, 1.0e6]
        for (design, names, insulation_admittance, semicon_admittance) in (
            (twin(polymer, screen), [:a, :b, :screen], :lossless, :lossless),
            (twin(leaky, screen), [:a, :b, :screen], :lossy, :lossless),
            (twin(polymer, screen; inner = semicon), [:a, :b, :screen], :lossless, :lossy),
            (twin(polymer, jacket), [:a, :b], :lossless, :lossless))
            system = build(CableSystem, [design], [Placement(0, -1)];
                connections = [[name => k for (k, name) in enumerate(names)]], id = "scan",
                line_length = 1.0)
            earth = homogeneous(electric = (; rho = 100.0, eps_r = 10.0))
            formulation = CoaxialFormulation(; insulation_admittance, semicon_admittance)
            at(f) = compute(LineParametersProblem(system, earth; frequencies = f), formulation).Y
            scan = at(frequencies)
            for (k, f) in enumerate(frequencies)
                @test scan[:, :, k] ≈ at([f])[:, :, 1] rtol = 1.0e-13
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
                    shunt = :series => (; order)))
            @test result.Z == base.Z && result.Y == base.Y
        end
    end
end
