# The tests of the extension for HarmonicPowerModels. They have a project of their own, because
# HarmonicPowerModels requires a later version of Julia than this package. The project takes a branch of
# HarmonicPowerModels without an extension of its own, because release 0.4.0 has one for version 0.1 of
# this package. Usage:
# `julia -t 4 --project=test/harmonicpowermodels test/harmonicpowermodels/runtests.jl`.
using ExplicitImports: test_explicit_imports
using HarmonicPowerModels
using LineCableModels
using LineCableModels: admittance, compute, impedance
using LinearAlgebra: dot
using Test

include("../references/problems.jl")

# The cables of 30 kV laid flat, the sheaths as conductors. The earth resistivity is uncertain, and
# `length` is a coordinate of the route alone.
const BOX = ParameterBox(:rho => (100.0, 10.0, 1000.0, :log), :length => (
    12.0e3, 11.0e3, 13.0e3))
const NOMINAL = nominal_point(BOX)
const ZBASE = 30.0^2 / 100
const CALLS = Threads.Atomic{Int}(0)
function cable(point, f)
    Threads.atomic_add!(CALLS, 1)
    problem = flat_problem(; frequencies = [f], grounded = false)
    return LineParametersProblem(
        problem.system, homogeneous(electric = (; rho = point.rho, eps_r = 10.0));
        temperature = problem.temperature, frequencies = [f])
end
solid(line, point) = bothends(line, point.length, :sheath)
function cross(line, point)
    repeat(crossbonded(line, point.length .* (0.33, 0.35, 0.32) ./ 8, :sheath), 8)
end
function pi_section(lines, b, h, sequence, point = NOMINAL)
    line_parameters(lines.lines(point)[b], Dict{String, Any}(), h, sequence)
end

@testset "HarmonicPowerModels extension" begin
    # Three currents of one sequence through the series element of the last end give its impedance,
    # and equal voltages of the sequence at the two ends give the shunt admittances. The relations
    # are between the phases, and `fortescue` is not in them. The two ends of a cross-bonded cable
    # have different impedances.
    @testset "one sequence of a cross-bonded cable, order $h" for h in (1, 5, 25)
        lines = UncertainLines(
            Dict(1 => (problem = cable, route = cross, zbase = ZBASE)), CoaxialFormulation(), BOX)
        a = cis(2π / 3)
        circuit = ExactPi(cross(compute(cable(NOMINAL, 50.0h), CoaxialFormulation()), NOMINAL))
        for (sequence, t) in
            ((ZeroSequence(), [1, 1, 1]), (PositiveSequence(), [1, a^2, a]),
            (NegativeSequence(), [1, a, a^2]))
            r, x, g, y = pi_section(lines, 1, h, sequence)
            @test complex(r, x) * ZBASE ≈ dot(t, circuit.Yseries.last[:, :, 1] \ t) / 3 rtol = 1e-10
            @test complex(g, y) / ZBASE ≈
                  sum(Y -> dot(t, Y[:, :, 1] * t) / 3, circuit.Yshunt) rtol = 1e-10
        end
    end

    # HarmonicPowerModels has the exact π circuit of a uniform line in closed form. The network is of
    # 60 Hz, because 50 Hz is the default of both packages.
    @testset "uniform line" begin
        transposed_line = CoaxialFormulation(transposition = true)
        grounded(point, f) = flat_problem(; frequencies = [f])
        uniform = UncertainLines(
            Dict(1 => (
                problem = grounded, route = (line, point) -> [Section(line, point.length)],
                zbase = ZBASE)), transposed_line, BOX; f1 = 60)
        function meter(f, sequence)
            line = compute(grounded(NOMINAL, f), transposed_line)
            Z, Y = line.Z[:, :, 1], line.Y[:, :, 1]
            k = sequence isa ZeroSequence ? 2 : -1
            return Z[1, 1] + k * Z[1, 2], Y[1, 1] + k * Y[1, 2]
        end
        reference = PerLengthLine(meter, NOMINAL.length, ZBASE; f1 = 60)
        for h in (1, 5, 25), sequence in (PositiveSequence(), ZeroSequence())

            @test collect(pi_section(uniform, 1, h, sequence)) ≈
                  collect(line_parameters(reference, Dict{String, Any}(), h, sequence)) rtol = 1e-10
        end
    end

    # One computation serves the branches of one design and every length of their routes.
    @testset "shared line parameters" begin
        shared = UncertainLines(
            Dict(b => (
                     problem = cable, route = route, zbase = ZBASE, coordinates = (:rho,))
            for (b, route) in enumerate((solid, cross))),
            CoaxialFormulation(), BOX)
        CALLS[] = 0
        long = merge(NOMINAL, (length = 2NOMINAL.length,))
        short,
        twice = (pi_section(shared, 1, 5, PositiveSequence(), point)
        for point in (NOMINAL, long))
        @test twice[1] > 1.9short[1]
        pi_section(shared, 2, 5, PositiveSequence())
        @test CALLS[] == 1
    end

    # The line parameters are stored by the parameters that `coordinates` names. If `problem` received
    # the others too, it would keep their values at the first point computed: with the permittivity left
    # out, the susceptance was 10 % too low, without a message.
    @testset "parameter missing in coordinates" begin
        missing_rho = UncertainLines(
            Dict(1 => (
                problem = cable, route = solid, zbase = ZBASE, coordinates = (:length,))),
            CoaxialFormulation(), BOX)
        @test_throws "no field `rho`" pi_section(missing_rho, 1, 5, PositiveSequence())
    end

    # One cable with its sheath not grounded has two conductors, and row 2 of their `fortescue` is no
    # sequence of three phases.
    @testset "conductors of a route" begin
        function one_cable(point, f)
            problem = flat_problem(; frequencies = [f], grounded = false)
            system = build(
                CableSystem, problem.system.designs[1:1], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "one", line_length = 1.0)
            return LineParametersProblem(system, problem.earth; frequencies = [f])
        end
        open = UncertainLines(
            Dict(1 => (
                problem = one_cable, route = (line, point) -> [Section(line, 1.0e3)],
                zbase = ZBASE)), CoaxialFormulation(), BOX)
        @test_throws "a branch has three phases" pi_section(open, 1, 1, PositiveSequence())
    end

    # `solve_rhhc` computes points in parallel. In the one session of Gmsh they stopped with "Could not get
    # last error", after the finite elements of the nominal point.
    @testset "robust study with finite elements" begin
        case = read_case(joinpath(
            pkgdir(HarmonicPowerModels), "test/data/hpm/two_bus_example_hpf.m"))
        fem = UncertainLines(Dict(1 => (problem = cable, route = cross, zbase = ZBASE)), FEM(), BOX)
        angles = AngleUncertainty(support = Dict(5 => (-0.4, 0.4)), shape = (2.0, 2.0))
        CALLS[] = 0
        @test_throws "Give `UncertainLines` a `CoaxialFormulation`" solve_rhhc(
            harmonic_data(case; harmonics = [1, 5]), nothing,
            FundamentalPoint(Dict(), Dict(), Dict()), angles, fem)
        @test CALLS[] == 0
    end

    @testset "branch of a network" begin
        case = read_case(joinpath(
            pkgdir(HarmonicPowerModels), "test/data/hpm/two_bus_example_hpf.m"))
        branch = UncertainLines(
            Dict(1 => (problem = cable, route = cross, zbase = ZBASE)), CoaxialFormulation(), BOX)
        data = harmonic_data(case; harmonics = [1, 5], line_models = branch.lines(NOMINAL))
        for n in nw_ids(data)
            edge = edges(network(data))[1]
            h,
            sequence = harmonic_order(dimension(data), n),
            harmonic_sequence(dimension(data), n)
            stored = map(q -> first(nw_value(dimension(data), q, n)),
                (edge.r, edge.x, edge.g_shnt, edge.b_shnt))
            @test all(stored .== pi_section(branch, 1, h, sequence))
        end
    end

    @testset "explicit imports" begin
        name = :LineCableModelsHarmonicPowerModelsExt
        test_explicit_imports(Base.get_extension(LineCableModels, name),
            joinpath(pkgdir(LineCableModels), "ext", "$name.jl"))
    end
end
