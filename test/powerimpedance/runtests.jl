# The tests of the extension for PowerImpedance. They have a project of their own, because
# PowerImpedance installs more than 300 packages. Usage:
# `julia --project=test/powerimpedance test/powerimpedance/runtests.jl`.
using ExplicitImports: test_explicit_imports
using LineCableModels
using LineCableModels: Terminal
using PowerImpedance
using PowerImpedance: compute, impedance
using PowerImpedance.NetworkBuilder: Bus, NetworkBuilder, define
using Test

include("../references/problems.jl")

const EARTH = homogeneous(electric = (; rho = 100.0))

# Three cables of 30 kV laid flat over 10 km, with grounded sheaths, and the first two as a link in
# direct current.
const FLAT = flat_problem(; frequencies = [50.0], line_length = 1.0e4).system
const LINK = build(CableSystem, FLAT.designs[1:2], FLAT.placements[1:2];
    connections = [[:core => k, :sheath => 0] for k in 1:2], id = "link", line_length = 1.0e4)

# A source of 30 kV, a line and a load of 4.5 Ω per phase. The load is large because PowerImpedance solves
# the power flow to 1e-6 of 1000 MVA.
function network(line)
    elements = (grid = ac_source(v = 30 * sqrt(2 / 3)), line,
        load = impedance(z = 4.5, conductors = 3))
    topology = (
        Bus(:sending; ports = ((:grid, :ac), (:line, :side1)), domain = ACDQ),
        Bus(:receiving; ports = ((:line, :side2), (:load, :side1)), domain = ACDQ),
        Bus(:gnd; ports = ((:load, :side2),), domain = ACDQ))
    return define(elements, topology; options = (; voltageBase = 30 / sqrt(3)))
end

# The two-port matrix of a uniform line by the functions of a matrix, which `ExactPi` does not use.
function twoport(Z, Y, ℓ)
    Γ = sqrt(Z * Y)
    C, S = cosh(Γ * ℓ), sinh(Γ * ℓ)
    return [C Γ\S*Z; Z\Γ*S Z\C*Z]
end

@testset "PowerImpedance extension" begin
    formulation = CoaxialFormulation(earth_impedance = :wedepohl1973)
    line = PowerImpedance.cable(FLAT, EARTH, formulation; temperature = 60.0)

    # In the dq frame below 50 Hz the network is evaluated at negative frequencies.
    @testset "two-port at $f Hz" for f in (50.0, 5.0e3)
        problem = LineParametersProblem(FLAT, EARTH; temperature = 60.0, frequencies = [f])
        (; Z, Y) = LineCableModels.compute(problem, formulation)
        reference = twoport(Z[:, :, 1], Y[:, :, 1], FLAT.line_length)
        @test PowerImpedance.eval_abcd(line, 2π * f * im) ≈ reference rtol = 1e-9
        @test PowerImpedance.eval_abcd(line, -2π * f * im) ≈ conj(reference) rtol = 1e-9
        @test all(PowerImpedance.eval_parameters(line, -2π * f * im) .≈
                  (conj(Z[:, :, 1]), conj(Y[:, :, 1])))
    end

    # The phases are the conductors in the order of `connections`, whatever their indices.
    @testset "order of the phases" begin
        system = build(CableSystem, FLAT.designs, FLAT.placements;
            connections = [[:core => k, :sheath => 0] for k in (2, 1, 3)], id = "order",
            line_length = FLAT.line_length)
        reordered = PowerImpedance.cable(system, EARTH, formulation; temperature = 60.0)
        @test PowerImpedance.eval_abcd(reordered, 100π * im) ≈
              PowerImpedance.eval_abcd(line, 100π * im) rtol = 1e-12
    end

    # The line of 50 km with two earth wires that PowerImpedance compares with PSCAD, with its data. The
    # tolerances are 1 % of the largest admittance and 0.1°. The heights are those of the towers less two
    # thirds of the sag of 10 m.
    @testset "overhead line of PSCAD" begin
        function wire(r, R)
            metal = Material(:conductor; electric = (; rho = R * π * r^2))
            return build(CableDesign, "wire", Terminal(:wire, Solid(:wire, Circular(r), metal)))
        end
        phase, shield = wire(0.015, 0.063e-3), wire(0.0062, 0.92e-3)
        positions = [[Placement(x, 30 - 20 / 3) for x in (-10.0, 0.0, 10.0)];
                     [Placement(x, 37.5 - 20 / 3) for x in (-3.25, 3.25)]]
        tower = build(CableSystem, [phase, phase, phase, shield, shield], positions;
            connections = [[:wire => k <= 3 ? k : 0] for k in 1:5], id = "tower",
            line_length = 50.0e3)
        overhead = overhead_line(tower, EARTH, CoaxialFormulation(earth_impedance = :carson1926))
        file = joinpath(pkgdir(PowerImpedance), "test", "data", "data_OHL_validation.txt")
        for row in Iterators.drop(eachline(file), 1)
            f, entries... = parse.(ComplexF64, split(replace(row, r"[()]" => "")))
            reference = transpose(reshape(entries, 4, 4))
            Y = NetworkBuilder.admittance(overhead, 2π * real(f) * im, :dq)
            @test abs.(Y)≈abs.(reference) rtol=0.01 norm=x->maximum(abs, x)
            @test maximum(abs, angle.(Y ./ reference)) < deg2rad(0.1)
        end
    end

    # The cables `FLAT` as a line of PowerImpedance. Its earth-return impedance is that of Wedepohl, and
    # its impedance of the core is an approximation of the Bessel functions. At the two frequencies
    # below and in the scan, the difference is less than 0.3 %.
    @testset "cable of PowerImpedance" begin
        reference = PowerImpedance.cable(; length = 1.0e4,
            positions = [(-0.2, 1.0), (0.0, 1.0), (0.2, 1.0)],
            C1 = Conductor(rₒ = 14.16e-3, ρ = 2.8264e-8),
            I1 = Insulator(rᵢ = 14.16e-3, rₒ = 23.76e-3, ϵᵣ = 2.3),
            C2 = Conductor(rᵢ = 23.76e-3, rₒ = 24.06e-3, ρ = 1.7241e-8),
            I2 = Insulator(rᵢ = 24.06e-3, rₒ = 26.56e-3, ϵᵣ = 2.3),
            earth_parameters = (1.0, 1.0, 100.0))
        wedepohl = PowerImpedance.cable(FLAT, EARTH, CoaxialFormulation(earth_impedance = :wedepohl1973))
        for f in (50.0, 1.0e5)
            Z, Y = PowerImpedance.eval_parameters(wedepohl, 2π * f * im)
            Zr, Yr = PowerImpedance.eval_parameters(reference, 2π * f * im)
            @test Z≈Zr rtol=0.003
            @test Y≈Yr rtol=1e-10
        end
        scans = map((wedepohl, reference)) do line
            problem = PowerImpedanceProblem(
                network(line); nodes = [:receivingd, :receivingq],
                frequency_range = (5.0, 5000.0, 31))
            return compute(problem, NodalImpedance()).response
        end
        @test scans[1]≈scans[2] rtol=0.003
    end

    # The power of the source by the π circuit of the positive sequence.
    @testset "power flow" begin
        problem = LineParametersProblem(FLAT, EARTH; temperature = 60.0, frequencies = [50.0])
        circuit = fortescue(ExactPi(LineCableModels.compute(problem, CoaxialFormulation())))
        z = LineCableModels.impedance(circuit).last[2, 2, 1]
        y = admittance(circuit).last[2, 2, 1]
        state = compute(PowerFlowProblem(network(line)), ACDCPowerFlow())
        (; p, q) = state.operating_point[:grid].ac
        @test complex(p, q)≈-30.0^2 * conj(y + 1 / (z + 1 / (y + 1 / 4.5))) rtol=1e-6
    end

    # PowerImpedance evaluates a line in direct current at 1.6e-7 Hz. The branch of a loop of 1 Ω has
    # 0.5 Ω per pole.
    @testset "link in direct current" begin
        resistance(line) = first(convert(
            define(
                (source = dc_source(v = 60.0), line = line,
                    load = impedance(z = 45.0, conductors = 1)),
                (Bus(:sending; ports = ((:source, :dc), (:line, :side1))),
                    Bus(:receiving; ports = ((:line, :side2), (:load, :side1))),
                    Bus(:gnd; ports = ((:load, :side2),)))),
            PowerImpedance.PMACDC))["branchdc"]["1"]["r"]
        link = PowerImpedance.cable(LINK, EARTH, CoaxialFormulation())
        loop = impedance(z = 1.0, conductors = 1)
        @test resistance(link) / resistance(loop) * 0.5≈2.8264e-8 / (π * 14.16e-3^2) * 1.0e4 rtol=1e-6
    end

    @testset "lines that PowerImpedance does not have" begin
        sheaths = flat_problem(; frequencies = [50.0], grounded = false).system
        @test_throws "Connect its sheaths and earth wires to the index 0" PowerImpedance.cable(
            sheaths, EARTH, CoaxialFormulation())
        @test_throws "Give a formulation without `modes`" overhead_line(
            FLAT, EARTH, CoaxialFormulation(modes = :fan2009))
    end

    @testset "explicit imports" begin
        name = :LineCableModelsPowerImpedanceExt
        # PowerImpedance 0.4 does not declare public the names by which a line is defined. `circuit` is
        # an internal function of this package.
        test_explicit_imports(Base.get_extension(LineCableModels, name),
            joinpath(pkgdir(LineCableModels), "ext", "$name.jl");
            all_explicit_imports_are_public = (;
                ignore = (:Transmission_line, :circuit, :eval_abcd, :eval_parameters)))
    end
end
