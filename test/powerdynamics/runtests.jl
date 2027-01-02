# The tests of the extension for PowerDynamics. They have a project of their own, because
# PowerDynamics installs more than 200 packages. Usage:
# `julia --project=test/powerdynamics test/powerdynamics/runtests.jl`.
using ExplicitImports: test_explicit_imports
using LineCableModels
using LineCableModels: Terminal, compute
using LinearAlgebra: dot
using PowerDynamics
using PowerDynamics: Library
using Test

include("../references/problems.jl")

# The cables of 30 kV laid flat, over 12 km with cross-bonded sheaths. The minor sections are unlike, so
# the two ends of the circuit differ.
function cable(frequencies)
    line = compute(flat_problem(; frequencies), CoaxialFormulation())
    return ExactPi(repeat(crossbonded(line, (500, 480, 520), :sheath), 8))
end
const CABLE = cable([50.0, 60.0])

# 3 km of the same cables with their sheaths grounded at both ends, and 9 km of an overhead line after them.
function cable_and_overhead(frequencies)
    wire = build(CableDesign,
        "wire",
        Terminal(:phase,
            Solid(:aluminium, Circular(0.012),
                Material(:conductor; electric = (; rho = 3.2e-8)))))
    tower = build(
        CableSystem, fill(wire, 3), [Placement(x, 12.0) for x in (-3.0, 0.0, 3.0)];
        connections = [[:phase => k] for k in 1:3], id = "tower")
    return map((flat_problem(; frequencies),
        LineParametersProblem(
            tower, homogeneous(electric = (; rho = 100.0)); frequencies))) do problem
        compute(problem, CoaxialFormulation())
    end
end

# The elements of the positive sequence in Ω and S. Three currents of the sequence through the series
# element of the last end give its impedance, and equal voltages at the two ends give the shunt
# admittances. The relations are between the phases, and `fortescue` is not in them.
function elements(circuit, k)
    a = cis(2π / 3)
    t = [1, a^2, a]
    return (z = dot(t, circuit.Yseries.last[:, :, k] \ t) / 3,
        y1 = dot(t, circuit.Yshunt.first[:, :, k] * t) / 3,
        y2 = dot(t, circuit.Yshunt.last[:, :, k] * t) / 3)
end

# A source of 30 kV and a load of 20 MW and 5 Mvar on a bus with the base `Vbase` in kV. The buses are
# declared as in the examples of PowerDynamics. It solves the power flow with the models given as `pf`,
# which do not receive the `Vbase` of their bus.
const SOURCE, LOAD = 30.0, 20.0 + 5.0im
function network(line, Vbase = SOURCE; model = nothing)
    P, Q = reim(-LOAD / get_Sbase())
    source = compile_bus(Library.SlackAlgebraic(; name = :source);
        vidx = 1, pf = pfSlack(; V = 1.0), Vbase = SOURCE)
    load = compile_bus(
        something(model, Library.PQLoad(; name = :load, Pset = P, Qset = Q));
        vidx = 2, pf = pfPQ(; P, Q), Vbase)
    return Network([source, load], [line])
end
function load_voltage(network::Network)
    return initialize_from_pf(network; verbose = false)[VIndex(2, :busbar₊u_kV)]
end

# The voltage at the load in kV, by the equations of the two-port: the current of the load at the last end
# is that of its shunt and of the series element.
function load_voltage((; z, y2)::NamedTuple)
    V = complex(SOURCE)
    for _ in 1:100
        V = SOURCE - z * (conj(LOAD / V) + y2 * V)
    end
    return abs(V)
end

# The currents into the two ends of a line in A, for 1 V of the positive sequence at its first end and zero
# at its last, at the frequency `f` in Hz. PowerDynamics computes in a frame that rotates at 50 Hz, and the
# currents of a line are positive out of it.
function currents(state, f)
    response = linearize_component(state, EIndex(1))(2π * im * (f - 50)) * [1, -im, 0, 0]
    return -response[[1, 3]] / (SOURCE^2 / get_Sbase())
end

@testset "PowerDynamics extension" begin
    reference = elements(CABLE, 1)

    @testset "elements in per unit" begin
        line = compile_line(CABLE; Vbase = 33.0, src = 1, dst = 2)
        value(name) = get_default(line, Symbol(:piline₊, name))
        zbase = 33.0^2 / 100
        (; z, y1, y2) = reference
        @test complex(value(:R), value(:X)) * zbase ≈ z rtol = 1e-10
        @test complex(value(:G_src), value(:B_src)) / zbase ≈ y1 rtol = 1e-10
        @test complex(value(:G_dst), value(:B_dst)) / zbase ≈ y2 rtol = 1e-10
    end

    # The line had the voltage base of its buses, and that of the models given as `pf` is 1 kV. The power flow
    # stopped, and beside an overhead line it gave 0.937 per unit for 0.982, without a message.
    @testset "power flow" begin
        line = compile_line(CABLE; Vbase = 30.0, src = 1, dst = 2)
        @test load_voltage(network(line)) ≈ load_voltage(reference) rtol = 1e-8
        # The current was 12.2 kA for 0.408 kA in a line without the base at its ends.
        state = solve_powerflow(network(line); verbose = false)
        @test state[EIndex(1, :dst₊i_kA)] ≈ abs(LOAD) / (√3 * load_voltage(reference)) rtol = 1e-8
    end

    # The bases of two buses can differ at the border of two grids, such as 380 kV and 400 kV.
    @testset "buses with unlike bases" begin
        cable = Library.PiLine(CABLE; name = :cable, Vbase = 30.0, r_dst = 33 / 30)
        @test load_voltage(network(compile_line(cable; src = 1, dst = 2), 33.0)) ≈
              load_voltage(reference) rtol = 1e-8
    end

    # PowerDynamics stores its frequency in rad/s and returns 59.99999999999999 Hz here.
    @testset "network of 60 Hz and 250 MVA" begin
        try
            set_fbase!(60)
            set_Sbase!(250)
            line = compile_line(CABLE; Vbase = 30.0, src = 1, dst = 2)
            @test load_voltage(network(line)) ≈ load_voltage(elements(CABLE, 2)) rtol = 1e-8
        finally
            set_fbase!()
            set_Sbase!()
        end
    end

    # The sequences were transformed a second time while they had the type of a circuit of conductors.
    @testset "circuit in sequences" begin
        line = compile_line(fortescue(CABLE); Vbase = 30.0, src = 1, dst = 2)
        @test load_voltage(network(line)) ≈ load_voltage(reference) rtol = 1e-8
    end

    # The line follows the exact circuit of the whole route up to 2.5 kHz. A load of constant power is unstable
    # at the end of any line whose currents are states, so the load has a constant impedance.
    @testset "line in sections" begin
        frequencies = sort([50.0; exp10.(range(0, log10(5000); length = 40)); 250.0; 1000.0;
                            2500.0])
        cable, overhead = cable_and_overhead(frequencies)
        whole = ExactPi([bothends(cable, 3e3, :sheath); Section(overhead, 9e3, [1, 3, 5])])
        line = compile_line(
            [fill(NominalPi(bothends(cable, 1.5e3, :sheath)), 2);
             fill(NominalPi(overhead; line_length = 3e3), 3)]; Vbase = SOURCE, src = 1, dst = 2)
        state = initialize_from_pf(
            network(line; model = Library.ConstantYLoad(; name = :load)); verbose = false)
        @test isfixpoint(state)
        @test is_linear_stable(state)
        at(f) = elements(whole, findfirst(==(f), frequencies))
        @test state[VIndex(2, :busbar₊u_kV)] ≈ load_voltage(at(50)) rtol = 1e-5
        @testset "$f Hz" for (f, rtol) in
                             ((50, 1e-5), (250, 2e-4), (1000, 1e-3), (2500, 1e-2))
            (; z, y1) = at(f)
            @test currents(state, f) ≈ [1 / z + y1, -1 / z] rtol = rtol
        end
    end

    # With one frequency, the resistance, the inductance and the capacitance are constant.
    @testset "sections at one frequency" begin
        circuit = NominalPi(bothends(first(cable_and_overhead([50.0])), 3e3, :sheath))
        line = compile_line([circuit]; Vbase = SOURCE, src = 1, dst = 2)
        state = initialize_from_pf(network(line); verbose = false)
        (; z, y1, y2) = elements(circuit, 1)
        for f in (50, 1000)
            Z = complex(real(z), imag(z) * f / 50) / 2
            Y = complex(real(y1 + y2), imag(y1 + y2) * f / 50)
            last = -1 / (2Z + Z^2 * Y)
            @test currents(state, f) ≈ [-last * (1 + Z * Y), last] rtol = 1e-8
        end
    end

    @testset "sections with unlike frequencies" begin
        @test_throws "must have the same frequencies" compile_line(
            [cable([50.0]), cable([50.0, 60.0])]; Vbase = 30.0, src = 1, dst = 2)
    end

    @testset "circuits without a PiLine" begin
        open = compute(flat_problem(; frequencies = [50.0]), CoaxialFormulation())
        @test_throws "with its sheaths grounded in the route" compile_line(
            ExactPi(open; line_length = 1.0e4); Vbase = 30.0, src = 1, dst = 2)
        @test_throws "the circuit has no frequency of 50.0 Hz" compile_line(
            cable([60.0]); Vbase = 30.0, src = 1, dst = 2)
    end

    @testset "explicit imports" begin
        name = :LineCableModelsPowerDynamicsExt
        test_explicit_imports(Base.get_extension(LineCableModels, name),
            joinpath(pkgdir(LineCableModels), "ext", "$name.jl"))
    end
end
