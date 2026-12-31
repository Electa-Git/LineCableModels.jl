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
    line = compute(flat_problem(; frequencies, grounded = false), CoaxialFormulation())
    return ExactPi(repeat(crossbonded(line, (500, 480, 520), :sheath), 8))
end
const CABLE = cable([50.0, 60.0])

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
function network(line, Vbase = SOURCE)
    P, Q = reim(-LOAD / get_Sbase())
    source = compile_bus(Library.SlackAlgebraic(; name = :source);
        vidx = 1, pf = pfSlack(; V = 1.0), Vbase = SOURCE)
    load = compile_bus(Library.PQLoad(; name = :load, Pset = P, Qset = Q);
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

    @testset "circuits without a PiLine" begin
        open = compute(flat_problem(; frequencies = [50.0], grounded = false), CoaxialFormulation())
        @test_throws "with its sheaths grounded in the route" compile_line(
            ExactPi(open); Vbase = 30.0, src = 1, dst = 2)
        @test_throws "the circuit has no frequency of 50.0 Hz" compile_line(
            cable([60.0]); Vbase = 30.0, src = 1, dst = 2)
    end

    @testset "explicit imports" begin
        name = :LineCableModelsPowerDynamicsExt
        test_explicit_imports(Base.get_extension(LineCableModels, name),
            joinpath(pkgdir(LineCableModels), "ext", "$name.jl"))
    end
end
