using LinearAlgebra: norm

# A touching trefoil of single-core cables buried at 1 m, of core radius, insulation
# thickness and earth resistivity p, at 50 Hz.
function trefoil_problem(p)
    rc, t, ρ = p
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    metal = Terminal(:core, Solid(:core_metal, Circular(rc), copper))
    shield = Terminal(:sheath,
        Solid(:sheath_copper, Tubular(rc + t, rc + t + 1.0e-3), copper))
    design = build(CableDesign, "single_core", metal,
        Solid(:core_insulation, offset(metal, t), polymer), shield,
        Solid(:sheath_jacket, offset(shield, 3.0e-3), polymer))
    places = trefoil(design; spacing = 2r_ex(boundary(design)), at = Placement(0.0, -1.0))
    system = build(CableSystem, [design, design, design], places;
        connections = [
            [:core => 1, :sheath => 4], [:core => 2, :sheath => 5], [
                :core => 3, :sheath => 6]],
        id = "trefoil", line_length = 1000.0)
    return LineParametersProblem(system, homogeneous(electric = (; rho = ρ)); frequencies = [50.0])
end

# An overhead line of three phases and an earth wire, of phase radius, earth-wire radius
# and earth resistivity p, at 50 Hz.
function overhead_problem(p)
    rw, re, ρ = p
    aluminium = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00403))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    phase = build(CableDesign, "phase",
        Terminal(:core, Solid(:core_metal, Circular(rw), aluminium)))
    shield = build(CableDesign, "earth_wire",
        Terminal(:core, Solid(:core_metal, Circular(re), steel)))
    places = [Placement(-4.0, 12.0), Placement(0.0, 12.0), Placement(4.0, 12.0),
        Placement(0.0, 17.0)]
    system = build(CableSystem, [phase, phase, phase, shield], places;
        connections = [[:core => 1], [:core => 2], [:core => 3], [:core => 0]],
        id = "line", line_length = 1000.0)
    return LineParametersProblem(system, homogeneous(electric = (; rho = ρ)); frequencies = [50.0])
end

# The real and imaginary parts of Z, then of Y.
function line_parameters(problem, formulation, p)
    result = compute(problem(p), formulation)
    return vcat(vec(real(result.Z)), vec(imag(result.Z)), vec(real(result.Y)),
        vec(imag(result.Y)))
end

@testset "ForwardDiff through compute" begin
    trefoil_inputs = [10.0e-3, 8.0e-3, 100.0]
    @testset "$label" for (label, problem, p0, formulation) in (
        ("trefoil, default", trefoil_problem, trefoil_inputs, CoaxialFormulation()),
        ("trefoil, :pollaczek1926", trefoil_problem, trefoil_inputs,
            CoaxialFormulation(earth_impedance = :pollaczek1926)),
        ("trefoil, :papadopoulos2010", trefoil_problem, trefoil_inputs,
            CoaxialFormulation(earth_impedance = :papadopoulos2010,
                earth_admittance = :papadopoulos2010)),
        ("trefoil, :saad1996", trefoil_problem, trefoil_inputs,
            CoaxialFormulation(earth_impedance = :saad1996)),
        ("trefoil, :xue2018", trefoil_problem, trefoil_inputs,
            CoaxialFormulation(earth_impedance = :xue2018, earth_admittance = :xue2018)),
        ("line, default", overhead_problem, [12.0e-3, 5.0e-3, 100.0], CoaxialFormulation()))
        J = ForwardDiff.jacobian(p -> line_parameters(problem, formulation, p), p0)
        @test !any(isnan, J)
        Z = 1:(size(J, 1) ÷ 2)
        Y = (size(J, 1) ÷ 2 + 1):size(J, 1)
        # The loop compares Y for the two radii alone. Its derivative with respect to the
        # earth resistivity is below the error of the central difference.
        for (i, rows) in ((1, Z), (2, Z), (3, Z), (1, Y), (2, Y))
            h = 1.0e-6 * p0[i]
            up = [k == i ? p0[k] + h : p0[k] for k in 1:3]
            down = [k == i ? p0[k] - h : p0[k] for k in 1:3]
            central = (line_parameters(problem, formulation, up) -
                       line_parameters(problem, formulation, down)) / 2h
            @test norm(J[rows, i] - central[rows]) <= 1.0e-6 * norm(central[rows])
        end
    end
end

# The circuit of the sequences of the overhead line, of phase radius, earth-wire radius, earth
# resistivity and length of the first section p.
@testset "the circuit of the sequences has the derivatives of its inputs" begin
    function elements(p)
        line = compute(overhead_problem(p[1:3]), CoaxialFormulation())
        circuit = fortescue(ExactPi([Section(line, ℓ) for ℓ in (p[4], 5.0e4)]))
        return reduce(vcat,
            [M[i, i, :]
             for M in (resistance(circuit).first, reactance(circuit).last,
                susceptance(circuit).last)
             for i in 1:3])
    end
    p0 = [12.0e-3, 5.0e-3, 100.0, 1.0e5]
    J = ForwardDiff.jacobian(elements, p0)
    for i in 1:4, rows in (1:6, 7:9)

        h = [k == i ? 1.0e-4 * p0[k] : 0.0 for k in 1:4]
        central = (elements(p0 + h) - elements(p0 - h))[rows] / 2h[i]
        @test norm(J[rows, i] - central) <= 1.0e-6 * norm(central)
    end
end

# The trefoil over a layered earth whose upper resistivity is p, at 1 MHz, where the
# equivalent resistivity of :xue2021 is negative.
function layered_problem(p)
    ρ = only(p)
    T = typeof(ρ)
    earth = EarthModel((EarthLayer(electric = (; rho = T(Inf))),
        EarthLayer(electric = (; rho = ρ, eps_r = 4.0), thickness = 1.0),
        EarthLayer(electric = (; rho = T(2000), eps_r = 30.0), thickness = 20.0), EarthLayer(
            electric = (; rho = T(10), eps_r = 60.0), thickness = 3.0),
        EarthLayer(electric = (; rho = T(300), eps_r = 8.0))))
    return LineParametersProblem(trefoil_problem([10.0e-3, 8.0e-3, 100.0]).system, earth;
        frequencies = [1.0e6])
end

@testset "a negative equivalent resistivity of a Dual problem warns on its nominal value" begin
    formulation = CoaxialFormulation(equivalent_earth = :xue2021)
    J = @test_logs (:warn, r"the equivalent earth of :xue2021") ForwardDiff.jacobian(
        p -> line_parameters(layered_problem, formulation, p), [50.0])
    @test all(isfinite, J)
end

# Two half-round cores with 1.6 mm of insulation under a screen. The inputs are the span of the cores and
# the relative permittivity of the insulation of each. The closed form of the sectors took that of the
# first core for both, without the derivative of the other. A half-round span threw a `DomainError`.
function half_round_problem(p)
    span, permittivities... = p
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
    parts = map((:a, :b), permittivities, (0.0, Float64(π))) do name, ε, φ
        shape = LineCableModels.SectorShaped(0, 8.0e-3, span, 0, 1.0e-3, Placement(0, 0))
        metal = Terminal(name, Solid(name, shape, copper))
        LineCableModels.resolve(Placement(1.65e-3 * cos(φ), 0.0, φ),
            Group(metal,
                Solid(Symbol(name, :_insulation), offset(metal, 1.6e-3),
                    Material(:insulator; electric = (; rho = Inf, eps_r = ε)))))
    end
    room = Enclosure(:filler, Circular(12.25e-3), pvc, collect(parts))
    design = build(CableDesign, "half_round", room,
        Terminal(:screen, Solid(:screen, offset(room, 1.0e-3), copper)))
    system = build(CableSystem, [design], [Placement(0, -1)];
        connections = [[:a => 1, :b => 2, :screen => 3]], id = "half_round", line_length = 1.0)
    return LineParametersProblem(system, homogeneous(electric = (; rho = 100.0)); frequencies = [50.0])
end

@testset "half-round cores have the derivatives of their span and of each insulation" begin
    at(p) = imag(compute(half_round_problem(p), CoaxialFormulation()).Y[1, 1, 1])
    p0 = [Float64(π), 2.4, 2.4]
    J = ForwardDiff.gradient(at, p0)
    for (i, h) in ((1, 1.0e-4), (2, 1.0e-4), (3, 1.0e-4))
        step(k) = at([j == i ? p0[j] + k * h : p0[j] for j in 1:3])
        @test J[i] ≈ (step(1) - step(-1)) / 2h rtol = 1.0e-3
    end
    @test J[2] > 2J[3] > 0
end

# The segments of Milliken's conductor touch. The fit is checked when the design is built, and
# the segments mapped to Dual numbers are read as they are.
@testset "a reference of touching segments mapped to Dual numbers reduces" begin
    reference = Dict(REFERENCES)["milliken_solid_segments"]
    problem = map(x -> ForwardDiff.Dual(x, 1.0), reference)
    @test CableData(problem.system) isa CableData{<:ForwardDiff.Dual}
end

# Each quantity of the check is the hull of the nominal values.
@testset "the check reads the nominal values of a Dual problem" begin
    Engine = LineCableModels.Engine
    problem = trefoil_problem(ForwardDiff.Dual.([10.0e-3, 8.0e-3, 100.0], 1.0))
    formulation = CoaxialFormulation()
    input = coaxial_input(problem)
    given = @inferred Engine.domain(problem, formulation.options)
    tubes = @inferred Engine.domain(input, problem)
    presented = merge(given, tubes)
    @test all(eltype(presented[key]) === Float64 for key in keys(presented))
    @test (@inferred LineCableModels.validate(presented, formulation)) === presented
    JET.@test_opt target_modules=(LineCableModels,) Engine.domain(problem, formulation.options)
    JET.@test_opt target_modules=(LineCableModels,) Engine.domain(input, problem)
    JET.@test_opt target_modules=(LineCableModels,) LineCableModels.validate(presented, formulation)
end

# The cores of a pipe-type cable, each 3 mm off the origin of its own turned frame. Each member
# lies on the centroid of its core, which the core radius does not move, and its tube ends at
# that radius.
@testset "a member off the origin of its frame has the derivatives of its core radius" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
    steel = Material(:conductor; electric = (; rho = 7.0e-8, mu_r = 10.0, alpha = 0.0045))
    function input(r)
        members = map(zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3))) do (n, θ)
            conductor = Terminal(n,
                Solid(n, Circular(r, Placement(3.0e-3, 0.0)), copper))
            return LineCableModels.resolve(
                Placement(30.0e-3 * cos(θ), 30.0e-3 * sin(θ), θ),
                Group(conductor,
                    Solid(Symbol(n, :_insulation), offset(conductor, 4.0e-3), polymer)))
        end
        bundle = Enclosure(:fill, Circular(62.0e-3), polymer, members)
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "pipe", bundle, pipe,
            Solid(:coating, offset(pipe, 5.0e-3), polymer))
        return CableData(design)
    end
    axis_partials = ForwardDiff.derivative(
        r -> reduce(vcat, [collect(LineCableModels.centroid(member))
                           for member in input(r).members]), 10.0e-3)
    @test all(iszero, axis_partials)
    tube_partials = ForwardDiff.derivative(
        r -> [row.r_ex
              for row in conductors(input(r))[1:3]], 10.0e-3)
    @test all(==(1), tube_partials)
end

# A core of seven wires in a steel pipe, at the three positions of a three-core cable. At one
# of them the centre wire lies on the computed axis to the bit. Its distance from the axis then
# takes the derivative zero.
@testset "a member of seven wires has the derivatives of its wire radius" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
    steel = Material(:conductor; electric = (; rho = 7.0e-8, mu_r = 10.0, alpha = 0.0045))
    function stranded(r, θ)
        strand = Terminal(:a,
            Stranded(:a_fill, Circular(3r), polymer,
                [Solid(:a_centre, Circular(r), copper);
                 repeat(Solid(:a_wires, Circular(r), copper),
                     CircularPattern(6; r = 2r))]))
        member = Group(strand, Solid(:a_insulation, offset(strand, 3.0e-3), polymer))
        bundle = Enclosure(:fill, Circular(45.0e-3), polymer,
            [LineCableModels.resolve(Placement(22.0e-3 * cos(θ), 22.0e-3 * sin(θ)), member)])
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "stranded", bundle, pipe,
            Solid(:coating, offset(pipe, 5.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:a => 1, :pipe => 2]], id = "stranded", line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [50.0])
        return compute(problem, CoaxialFormulation())
    end
    for θ in (0.0, 2π / 3, 4π / 3)
        result = stranded(ForwardDiff.Dual(3.0e-3, 1.0), θ)
        @test all(isfinite(ForwardDiff.partials(part(q))[1])
        for Q in (result.Z, result.Y) for q in Q for part in (real, imag))
        # The reference is a central difference of two Float64 runs 1e-8 m apart. Its own
        # error is the round-off of those runs: ε |Z| / (h |Z′|) = 2.7e-11 for each unit
        # ε = 1.1e-16 of round-off in Z. The bound leaves room for 368 such units.
        up, down = stranded(3.0e-3 + 1.0e-8, θ), stranded(3.0e-3 - 1.0e-8, θ)
        slope = (real(up.Z[1, 1, 1]) - real(down.Z[1, 1, 1])) / 2.0e-8
        partial = ForwardDiff.partials(real(result.Z[1, 1, 1]))[1]
        @test isapprox(partial, slope; rtol = 1.0e-8)
    end
end

# The lay at radius zero preserves the strand's resistivity and its zero partial.
@testset "a lay over a strand at the radius 0 keeps it straight at a Dual radius" begin
    r = ForwardDiff.Dual(3.0e-3, 1.0)
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    strand = repeat(Solid(:core_metal, Circular(r), copper), CircularPattern(1; r = 0))
    metal = Terminal(:core, only(helical(strand, LayRatio(12), 0)))
    laid = build(CableDesign, "laid_wire", metal,
        Solid(:core_insulation, offset(metal, 1.0e-3), polymer))
    metal = Terminal(:core, only(strand))
    straight = build(CableDesign, "straight_wire", metal,
        Solid(:core_insulation, offset(metal, 1.0e-3), polymer))
    strand = first(regions(laid))
    @test isempty(strand.helices)
    @test overlength(strand) == 1
    rho = only(conductors(CableData(laid))).material.electric.ρ
    expected = only(conductors(CableData(straight))).material.electric.ρ
    @test ForwardDiff.value(rho) == ForwardDiff.value(expected)
    @test ForwardDiff.partials(rho) == ForwardDiff.partials(expected)
    @test iszero(ForwardDiff.partials(rho)[1])
end

# The matrices agree for both declarations of the centre strand.
# Their values and partials agree separately.
@testset "seven laid wires agree with a straight centre strand at a Dual radius" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
    r = ForwardDiff.Dual(3.0e-3, 1.0)
    results = map((true, false)) do centre_laid
        centre = repeat(Solid(:core_centre, Circular(r), copper),
            CircularPattern(1; r = 0))
        course = helical.(
            repeat(Solid(:core_wires, Circular(r), copper), CircularPattern(6; r = 2r)),
            LayRatio(12), 2r)
        conductor = Terminal(:core,
            Stranded(:core_fill, Circular(3r), polymer,
                [centre_laid ? helical(centre, LayRatio(12), 0) : centre; course]))
        design = build(CableDesign, "core", conductor,
            Solid(:core_insulation, offset(conductor, 3.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1]], id = "core", line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [50.0, 1.0e3, 1.0e5])
        compute(problem, CoaxialFormulation())
    end
    laid, straight = results
    for (a, b) in ((laid.Z, straight.Z), (laid.Y, straight.Y))
        @test all(isfinite(ForwardDiff.value(part(q))) &&
                  all(isfinite, ForwardDiff.partials(part(q)))
        for Q in (a, b) for q in Q for part in (real, imag))
        @test all(ForwardDiff.value(part(q)) == ForwardDiff.value(part(p))
        for (q, p) in zip(a, b) for part in (real, imag))
        @test all(ForwardDiff.partials(part(q)) == ForwardDiff.partials(part(p))
        for (q, p) in zip(a, b) for part in (real, imag))
    end
end
