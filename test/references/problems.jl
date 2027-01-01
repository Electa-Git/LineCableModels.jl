# Reference order: first the buried bare and insulated wire pairs and the two coaxial
# cases. The overhead and mixed bare-wire pairs and one overhead bare wire come next.
# Cables with sector-shaped conductors follow, then a pipe-type cable. The first two entries
# keep their positions.
const REFERENCES = let
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    # The wire cases take the copper of the materials library that their scripts read.
    library_copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    insulation = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))
    frequencies = 10.0 .^ range(-1, 7; length = 101)
    metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), library_copper))
    wires = [
        "two_bare_wires" => build(CableDesign, "bare_wire", metal),
        "two_insulated_wires" => build(CableDesign, "insulated_wire", metal,
            Solid(:core_insulation, offset(metal, 1.0e-3), insulation))]
    cases = [case => LineParametersProblem(
                 build(CableSystem, [design, design],
                     [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                     connections = [[:core => 1], [:core => 2]], id = case),
                 homogeneous(electric = (; rho = 0.1)); frequencies)
             for (case, design) in wires]
    for (case, strand) in (("coaxial_circular_strands", Circular(1.5e-3)),
        ("coaxial_rectangular_strands", Rectangular(3.0e-3, 3.0e-3)))
        courses = [helical.(
                       repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                           CircularPattern(n; r = 3.0e-3k)),
                       LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        core = Terminal(:core,
            Stranded(:core_fill, Circular(10.5e-3), air,
                [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
        semicon_inner = Solid(:core_semicon_inner, offset(core, 1.0e-3), semicon)
        main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
        semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
        sheath = Terminal(:sheath,
            Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
        bedding = Solid(:sheath_bedding, offset(sheath, 3.0e-3), polymer)
        armour = Terminal(:armour,
            Stranded(:armour_fill, offset(bedding, 4.0e-3), air,
                helical.(
                    repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                        CircularPattern(40; r = 26.5e-3)),
                    LayRatio(10), 26.5e-3)))
        design = build(CableDesign, "coaxial", core, semicon_inner, main, semicon_outer,
            sheath, bedding, armour,
            Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :sheath => 2, :armour => 3]], id = case)
        push!(cases,
            case => LineParametersProblem(
                system, homogeneous(electric = (; rho = 100, eps_r = 10));
                frequencies))
    end
    design = build(CableDesign, "bare_wire", metal)
    for (case, placements) in (
        ("overhead_bare_wires", [Placement(0.0, 1.0), Placement(1.0, 1.0)]),
        ("mixed_bare_wires", [Placement(0.0, 1.0), Placement(1.0, -1.0)]))
        system = build(CableSystem, [design, design], placements;
            connections = [[:core => 1], [:core => 2]], id = case)
        push!(cases,
            case => LineParametersProblem(system, homogeneous(electric = (; rho = 0.1)); frequencies))
    end
    system = build(CableSystem, [design], [Placement(0.0, 10.0)];
        connections = [[:core => 1]], id = "one_bare_wire")
    push!(cases,
        "one_bare_wire" => LineParametersProblem(
            system,
            homogeneous(electric = (; rho = 0.1)); frequencies))
    aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
    pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
    # The sector of a 1 kV cable of three cores. Its sides meet 1.1 mm / sin(60°) from its
    # center, where the insulations of three such cores touch.
    span, t = deg2rad(119.0), 1.1e-3
    sector = LineCableModels.SectorShaped(
        0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
    sector_core = Terminal(:core, Solid(:core, sector, aluminum))
    sector_insulation = Solid(:core_insulation, offset(sector_core, t), pvc)
    single = build(CableDesign, "insulated_sector", sector_core, sector_insulation,
        Solid(:jacket, offset(sector_insulation, 3.0e-3), pvc))
    system = build(CableSystem, [single], [Placement(0.0, -1.0)];
        connections = [[:core => 1]], id = "one_insulated_sector")
    push!(cases,
        "one_insulated_sector" => LineParametersProblem(system,
            homogeneous(electric = (; rho = 100, eps_r = 10)); frequencies))
    pe = Material(:insulator; electric = (; rho = 1.0e15, eps_r = 2.3))
    xlpe = Material(:insulator;
        electric = (; rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3))
    semiconductive = Material(:semicon; electric = (; rho = 0.06, eps_r = 1000.0))
    # A 220 kV single core whose conductor is six solid aluminum segments in a PE fill.
    segment = Solid(:segment,
        LineCableModels.SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), aluminum)
    milliken = let
        core = Terminal(:core,
            Stranded(:core_fill, Circular(31.15e-3), pe, repeat(segment, CircularPattern(6; r = 0.0))))
        binder = Solid(:binder, offset(core, 0.5e-3), pe)
        semicon_inner = Solid(:semicon_inner, offset(binder, 1.6e-3), semiconductive)
        main = Solid(:xlpe, offset(semicon_inner, 20.3e-3), xlpe)
        semicon_outer = Solid(:semicon_outer, offset(main, 1.3e-3), semiconductive)
        bedding_inner = Solid(:bedding_inner, offset(semicon_outer, 0.3e-3), pe)
        # The package's builder `wires`, since the local `wires` above is a list of designs.
        # The copper tape over the wires is 24 strips of 14.5 mm side by side, 96 % of the
        # circumference. With the wires, it closes the screen around the insulation.
        screen = LineCableModels.wires(bedding_inner, copper; shape = Circular(1.11e-3),
            n = 65, lay = LayRatio(5.5012442232492), fill = pe, tag = :screen)
        tape = LineCableModels.tape(screen, copper; w = 14.5e-3, t = 0.1e-3, n = 24,
            lay = LayRatio(5.5012442232492), fill = pe, tag = :tape)
        sheath = Terminal(:sheath, Group(screen, tape))
        bedding_outer = Solid(:bedding_outer, offset(sheath, 0.73e-3), pe)
        foil = Terminal(:foil, Solid(:foil, offset(bedding_outer, 0.2e-3), aluminum))
        build(CableDesign, "milliken_220kv", core, binder, semicon_inner, main,
            semicon_outer, bedding_inner, sheath, bedding_outer, foil,
            Solid(:jacket, offset(foil, 4.8e-3), pe))
    end
    # A 1 kV cable of three such sectors, each with its insulation, and a neutral of 30 wires.
    function insulated(name, θ)
        conductor = Terminal(name, Solid(name, sector, aluminum))
        return LineCableModels.resolve(Placement(0.0, 0.0, θ),
            Group(conductor,
                Solid(Symbol(name, :_insulation), offset(conductor, t), pvc)))
    end
    r_wire, r_center, r_outer = 0.79e-3, 14.36e-3, 17.25e-3
    three = let
        bundle = Enclosure(:filler, Circular(r_center - r_wire), pvc,
            [insulated(:a, 0.0), insulated(:b, 2π / 3), insulated(:c, 4π / 3)])
        strand = Circular(r_wire)
        neutral = Terminal(:neutral,
            Stranded(:neutral_fill, offset(bundle, 2r_wire), pvc,
                repeat(Solid(:neutral_wires, strand, copper),
                    CircularPattern(30, boundary(bundle), strand))))
        build(CableDesign, "NAYCWY_3x95_30x2_5", bundle, neutral,
            Solid(:jacket, offset(neutral, r_outer - r_center - r_wire), pvc))
    end
    # A 36 kV pipe-type cable of three round cores, after Høidalen 2013, Table 1. Each core
    # lies 2 × 28 mm / √3 from the center of the pipe, so that the insulations touch.
    pipe_aluminum = Material(:conductor; electric = (; rho = 3.365e-8, alpha = 0.00429))
    pipe_steel = Material(:conductor;
        electric = (; rho = 7.0e-8, mu_r = 10, alpha = 0.0045))
    a = 2 * 28.0e-3 / sqrt(3)
    function round_core(name, θ)
        conductor = Terminal(name,
            Solid(name, Circular(19.5e-3, Placement(a, 0.0)), pipe_aluminum))
        return LineCableModels.resolve(Placement(0.0, 0.0, θ),
            Group(conductor,
                Solid(Symbol(name, :_insulation), offset(conductor, 8.5e-3), xlpe)))
    end
    pipe = let
        bundle = Enclosure(:filler, Circular(62.0e-3), xlpe,
            [round_core(:a, 0.0), round_core(:b, 2π / 3), round_core(:c, 4π / 3)])
        steel_pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), pipe_steel))
        build(CableDesign, "pipe_type_3x1000", bundle, steel_pipe,
            Solid(:jacket, offset(steel_pipe, 5.0e-3), pe))
    end
    for (case, design, connections) in (
        ("milliken_solid_segments", milliken, [[:core => 1, :sheath => 2, :foil => 3]]),
        ("three_insulated_sectors", three, [[:a => 1, :b => 2, :c => 3, :neutral => 4]]),
        ("three_cores_steel_pipe", pipe, [[:a => 1, :b => 2, :c => 3, :pipe => 4]]))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)]; connections,
            id = case)
        push!(cases,
            case => LineParametersProblem(
                system, homogeneous(electric = (; rho = 100, eps_r = 10));
                frequencies))
    end
    cases
end

# Three single-core cables in a flat formation 1 m deep, of 18/30 kV and 630 mm². The sheaths
# have the indices 4 to 6.
function flat_problem(; frequencies)
    aluminium = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00403))
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    conductor = Terminal(:core, core(aluminium; r = 14.16e-3))
    main = insulation(conductor, polymer; t = 9.6e-3)
    shield = Terminal(:sheath, sheath(main, copper; t = 0.3e-3))
    design = build(CableDesign, "single_core", conductor, main, shield,
        jacket(shield, polymer; t = 2.5e-3))
    system = build(
        CableSystem, fill(design, 3), [Placement(x, -1.0) for x in (-0.2, 0.0, 0.2)];
        connections = [[:core => k, :sheath => k + 3] for k in 1:3], id = "flat")
    return LineParametersProblem(
        system,
        homogeneous(electric = (; rho = 100.0, eps_r = 10.0)); frequencies)
end

# The line parameters of the cores of three cables, each with a core and a sheath, with the sheaths
# grounded along the line.
# With `transposed`, the matrices are their means over the cyclic permutations of the phases, those of
# an ideal transposition.
function grounded_cores(line; transposed = false)
    cores = [1, 3, 5]
    mean(M) = sum(M[circshift(1:3, j), circshift(1:3, j)] for j in 0:2) / 3
    phases(M) = transposed ? mean(M) : M
    Z = stack(M -> phases(inv(inv(M)[cores, cores])), eachslice(line.Z; dims = 3))
    Y = stack(M -> phases(M[cores, cores]), eachslice(line.Y; dims = 3))
    return LineParameters{Float64}(
        Z, Y, line.frequencies, line.terminals[cores], line.formulation, line.trace)
end

# The numerical input of a problem in the computation of the coaxial formulation. It contains
# the data of the system, the circle of each cable and the cable of each conductor.
function coaxial_input(problem::LineParametersProblem)
    (; Engine) = LineCableModels
    formulation = CoaxialFormulation()
    options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation))
    return Engine.init(problem, formulation, options).input
end
