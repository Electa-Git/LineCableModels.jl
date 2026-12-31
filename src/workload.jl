# The precompile workload. Julia compiles the methods that the cables below call and stores
# them with the package. The loop at the end makes the data of each cable and computes its line
# parameters at one frequency.
@setup_workload begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
    air = Material(:insulator; electric = (; rho = Inf))
    earth = homogeneous(electric = (; rho = 100.0))
    @compile_workload begin
        cables = Pair{<:CableDesign, Vector{Pair{Symbol, Int}}}[]
        # A bare wire, then the wire with its insulation.
        wire = Terminal(:core, Solid(:core, Circular(0.0425), copper))
        push!(cables, build(CableDesign, "bare", wire) => [:core => 1])
        push!(cables,
            build(CableDesign, "insulated", wire,
                Solid(:insulation, offset(wire, 1.0e-3), xlpe)) => [:core => 1])
        # A stranded core under a sheath and an armour of wires. The core takes round wires
        # first and rectangular ones second.
        for strand in (Circular(1.5e-3), Rectangular(3.0e-3, 3.0e-3))
            courses = [helical.(
                           repeat(Solid(:core_strands, strand, copper),
                               CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                       for (k, n) in enumerate((6, 12, 18))]
            core = Terminal(:core,
                Stranded(:core_fill, Circular(10.5e-3), air,
                    [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
            semicon_inner = Solid(:semicon_inner, offset(core, 1.0e-3), semicon)
            insulation = Solid(:insulation, offset(semicon_inner, 8.0e-3), xlpe)
            semicon_outer = Solid(:semicon_outer, offset(insulation, 1.0e-3), semicon)
            sheath = Terminal(:sheath, Solid(:sheath, Tubular(20.5e-3, 21.5e-3), copper))
            bedding = Solid(:bedding, offset(sheath, 3.0e-3), xlpe)
            armour = Terminal(:armour,
                Stranded(:armour_fill, offset(bedding, 4.0e-3), air,
                    helical.(
                        repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3)), LayRatio(10), 26.5e-3)))
            push!(cables,
                build(CableDesign, "stranded", core, semicon_inner, insulation,
                    semicon_outer, sheath, bedding, armour,
                    Solid(:jacket, offset(armour, 4.0e-3), xlpe)) => [
                    :core => 1, :sheath => 2, :armour => 3])
        end
        # A conductor of solid segments in a fill, under a screen of wires and a foil.
        let
            segment = Solid(:segment,
                SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), aluminum)
            core = Terminal(:core,
                Stranded(:core_fill, Circular(31.15e-3), xlpe,
                    repeat(segment, CircularPattern(6; r = 0.0))))
            semicon_inner = Solid(:semicon_inner, offset(core, 1.6e-3), semicon)
            insulation = Solid(:insulation, offset(semicon_inner, 20.3e-3), xlpe)
            semicon_outer = Solid(:semicon_outer, offset(insulation, 1.3e-3), semicon)
            sheath = Terminal(:sheath,
                wires(semicon_outer, copper; shape = Circular(1.11e-3), n = 65,
                    lay = LayRatio(5.5), fill = xlpe, tag = :screen))
            bedding = Solid(:bedding, offset(sheath, 0.73e-3), xlpe)
            foil = Terminal(:foil, Solid(:foil, offset(bedding, 0.2e-3), aluminum))
            push!(cables,
                build(
                    CableDesign, "segments", core, semicon_inner, insulation, semicon_outer,
                    sheath, bedding,
                    foil,
                    Solid(:jacket, offset(foil, 4.8e-3), xlpe)) => [
                    :core => 1, :sheath => 2, :foil => 3])
        end
        # An insulated sector alone, then such sectors in a filler, inside a neutral of wires.
        let
            t = 1.1e-3
            sector = SectorShaped(
                0, 10.24e-3, deg2rad(119.0), t / sind(60), 1.02e-3, Placement(0, 0))
            phase = Terminal(:core, Solid(:core, sector, aluminum))
            insulation = Solid(:insulation, offset(phase, t), pvc)
            push!(cables,
                build(CableDesign, "sector", phase, insulation,
                    Solid(:jacket, offset(insulation, 3.0e-3), pvc)) => [:core => 1])
            sectors = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
                member = Terminal(name, Solid(name, sector, aluminum))
                return resolve(Placement(0.0, 0.0, θ),
                    Group(member, Solid(:insulation, offset(member, t), pvc)))
            end
            filler = Enclosure(:filler, Circular(13.57e-3), pvc, collect(sectors))
            neutral = Terminal(:neutral,
                Stranded(:neutral_fill, offset(filler, 1.58e-3), pvc,
                    repeat(Solid(:neutral_wires, Circular(0.79e-3), copper),
                        CircularPattern(30, boundary(filler), Circular(0.79e-3)))))
            push!(cables,
                build(CableDesign, "sectors", filler, neutral,
                    Solid(:jacket, offset(neutral, 2.1e-3), pvc)) => [
                    :a => 1, :b => 2, :c => 3, :neutral => 4])
        end
        # Round cores in a steel pipe.
        let
            at = Placement(2 * 28.0e-3 / sqrt(3), 0.0)
            cores = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
                member = Terminal(name, Solid(name, Circular(19.5e-3, at), aluminum))
                return resolve(Placement(0.0, 0.0, θ),
                    Group(member, Solid(:insulation, offset(member, 8.5e-3), xlpe)))
            end
            filler = Enclosure(:filler, Circular(62.0e-3), xlpe, collect(cores))
            pipe = Terminal(:pipe, Solid(:pipe, offset(filler, 3.0e-3), steel))
            push!(cables,
                build(CableDesign, "pipe", filler, pipe,
                    Solid(:jacket, offset(pipe, 5.0e-3), xlpe)) => [
                    :a => 1, :b => 2, :c => 3, :pipe => 4])
        end
        # Two insulated flat bars in a sheath.
        let
            bars = map((:a, :b), (-1.7e-3, 1.7e-3)) do name, y
                bar = Terminal(name, Solid(name, Rectangular(10.0e-3, 2.0e-3), copper))
                return resolve(Placement(0.0, y, 0.0),
                    Group(bar, Solid(:insulation, offset(bar, 0.6e-3), pvc)))
            end
            filler = Enclosure(:filler, Circular(8.0e-3), pvc, collect(bars))
            sheath = Terminal(:sheath, Solid(:sheath, offset(filler, 1.0e-3), copper))
            push!(cables,
                build(CableDesign, "bars", filler, sheath) => [
                    :a => 1, :b => 2, :sheath => 3])
        end
        # A cable that the builders declare, with a screen of wires under a tape.
        r = 1.8e-3
        push!(cables,
            (@design "builders" begin
                @terminal :core begin
                    stranded(copper; shape = Circular(r), n = (1, 6, 12),
                        lay = LayRatio(13.0), boundary = Circular(5r),
                        tag = :core)
                end
                screen(below, semicon; t = 0.8e-3, tag = :semicon_inner)
                insulation(below, xlpe; t = 8.0e-3)
                screen(below, semicon; t = 0.8e-3, tag = :semicon_outer)
                @terminal :sheath begin
                    wires(below, copper; shape = Circular(0.6e-3),
                        n = 40, lay = LayRatio(10.0),
                        tag = :screen)
                    tape(below, copper; w = 10.0e-3, t = 0.1e-3,
                        lay = LayRatio(10.0))
                    sheath(below, aluminum; t = 0.3e-3)
                end
                bedding(below, xlpe; t = 0.5e-3)
                jacket(below, xlpe; t = 2.5e-3)
            end) => [:core => 1, :sheath => 2])
        for (design, connection) in cables
            CableData(design)
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [connection], id = design.id, line_length = 1.0)
            compute(LineParametersProblem(system, earth; frequencies = [50.0]),
                CoaxialFormulation())
        end
    end
end
