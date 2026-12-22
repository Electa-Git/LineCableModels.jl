# The precompile workload. Julia compiles the methods that the cables below call and stores
# them with the package. The loop at the end makes the data of each cable and computes its line
# parameters at one frequency.
@setup_workload begin
    copper = Material(:conductor, 1.7241e-8, 1.0, 1.0, 20.0, 0.00393)
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.0, 20.0, 0.00429)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    semicon = Material(:semicon, 1000.0, 1000.0)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pvc = Material(:insulator, Inf, 8.0)
    air = Material(:insulator, Inf)
    earth = homogeneous(rho = 100.0)
    @compile_workload begin
        cables = Pair{<:CableDesign, Vector{Pair{Symbol, Int}}}[]
        # A bare wire, then the wire with its insulation.
        wire = Terminal(:core, CablePart(:core, Circular(0.0425), copper))
        push!(cables, build(CableDesign, "bare", wire) => [:core => 1])
        push!(cables,
            build(CableDesign, "insulated", wire,
                CablePart(:insulation, offset(wire, 1.0e-3), xlpe)) => [:core => 1])
        # A stranded core under a sheath and an armour of wires. The core takes round wires
        # first and rectangular ones second.
        for strand in (Circular(1.5e-3), Rectangular(3.0e-3, 3.0e-3))
            courses = [helical.(
                           repeat(CablePart(:core_strands, strand, copper),
                               CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                       for (k, n) in enumerate((6, 12, 18))]
            core = Terminal(:core,
                Group(:core_fill, Circular(10.5e-3), air,
                    [CablePart(:core_centre, Circular(1.5e-3), copper); courses...]))
            semicon_inner = CablePart(:semicon_inner, offset(core, 1.0e-3), semicon)
            insulation = CablePart(:insulation, offset(semicon_inner, 8.0e-3), xlpe)
            semicon_outer = CablePart(:semicon_outer, offset(insulation, 1.0e-3), semicon)
            sheath = Terminal(:sheath, CablePart(:sheath, Tubular(20.5e-3, 21.5e-3), copper))
            bedding = CablePart(:bedding, offset(sheath, 3.0e-3), xlpe)
            armour = Terminal(:armour,
                Group(:armour_fill, offset(bedding, 4.0e-3), air,
                    helical.(
                        repeat(CablePart(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3)), LayRatio(10), 26.5e-3)))
            push!(cables,
                build(CableDesign, "stranded", core, semicon_inner, insulation,
                    semicon_outer, sheath, bedding, armour,
                    CablePart(:jacket, offset(armour, 4.0e-3), xlpe)) => [
                    :core => 1, :sheath => 2, :armour => 3])
        end
        # A conductor of solid segments in a fill, under a screen of wires and a foil.
        let
            segment = CablePart(:segment,
                SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), aluminum)
            core = Terminal(:core,
                Group(:core_fill, Circular(31.15e-3), xlpe,
                    repeat(segment, CircularPattern(6; r = 0.0))))
            semicon_inner = CablePart(:semicon_inner, offset(core, 1.6e-3), semicon)
            insulation = CablePart(:insulation, offset(semicon_inner, 20.3e-3), xlpe)
            semicon_outer = CablePart(:semicon_outer, offset(insulation, 1.3e-3), semicon)
            sheath = Terminal(:sheath,
                wires(semicon_outer, copper; shape = Circular(1.11e-3), n = 65,
                    lay = LayRatio(5.5), fill = xlpe, tag = :screen))
            bedding = CablePart(:bedding, offset(sheath, 0.73e-3), xlpe)
            foil = Terminal(:foil, CablePart(:foil, offset(bedding, 0.2e-3), aluminum))
            push!(cables,
                build(
                    CableDesign, "segments", core, semicon_inner, insulation, semicon_outer,
                    sheath, bedding,
                    foil,
                    CablePart(:jacket, offset(foil, 4.8e-3), xlpe)) => [
                    :core => 1, :sheath => 2, :foil => 3])
        end
        # An insulated sector alone, then such sectors in a filler, inside a neutral of wires.
        let
            t = 1.1e-3
            sector = SectorShaped(
                0, 10.24e-3, deg2rad(119.0), t / sind(60), 1.02e-3, Placement(0, 0))
            phase = Terminal(:core, CablePart(:core, sector, aluminum))
            insulation = CablePart(:insulation, offset(phase, t), pvc)
            push!(cables,
                build(CableDesign, "sector", phase, insulation,
                    CablePart(:jacket, offset(insulation, 3.0e-3), pvc)) => [:core => 1])
            sectors = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
                member = Terminal(name, CablePart(name, sector, aluminum))
                return resolve(Placement(0.0, 0.0, θ),
                    Stack(member, CablePart(:insulation, offset(member, t), pvc)))
            end
            filler = Enclosure(:filler, Circular(13.57e-3), pvc, collect(sectors))
            neutral = Terminal(:neutral,
                Group(:neutral_fill, offset(filler, 1.58e-3), pvc,
                    repeat(CablePart(:neutral_wires, Circular(0.79e-3), copper),
                        CircularPattern(30, boundary(filler), Circular(0.79e-3)))))
            push!(cables,
                build(CableDesign, "sectors", filler, neutral,
                    CablePart(:jacket, offset(neutral, 2.1e-3), pvc)) => [
                    :a => 1, :b => 2, :c => 3, :neutral => 4])
        end
        # Round cores in a steel pipe.
        let
            at = Placement(2 * 28.0e-3 / sqrt(3), 0.0)
            cores = map((:a, :b, :c), (0.0, 2π / 3, 4π / 3)) do name, θ
                member = Terminal(name, CablePart(name, Circular(19.5e-3, at), aluminum))
                return resolve(Placement(0.0, 0.0, θ),
                    Stack(member, CablePart(:insulation, offset(member, 8.5e-3), xlpe)))
            end
            filler = Enclosure(:filler, Circular(62.0e-3), xlpe, collect(cores))
            pipe = Terminal(:pipe, CablePart(:pipe, offset(filler, 3.0e-3), steel))
            push!(cables,
                build(CableDesign, "pipe", filler, pipe,
                    CablePart(:jacket, offset(pipe, 5.0e-3), xlpe)) => [
                    :a => 1, :b => 2, :c => 3, :pipe => 4])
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
