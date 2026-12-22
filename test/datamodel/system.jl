using LineCableModels.DataModel: SectorShaped

@testset "DataModel systems" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    polymer = Material(:insulator, 1.0e14, 2.3)
    air = material(kind = :insulator, rho = Inf)
    metal = Terminal(:core, CablePart(:core_metal, Circular(0.0425), copper))
    bare = build(CableDesign, "bare_wire", metal)
    wire = build(CableDesign, "insulated_wire", metal,
        CablePart(:core_insulation, offset(metal, 1.0e-3), polymer))

    @testset "two wires side by side" begin
        for design in (bare, wire)
            system = build(CableSystem, [design, design],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = "two_wires", line_length = 1.0)
            n = length(design.regions)
            @test length(system.regions) == 2n
            @test [(row.cable, row.terminal, row.label, row.connection, row.regions)
                   for row in system.terminals] ==
                  [(1, 1, "cable:1:core", 1, [1]), (2, 1, "cable:2:core", 2, [n + 1])]
            @test centroid(system.regions[n + 1].shape) == complex(1.0, -1.0)
        end
    end

    @testset "a sector cable beside a cable of another number type" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        pvc = Material(:insulator, Inf, 8.0)
        sector = SectorShaped(0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3,
            Placement(0, 0))
        single = build(CableDesign, "insulated_sector",
            Terminal(:core, CablePart(:core, sector, aluminum)),
            CablePart(:core_insulation, offset(sector, 1.1e-3), pvc))
        for r in (big"10.0e-3", measurement(10.0e-3, 1.0e-4))
            other = build(CableDesign, "wire",
                Terminal(:core, CablePart(:core_metal, Circular(r), copper)))
            system = build(CableSystem, [single, other],
                [Placement(0.0, -1.0), Placement(1.0, -1.0)];
                connections = [[:core => 1], [:core => 2]], id = "mixed", line_length = 1.0)
            @test eltype(system.designs[1]) === typeof(r)
            @test all(zip(system.regions, single.regions)) do (placed, declared)
                area(placed.shape) ≈ area(declared.shape)
            end
        end
    end

    @testset "the coaxial cables of the references" begin
        semicon = Material(:semicon, 1000.0, 1000.0)
        steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
        for strand in (Circular(1.5e-3), Rectangular(3.0e-3, 3.0e-3))
            courses = [helical.(
                           repeat(CablePart(Symbol(:core_strands_, k), strand, copper),
                               CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                       for (k, n) in enumerate((6, 12, 18))]
            core = Terminal(:core,
                Group(:core_fill, Circular(10.5e-3), air,
                    [CablePart(:core_centre, Circular(1.5e-3), copper); courses...]))
            semicon_inner = CablePart(:core_semicon_inner, offset(core, 1.0e-3), semicon)
            main = CablePart(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
            semicon_outer = CablePart(:core_semicon_outer, offset(main, 1.0e-3), semicon)
            metallic = Terminal(:sheath,
                CablePart(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
            under = CablePart(:sheath_bedding, offset(metallic, 3.0e-3), polymer)
            armour = Terminal(:armour,
                Group(:armour_fill, offset(under, 4.0e-3), air,
                    helical.(
                        repeat(CablePart(:armour_wires, Circular(2.0e-3), steel),
                            CircularPattern(40; r = 26.5e-3)), LayRatio(10), 26.5e-3)))
            design = build(CableDesign, "coaxial", core, semicon_inner, main,
                semicon_outer, metallic, under, armour,
                CablePart(:armour_jacket, offset(armour, 4.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2, :armour => 3]], id = "coaxial",
                line_length = 1000.0)
            @test length(system.regions) == 85
            @test [(row.terminal, row.connection, length(row.regions))
                   for row in system.terminals] == [(1, 1, 37), (2, 2, 1), (3, 3, 40)]
            @test centroid(system.regions[1].shape) == complex(0.0, -1.0)
            z = centroid(system.regions[first(system.terminals[3].regions)].shape)
            @test abs(z + 1.0im) ≈ 26.5e-3
        end
    end

    @testset "touching cables keep their placements" begin
        R = r_ex(wire.outer)
        pair = [Placement(0.0, -1.0), Placement(2R, -1.0)]
        trefoil = [Placement(0.0, -1.0 + 2R / sqrt(3)), Placement(-R, -1.0 - R / sqrt(3)),
            Placement(R, -1.0 - R / sqrt(3))]
        for placements in (pair, trefoil)
            system = build(CableSystem, fill(wire, length(placements)), placements;
                connections = [[:core => k] for k in eachindex(placements)],
                id = "touching", line_length = 1.0)
            @test system.placements == placements
        end
        @test_throws DomainError build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(2R - 1.0e-6, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "overlap", line_length = 1.0)
    end

    @testset "a name connects every terminal of that name" begin
        strands = helical.(
            repeat(CablePart(:core_wires, Circular(0.5e-3), copper),
                CircularPattern(6; r = 1.0e-3)), LayRatio(12), 1.0e-3)
        conductor = Terminal(:core,
            Group(:core_fill, Circular(1.5e-3), air,
                [CablePart(:core_centre, Circular(0.5e-3), copper); strands]))
        layer = CablePart(:core_insulation, offset(conductor, 1.0e-3), polymer)
        core = Stack(conductor, layer,
            Terminal(:screen, CablePart(:core_screen, offset(layer, 0.5e-3), copper)))
        pipe = build(CableDesign, "three_cores",
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer,
                repeat(core, CircularPattern(3; r = 3.5e-3))))
        system = build(CableSystem, [pipe], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :screen => 0]], id = "bundle", line_length = 1.0)
        @test [row.connection for row in system.terminals] == [1, 0, 1, 0, 1, 0]
    end

    @testset "the checks of a system" begin
        conductor = Terminal(:core, CablePart(:core_metal, Circular(1.0e-3), copper))
        layer = CablePart(:core_insulation, offset(conductor, 1.0e-3), polymer)
        screened = build(CableDesign, "screened", conductor, layer,
            Terminal(:screen, CablePart(:core_screen, offset(layer, 0.5e-3), copper)))
        at = [Placement(0.0, -1.0)]
        @test_throws DimensionMismatch build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1]], id = "count", line_length = 1.0)
        @test_throws ArgumentError build(CableSystem, [screened], at;
            connections = [[:core => 1]], id = "unnamed", line_length = 1.0)
        @test_throws ArgumentError build(CableSystem, [screened], at;
            connections = [[:core => 1, :screen => 0, :armour => 0]], id = "unknown",
            line_length = 1.0)
        @test_throws ArgumentError build(CableSystem, [screened], at;
            connections = [[:core => 1, :screen => 0, :core => 2]], id = "twice",
            line_length = 1.0)
        @test_throws DomainError build(CableSystem, [wire], at;
            connections = [[:core => -1]], id = "negative", line_length = 1.0)
        @test_throws DomainError build(CableSystem, [wire], at;
            connections = [[:core => 1]], id = "length", line_length = 0.0)
    end
end
