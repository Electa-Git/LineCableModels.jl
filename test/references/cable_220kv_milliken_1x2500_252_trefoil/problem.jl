# Three 220 kV cables with a segmental aluminum core of 2500 mm² in a trefoil formation 1 m
# deep. The core has six segments of 61 wires each, and the sector of a segment presses its
# wires. The wires run straight. The core, the screen of 65 copper wires and the aluminum
# foil under the oversheath are terminals of each cable. The problem has 101 frequencies
# from 0.1 Hz to 10 MHz.
let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    pe = Material(:insulator, 1.97e14, 2.3)
    xlpe = material(kind = :insulator, rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3)
    carbon_pe = Material(:semicon, 0.06, 1000.0)

    R = 31.15e-3 # radius of the core [m]
    # The sector of a segment spans 60° from the center of the cable, with corners rounded
    # at the radius 0.04 R. A segment has a central wire and courses of 6, 12, 18 and 24
    # wires, each course turned by 30°.
    wedge = LineCableModels.SectorShaped(0, R, π / 3, 0, 0.04R, Placement(0, 0))
    segment = Group(Region(:segment_fill, wedge, pe),
        Packing(PowerDiagram(),
            Stack((Repeat(CircularPattern(n; r = Offset(0), start_angle = π / 6),
                       Region(:segment, Circular(1.475e-3), aluminum))
            for n in (1, 6, 12, 18, 24))...)))
    design = build(CableDesign, "220kv_eaxecew_1x2500_252",
        Terminal(:core,
            Group(Region(:core_fill, Circular(R), pe),
                Repeat(CircularPattern(6; r = 0), segment))),
        Region(:conductor_binder, Offset(0.5e-3), pe),
        Region(:inner_semicon, Offset(1.6e-3), carbon_pe),
        Region(:xlpe, Offset(20.3e-3), xlpe),
        Region(:outer_semicon, Offset(1.3e-3), carbon_pe),
        Region(:screen_bedding_inner, Offset(0.3e-3), pe),
        Terminal(:sheath,
            wires(copper; shape = Circular(1.11e-3), n = 65,
                lay = LayRatio(5.5012442232492), fill = pe, tag = :copper_screen_wires)),
        Region(:screen_bedding_outer, Offset(0.73e-3), pe),
        Terminal(:foil, Region(:aluminium_foil, Offset(0.2e-3), aluminum)),
        Region(:hdpe_oversheath, Offset(4.8e-3), pe))

    placements = trefoil(design; spacing = 2.2r_ex(design.outer), at = Placement(0.0, -1.0))
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :foil => 3k] for k in 1:3],
        id = "cable_220kv_milliken_1x2500_252_trefoil", line_length = 1000.0)
    LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
        temperature = 20.0, frequencies = 10.0 .^ range(-1, 7; length = 101))
end
