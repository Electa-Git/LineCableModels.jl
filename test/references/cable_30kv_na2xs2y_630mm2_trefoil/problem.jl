# Three 18/30 kV NA2XS2Y cables with a stranded aluminum core of 630 mm² in a touching
# trefoil formation 1 m deep. Each cable has two terminals: the core and the screen of
# copper wires with its copper tape. The problem has 101 frequencies from 0.1 Hz to 10 MHz.
let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0))
    air = Material(:insulator; electric = (; rho = Inf))

    r = 3.65e-3 / 2 # radius of a core wire [m]
    r_screen = 0.85e-3 / 2 # radius of a screen wire [m]
    # The central wire lies on the axis, and each course on the course inside it. The
    # courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), aluminum)
    strand = [wire]
    for (n, φ0) in zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24))
        inner = Circular(maximum(part -> far(part.shape), strand))
        pattern = CircularPattern(n, inner, wire.shape; start_angle = φ0)
        append!(strand, helical.(repeat(wire, pattern), LayRatio(15.0), pattern.r))
    end
    conductor = Terminal(:core, Stranded(:core_fill, Circular(9r), air, strand))
    semicon_inner = screen(conductor, semicon1; t = 0.5e-3, tag = :inner_semiconductor)
    main = insulation(semicon_inner, xlpe; t = 8.0e-3)
    semicon_outer = screen(main, semicon2; t = 0.4e-3, tag = :outer_semiconductor)
    # The screen wires lie on the screen under them, and the copper tape on the wires.
    pattern = CircularPattern(60, boundary(semicon_outer), Circular(r_screen))
    screen_wires = helical.(
        repeat(Solid(:sheath_wires, Circular(r_screen), copper), pattern),
        LayRatio(15.0), pattern.r)
    strip = Rectangular(15.0e-3, 0.1e-3)
    pattern = CircularPattern(
        1, Circular(maximum(part -> far(part.shape), screen_wires)), strip)
    copper_tape = helical.(
        repeat(Solid(:sheath_copper_tape, strip, copper), pattern),
        LayRatio(15.0), pattern.r)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(semicon_outer, 2r_screen + 0.1e-3), air,
            [screen_wires; copper_tape]))
    design = build(CableDesign, "na2xs2y_1x630_35_18_30kv", conductor, semicon_inner, main,
        semicon_outer, wire_screen, jacket(wire_screen, pe; t = 2.7e-3))

    placements = trefoil(design; spacing = 2r_ex(boundary(design)), at = Placement(0.0, -1.0))
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => 2k - 1, :sheath => 2k] for k in 1:3], id = "cable_30kv_na2xs2y_630mm2_trefoil",
        line_length = 1000.0)
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
        temperature = 20.0, frequencies = 10.0 .^ range(-1, 7; length = 101))
end
