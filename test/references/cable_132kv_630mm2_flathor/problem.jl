# Three 132 kV cables with a stranded copper core of 630 mm² in a horizontal flat formation
# 1 m deep, 0.5 m apart. The core and the aluminum tape under the jacket are terminals of
# each cable. So is the screen of copper wires with its copper tape. The problem has
# 101 frequencies from 0.1 Hz to 10 MHz.
let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0))
    polyacrylate = Material(:semicon; electric = (; rho = 5.3e3, eps_r = 32.3))
    matrix = Material(:insulator; electric = (; rho = Inf))

    r = 0.0036648500338805653 / 2 # radius of a core wire [m]
    r_screen = 0.0025881867280128637 / 2 # radius of a screen wire [m]
    # The central wire lies on the axis, and each course on the course inside it. The
    # courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), copper)
    strand = [wire]
    for (n, φ0) in zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24))
        inner = Circular(maximum(part -> far(part.shape), strand))
        pattern = CircularPattern(n, inner, wire.shape; start_angle = φ0)
        append!(strand, helical.(repeat(wire, pattern), LayRatio(13.0), pattern.r))
    end
    conductor = Terminal(:core, Stranded(:core_fill, Circular(9r), matrix, strand))
    tape_inner = screen(conductor, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
    semicon_inner = screen(tape_inner, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
    main = insulation(semicon_inner, xlpe; t = 16.0e-3, tag = :core_insulation)
    semicon_outer = screen(main, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
    tape_outer = screen(
        semicon_outer, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
    # The screen wires lie on the tape under them, and the copper tape on the wires.
    pattern = CircularPattern(19, boundary(tape_outer), Circular(r_screen))
    screen_wires = helical.(
        repeat(Solid(:sheath_wires, Circular(r_screen), copper), pattern),
        LayRatio(10.0), pattern.r)
    strip = Rectangular(10.0e-3, 0.1e-3)
    pattern = CircularPattern(
        1, Circular(maximum(part -> far(part.shape), screen_wires)), strip)
    copper_tape = helical.(
        repeat(Solid(:sheath_copper_tape, strip, copper), pattern),
        LayRatio(10.0), pattern.r)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(tape_outer, 2r_screen + 0.1e-3), matrix,
            [screen_wires; copper_tape]))
    water_blocking = screen(
        wire_screen, polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
    aluminum_tape = Terminal(:jacket,
        sheath(water_blocking, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape))
    design = build(CableDesign, "132kV_630mm2", conductor, tape_inner, semicon_inner, main,
        semicon_outer, tape_outer, wire_screen, water_blocking, aluminum_tape,
        jacket(aluminum_tape, pe; t = 5.05e-3, tag = :jacket_insulation))

    placements = flat(design; n = 3, spacing = 0.5, at = Placement(0.0, -1.0))
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:3], id = "cable_132kv_630mm2_flathor",
        line_length = 1000.0)
    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
        temperature = 20.0, frequencies = 10.0 .^ range(-1, 7; length = 101))
end
