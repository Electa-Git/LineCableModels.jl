# Three 18 kV cables with a stranded aluminum core of 1000 mm² in a trefoil formation 1 m
# deep. The core and the aluminum tape under the jacket are terminals of each cable. So is
# the screen of copper wires with its copper tape. The problem has 101 frequencies from
# 0.1 Hz to 10 MHz.
let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)
    polyacrylate = Material(:semicon, 5.3e3, 32.3)
    matrix = Material(:insulator, Inf)

    r = 4.19e-3 / 2 # radius of a core wire [m]
    # The central wire lies on the axis, and each course on the course inside it. The
    # courses start at the angle 0, and the even ones half a pitch further.
    wire = CablePart(:core, Circular(r), aluminum)
    strand = [wire]
    for (n, q, φ0) in zip((6, 12, 18, 24), (15.0, 13.5, 12.5, 11.0),
        (0.0, π / 12, 0.0, π / 24))
        inner = Circular(maximum(part -> far(part.shape), strand))
        pattern = CircularPattern(n, inner, wire.shape; start_angle = φ0)
        append!(strand, helical.(repeat(wire, pattern), LayRatio(q), pattern.r))
    end
    conductor = Terminal(:core, Group(:core_fill, Circular(9r), matrix, strand))
    tape_inner = screen(conductor, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
    semicon_inner = screen(tape_inner, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
    main = insulation(semicon_inner, xlpe; t = 8.3e-3, tag = :core_insulation)
    semicon_outer = screen(main, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
    tape_outer = screen(
        semicon_outer, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
    # The screen wires lie on the tape under them, and the copper tape on the wires.
    pattern = CircularPattern(49, boundary(tape_outer), Circular(0.47e-3))
    screen_wires = helical.(
        repeat(CablePart(:sheath_wires, Circular(0.47e-3), copper), pattern),
        LayRatio(10.0), pattern.r)
    strip = Rectangular(10.0e-3, 0.1e-3)
    pattern = CircularPattern(
        1, Circular(maximum(part -> far(part.shape), screen_wires)), strip)
    copper_tape = helical.(
        repeat(CablePart(:sheath_copper_tape, strip, copper), pattern),
        LayRatio(10.0), pattern.r)
    wire_screen = Terminal(:sheath,
        Group(:screen_matrix, offset(tape_outer, 0.94e-3 + 0.1e-3), matrix,
            [screen_wires; copper_tape]))
    water_blocking = screen(
        wire_screen, polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
    aluminum_tape = Terminal(:jacket,
        sheath(water_blocking, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape))
    pe_face = jacket(aluminum_tape, pe; t = 5.0e-5, tag = :jacket_pe_face)
    design = build(CableDesign, "18kV_1000mm2", conductor, tape_inner, semicon_inner, main,
        semicon_outer, tape_outer, wire_screen, water_blocking, aluminum_tape, pe_face,
        jacket(pe_face, pe; t = 3.4e-3, tag = :jacket_insulation))

    placements = trefoil(design; spacing = 2.2r_ex(design.outer), at = Placement(0.0, -1.0))
    system = build(CableSystem, fill(design, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:3], id = "cable_18kv_1000mm2_trefoil",
        line_length = 1000.0)
    LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
        temperature = 20.0, frequencies = 10.0 .^ range(-1, 7; length = 101))
end
