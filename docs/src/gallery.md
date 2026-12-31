# Cable gallery

Each block of this page contains the declaration of one cable, or of one system of the cables
above it, and the call of `plot` that draws its cross-section. The methods of `plot` for
designs, their equivalents and systems are defined when Makie is loaded, here through CairoMakie. A
cable whose layers are builders is declared as a block of the macros of the section
[Convenience macros](@ref). In the other declarations, each part has a name, the part around
it is declared on that name, and `build` is called with the parts.

```@setup gallery
using LineCableModels, CairoMakie
copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
library_copper = Material(:conductor;
    electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
steel = Material(:conductor; electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
pvc = Material(:insulator; electric = (; rho = Inf, eps_r = 8.0))
pe = Material(:insulator; electric = (; rho = 1.0e15, eps_r = 2.3))
xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3))
oil = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 2.2))
semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
air = Material(:insulator; electric = (; rho = Inf))
```

## Cables of the reference systems

These cables are the designs of the [reference systems](computing.md#Reference-systems).

### Bare wire

A solid copper wire of 42.5 mm radius.

```@example gallery
design = let
    metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), library_copper))
    build(CableDesign, "bare_wire", metal)
end
plot(design)
```

### Insulated wire

The copper wire of 42.5 mm radius under an insulation of 1 mm.

```@example gallery
design = let
    insulation = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    metal = Terminal(:core, Solid(:core_metal, Circular(0.0425), library_copper))
    build(CableDesign, "insulated_wire", metal,
        Solid(:core_insulation, offset(metal, 1.0e-3), insulation))
end
plot(design)
```

### Coaxial cable with circular strands

A copper core of 37 wires under an insulation between semiconductive screens, a sheath, a
bedding, an armor of 40 steel wires and a jacket.

```@example gallery
design = let
    strand = Circular(1.5e-3)
    courses = [helical.(
                   repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                       CircularPattern(n; r = 3.0e-3k)),
                   LayRatio(12), 3.0e-3k)
               for (k, n) in enumerate((6, 12, 18))]
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(10.5e-3), air,
            [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
    semicon_inner = Solid(:core_semicon_inner, offset(conductor, 1.0e-3), semicon)
    main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
    semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
    tube = Terminal(:sheath, Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
    cushion = Solid(:sheath_bedding, offset(tube, 3.0e-3), polymer)
    armour = Terminal(:armour,
        Stranded(:armour_fill, offset(cushion, 4.0e-3), air,
            helical.(
                repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                    CircularPattern(40; r = 26.5e-3)),
                LayRatio(10), 26.5e-3)))
    build(CableDesign, "coaxial", conductor, semicon_inner, main, semicon_outer, tube,
        cushion, armour, Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
end
plot(design)
```

### Coaxial cable with rectangular strands

The same cable with a core of a central copper wire and 36 rectangular strands, each bent
into an annular sector of its area.

```@example gallery
design = let
    strand = Rectangular(3.0e-3, 3.0e-3)
    courses = [helical.(
                   repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                       CircularPattern(n; r = 3.0e-3k)),
                   LayRatio(12), 3.0e-3k)
               for (k, n) in enumerate((6, 12, 18))]
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(10.5e-3), air,
            [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
    semicon_inner = Solid(:core_semicon_inner, offset(conductor, 1.0e-3), semicon)
    main = Solid(:core_insulation, offset(semicon_inner, 8.0e-3), polymer)
    semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
    tube = Terminal(:sheath, Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
    cushion = Solid(:sheath_bedding, offset(tube, 3.0e-3), polymer)
    armour = Terminal(:armour,
        Stranded(:armour_fill, offset(cushion, 4.0e-3), air,
            helical.(
                repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                    CircularPattern(40; r = 26.5e-3)),
                LayRatio(10), 26.5e-3)))
    build(CableDesign, "coaxial", conductor, semicon_inner, main, semicon_outer, tube,
        cushion, armour, Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
end
plot(design)
```

### Insulated sector

An aluminum sector of 119° with rounded corners, under a PVC insulation of 1.1 mm and a PVC
jacket of 3 mm.

```@example gallery
design = let
    span, t = deg2rad(119.0), 1.1e-3
    sector = SectorShaped(
        0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
    conductor = Terminal(:core, Solid(:core, sector, aluminum))
    main = Solid(:core_insulation, offset(conductor, t), pvc)
    build(CableDesign, "insulated_sector", conductor, main,
        Solid(:jacket, offset(main, 3.0e-3), pvc))
end
plot(design)
```

### 220 kV cable with a segmental core

A core of six aluminum segments under an XLPE insulation between semiconductive screens, a
screen of 65 copper wires under a copper tape of 24 strips, an aluminum foil and a jacket.

```@example gallery
design = let
    semiconductive = Material(:semicon; electric = (; rho = 0.06, eps_r = 1000.0))
    segment = Solid(:segment,
        SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), aluminum)
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(31.15e-3), pe,
            repeat(segment, CircularPattern(6; r = 0.0))))
    binder = Solid(:binder, offset(conductor, 0.5e-3), pe)
    semicon_inner = Solid(:semicon_inner, offset(binder, 1.6e-3), semiconductive)
    main = Solid(:xlpe, offset(semicon_inner, 20.3e-3), xlpe)
    semicon_outer = Solid(:semicon_outer, offset(main, 1.3e-3), semiconductive)
    bedding_inner = Solid(:bedding_inner, offset(semicon_outer, 0.3e-3), pe)
    screen_wires = wires(bedding_inner, copper; shape = Circular(1.11e-3), n = 65,
        lay = LayRatio(5.5012442232492), fill = pe, tag = :screen)
    screen_tape = tape(screen_wires, copper; w = 14.5e-3, t = 0.1e-3, n = 24,
        lay = LayRatio(5.5012442232492), fill = pe, tag = :tape)
    sheath = Terminal(:sheath, Group(screen_wires, screen_tape))
    bedding_outer = Solid(:bedding_outer, offset(sheath, 0.73e-3), pe)
    foil = Terminal(:foil, Solid(:foil, offset(bedding_outer, 0.2e-3), aluminum))
    build(CableDesign, "milliken_220kv", conductor, binder, semicon_inner, main,
        semicon_outer, bedding_inner, sheath, bedding_outer, foil,
        Solid(:jacket, offset(foil, 4.8e-3), pe))
end
plot(design)
```

### 1 kV cable of three sectors

A cable of three aluminum sectors, each under its PVC insulation, in a PVC filler under a
neutral of 30 copper wires and a jacket.

```@example gallery
design = let
    span, t = deg2rad(119.0), 1.1e-3
    sector = SectorShaped(
        0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
    conductor = Terminal(:core, Solid(:core, sector, aluminum))
    phase = Group(conductor, Solid(:insulation, offset(conductor, t), pvc))
    r_wire, r_center, r_outer = 0.79e-3, 14.36e-3, 17.25e-3
    bundle = Enclosure(
        :filler, Circular(r_center - r_wire), pvc, cores(phase, (:a, :b, :c); r = 0))
    strand = Circular(r_wire)
    neutral = Terminal(:neutral,
        Stranded(:neutral_fill, offset(bundle, 2r_wire), pvc,
            repeat(Solid(:neutral_wires, strand, copper),
                CircularPattern(30, boundary(bundle), strand))))
    build(CableDesign, "NAYCWY_3x95_30x2_5", bundle, neutral,
        Solid(:jacket, offset(neutral, r_outer - r_center - r_wire), pvc))
end
plot(design)
```

### 36 kV pipe-type cable

A pipe-type cable of three round aluminum cores, each under its XLPE insulation, in an XLPE
filler inside a steel pipe under a polyethylene jacket.

```@example gallery
design = let
    pipe_aluminum = Material(:conductor; electric = (; rho = 3.365e-8, alpha = 0.00429))
    pipe_steel = Material(:conductor;
        electric = (; rho = 7.0e-8, mu_r = 10, alpha = 0.0045))
    a = 2 * 28.0e-3 / sqrt(3)
    function round_core(name, θ)
        conductor = Terminal(name,
            Solid(name, Circular(19.5e-3, Placement(a, 0.0)), pipe_aluminum))
        member = Group(conductor,
            Solid(Symbol(name, :_insulation), offset(conductor, 8.5e-3), xlpe))
        return @at member (0.0, 0.0, θ)
    end
    bundle = Enclosure(:filler, Circular(62.0e-3), xlpe,
        [round_core(:a, 0.0), round_core(:b, 2π / 3), round_core(:c, 4π / 3)])
    pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), pipe_steel))
    build(CableDesign, "pipe_type_3x1000", bundle, pipe,
        Solid(:jacket, offset(pipe, 5.0e-3), pe))
end
plot(design)
```

### 18/30 kV cable with a solid core

A solid aluminum core of 630 mm² under an XLPE insulation of 8 mm between semiconductive
screens, then a copper sheath under a polyethylene jacket.

```@example gallery
cable_30kv = let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, alpha = 0.00403)) # [Ω·m], [1/°C]
    xlpe = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3)) # [Ω·m]
    polyethylene = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3)) # [Ω·m]
    @design "xlpe_18_30kv_1x630al" begin
        @terminal :core begin
            core(aluminum; r = 14.16e-3, tag = :core) # [m]
        end
        screen(below, semicon; t = 0.8e-3, tag = :semicon_inner) # [m]
        insulation(below, xlpe; t = 8.0e-3, tag = :insulation) # [m]
        screen(below, semicon; t = 0.8e-3, tag = :semicon_outer) # [m]
        @terminal :sheath begin
            sheath(below, copper; t = 0.3e-3, tag = :screen) # [m]
        end
        jacket(below, polyethylene; t = 2.5e-3, tag = :jacket) # [m]
    end
end
plot(cable_30kv)
```

### 18/30 kV NA2XS2Y cable

An aluminum core of 61 wires under an insulation between semiconductive screens, and a
screen of 60 copper wires with a tape under a jacket.

```@example gallery
cable_30kv_na2xs2y = let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0))

    r = 3.65e-3 / 2 # radius of a core wire [m]
    r_screen = 0.85e-3 / 2 # radius of a screen wire [m]
    # The central wire lies on the axis, and course k of the core on the circle of radius
    # 2kr. The courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), aluminum)
    courses = [helical.(repeat(wire, CircularPattern(n; r = 2k * r, start_angle = φ0)),
                   LayRatio(15.0), 2k * r)
               for (k, (n, φ0)) in
                   enumerate(zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))]
    conductor = Terminal(:core, Stranded(:core_fill, Circular(9r), air, [wire; courses...]))
    semicon_inner = screen(conductor, semicon1; t = 0.5e-3, tag = :inner_semiconductor)
    main = insulation(semicon_inner, xlpe; t = 8.0e-3)
    semicon_outer = screen(main, semicon2; t = 0.4e-3, tag = :outer_semiconductor)
    # The screen wires lie on the screen under them, and the copper tape on the wires.
    strand = Solid(:sheath_wires, Circular(r_screen), copper)
    strip = Solid(:sheath_copper_tape, Rectangular(15.0e-3, 0.1e-3), copper)
    wire_course = CircularPattern(60, boundary(semicon_outer), strand.shape)
    tape_course = CircularPattern(1, offset(semicon_outer, 2r_screen), strip.shape)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(semicon_outer, 2r_screen + 0.1e-3), air,
            [helical.(repeat(strand, wire_course), LayRatio(15.0), wire_course.r);
             helical.(repeat(strip, tape_course), LayRatio(15.0), tape_course.r)]))
    build(CableDesign, "na2xs2y_1x630_35_18_30kv", conductor, semicon_inner, main,
        semicon_outer, wire_screen, jacket(wire_screen, pe; t = 2.7e-3))
end
plot(cable_30kv_na2xs2y)
```

### 132 kV cable

A copper core of 61 wires under an insulation of 16 mm and a screen of 19 wires, with an
aluminum tape under the jacket.

```@example gallery
cable_132kv = let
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
    # The central wire lies on the axis, and course k of the core on the circle of radius
    # 2kr. The courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), copper)
    courses = [helical.(repeat(wire, CircularPattern(n; r = 2k * r, start_angle = φ0)),
                   LayRatio(13.0), 2k * r)
               for (k, (n, φ0)) in
                   enumerate(zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))]
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(9r), matrix, [wire; courses...]))
    tape_inner = screen(conductor, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
    semicon_inner = screen(tape_inner, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
    main = insulation(semicon_inner, xlpe; t = 16.0e-3, tag = :core_insulation)
    semicon_outer = screen(main, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
    tape_outer = screen(
        semicon_outer, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
    # The screen wires lie on the tape under them, and the copper tape on the wires.
    strand = Solid(:sheath_wires, Circular(r_screen), copper)
    strip = Solid(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)
    wire_course = CircularPattern(19, boundary(tape_outer), strand.shape)
    tape_course = CircularPattern(1, offset(tape_outer, 2r_screen), strip.shape)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(tape_outer, 2r_screen + 0.1e-3), matrix,
            [helical.(repeat(strand, wire_course), LayRatio(10.0), wire_course.r);
             helical.(repeat(strip, tape_course), LayRatio(10.0), tape_course.r)]))
    water_blocking = screen(
        wire_screen, polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
    aluminum_tape = Terminal(:jacket,
        sheath(water_blocking, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape))
    build(CableDesign, "132kV_630mm2", conductor, tape_inner, semicon_inner, main,
        semicon_outer, tape_outer, wire_screen, water_blocking, aluminum_tape,
        jacket(aluminum_tape, pe; t = 5.05e-3, tag = :jacket_insulation))
end
plot(cable_132kv)
```

### 18 kV cable

An aluminum core of 61 wires under an insulation of 8.3 mm and a screen of 49 wires, with
an aluminum tape under the jacket.

```@example gallery
cable_18kv = let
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

    r = 4.19e-3 / 2 # radius of a core wire [m]
    # The central wire lies on the axis, and course k of the core on the circle of radius
    # 2kr. The courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), aluminum)
    courses = [helical.(repeat(wire, CircularPattern(n; r = 2k * r, start_angle = φ0)),
                   LayRatio(q), 2k * r)
               for (k, (n, q, φ0)) in
                   enumerate(zip((6, 12, 18, 24), (15.0, 13.5, 12.5, 11.0),
        (0.0, π / 12, 0.0, π / 24)))]
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(9r), matrix, [wire; courses...]))
    tape_inner = screen(conductor, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
    semicon_inner = screen(tape_inner, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
    main = insulation(semicon_inner, xlpe; t = 8.3e-3, tag = :core_insulation)
    semicon_outer = screen(main, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
    tape_outer = screen(
        semicon_outer, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
    # The screen wires lie on the tape under them, and the copper tape on the wires.
    strand = Solid(:sheath_wires, Circular(0.47e-3), copper)
    strip = Solid(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)
    wire_course = CircularPattern(49, boundary(tape_outer), strand.shape)
    tape_course = CircularPattern(1, offset(tape_outer, 0.94e-3), strip.shape)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(tape_outer, 0.94e-3 + 0.1e-3), matrix,
            [helical.(repeat(strand, wire_course), LayRatio(10.0), wire_course.r);
             helical.(repeat(strip, tape_course), LayRatio(10.0), tape_course.r)]))
    water_blocking = screen(
        wire_screen, polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
    aluminum_tape = Terminal(:jacket,
        sheath(water_blocking, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape))
    pe_face = jacket(aluminum_tape, pe; t = 5.0e-5, tag = :jacket_pe_face)
    build(CableDesign, "18kV_1000mm2", conductor, tape_inner, semicon_inner, main,
        semicon_outer, tape_outer, wire_screen, water_blocking, aluminum_tape, pe_face,
        jacket(pe_face, pe; t = 3.4e-3, tag = :jacket_insulation))
end
plot(cable_18kv)
```

### 380 kV cable

A copper core of 61 wires under an insulation of 28 mm and a screen of 14 wires, with an
aluminum tape under the jacket.

```@example gallery
cable_380kv = let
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

    r = 0.006543707496202785 / 2 # radius of a core wire and of a screen wire [m]
    # The central wire lies on the axis, and course k of the core on the circle of radius
    # 2kr. The courses start at the angle 0, and the even ones half a pitch further.
    wire = Solid(:core, Circular(r), copper)
    courses = [helical.(repeat(wire, CircularPattern(n; r = 2k * r, start_angle = φ0)),
                   LayRatio(13.0), 2k * r)
               for (k, (n, φ0)) in
                   enumerate(zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))]
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(9r), matrix, [wire; courses...]))
    tape_inner = screen(conductor, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
    semicon_inner = screen(tape_inner, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
    main = insulation(semicon_inner, xlpe; t = 28.0e-3, tag = :core_insulation)
    semicon_outer = screen(main, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
    tape_outer = screen(
        semicon_outer, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
    # The screen wires lie on the tape under them, and the copper tape on the wires.
    strand = Solid(:sheath_wires, Circular(r), copper)
    strip = Solid(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)
    wire_course = CircularPattern(14, boundary(tape_outer), strand.shape)
    tape_course = CircularPattern(1, offset(tape_outer, 2r), strip.shape)
    wire_screen = Terminal(:sheath,
        Stranded(:screen_matrix, offset(tape_outer, 2r + 0.1e-3), matrix,
            [helical.(repeat(strand, wire_course), LayRatio(10.0), wire_course.r);
             helical.(repeat(strip, tape_course), LayRatio(10.0), tape_course.r)]))
    water_blocking = screen(
        wire_screen, polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
    aluminum_tape = Terminal(:jacket,
        sheath(water_blocking, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape))
    build(CableDesign, "380kV_2000mm2", conductor, tape_inner, semicon_inner, main,
        semicon_outer, tape_outer, wire_screen, water_blocking, aluminum_tape,
        jacket(aluminum_tape, pe; t = 5.05e-3, tag = :jacket_insulation))
end
plot(cable_380kv)
```

### 640 kV cable

A copper core of 61 wires under an insulation of 32 mm, with a lead screen and an aluminum
tape under the jacket. The wires are pressed into a circle of 26.9 mm radius. They fill 90 %
of it, and each pressed wire has the area of the round wire.

```@example gallery
cable_640kv = let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    lead = Material(:conductor;
        electric = (; rho = 21.4e-8, mu_r = 0.999983, alpha = 0.00400))
    xlpe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.5))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    semicon1 = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    semicon2 = Material(:semicon; electric = (; rho = 500.0, eps_r = 1000.0))
    polyacrylate = Material(:semicon; electric = (; rho = 5.3e3, eps_r = 32.3))
    matrix = Material(:insulator; electric = (; rho = Inf))

    r = 0.0032718537481013924 # radius of a core wire [m]
    @design "640kV_2000mm2" begin
        @terminal :core begin
            stranded(copper; shape = Circular(r), n = (1, 6, 12, 18, 24),
                lay = LayRatio(13.0), boundary = Circular(26.9e-3), fill = matrix, tag = :core,
                packing = PowerDiagram())
        end
        screen(below, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(below, semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(below, xlpe; t = 32.0e-3, tag = :core_insulation)
        screen(below, semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(below, polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            sheath(below, lead; t = 3.3e-3, tag = :sheath_lead_screen)
        end
        jacket(below, pe; t = 3.0e-3, tag = :sheath_inner)
        @terminal :jacket begin
            sheath(below, aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(below, pe; t = 6.05e-3, tag = :jacket_insulation)
    end
end
plot(cable_640kv)
```

### 220 kV cable with segments of wires

The [220 kV cable with a segmental core](@ref) with 61 aluminum wires in each segment of its
core. A segment has a central wire and courses of 6, 12, 18 and 24 wires. The wires are pressed
into its sector, and each pressed wire has the area of the round wire. The wires are straight.

```@example gallery
cable_220kv = let
    aluminum = Material(:conductor;
        electric = (; rho = 2.8264e-8, mu_r = 1.000022, alpha = 0.00429))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    pe = Material(:insulator; electric = (; rho = 1.97e14, eps_r = 2.3))
    xlpe = Material(:insulator;
        electric = (; rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3))
    carbon_pe = Material(:semicon; electric = (; rho = 0.06, eps_r = 1000.0))

    R = 31.15e-3 # radius of the core [m]
    wedge = SectorShaped(0, R, π / 3, 0, 0.04R, Placement(0, 0))
    r = 1.475e-3 # radius of a wire [m]
    # The round strand has a central wire, and course k on the circle of radius 2kr. The
    # sector presses the strand.
    wire = Solid(:segment, Circular(r), aluminum)
    courses = [repeat(wire, CircularPattern(n; r = 2k * r, start_angle = π / 6))
               for (k, n) in enumerate((6, 12, 18, 24))]
    segment = Stranded(:segment_fill, wedge, pe, PowerDiagram(), [wire; courses...])
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(R), pe, repeat(segment, CircularPattern(6; r = 0))))
    binder = Solid(:conductor_binder, offset(conductor, 0.5e-3), pe)
    inner_semicon = Solid(:inner_semicon, offset(binder, 1.6e-3), carbon_pe)
    main = Solid(:xlpe, offset(inner_semicon, 20.3e-3), xlpe)
    outer_semicon = Solid(:outer_semicon, offset(main, 1.3e-3), carbon_pe)
    bedding_inner = Solid(:screen_bedding_inner, offset(outer_semicon, 0.3e-3), pe)
    wire_screen = Terminal(:sheath,
        wires(bedding_inner, copper; shape = Circular(1.11e-3), n = 65,
            lay = LayRatio(5.5012442232492), fill = pe, tag = :copper_screen_wires))
    bedding_outer = Solid(:screen_bedding_outer, offset(wire_screen, 0.73e-3), pe)
    foil = Terminal(:foil,
        Solid(:aluminium_foil, offset(bedding_outer, 0.2e-3), aluminum))
    build(CableDesign, "220kv_eaxecew_1x2500_252", conductor, binder, inner_semicon, main,
        outer_semicon, bedding_inner, wire_screen, bedding_outer, foil,
        Solid(:hdpe_oversheath, offset(foil, 4.8e-3), pe))
end
plot(cable_220kv)
```

### Equivalent of the 220 kV cable

The equivalent of the cable above, as [`CableData`](@ref) computes it. The 366 wires of
the core and their fill are one circle of one material. The 65 wires of the screen are one
annulus.

```@example gallery
plot(CableData(cable_220kv))
```

## Segmental conductors

### Segmental core of wires

A round center of 61 copper wires and six segments of 61 wires each, in a paper fill under
an insulation. The wires of the center are smaller than those of the segments. Each segment
is a round strand, a central wire with courses of 6, 12, 18 and 24 wires around it. The
segment is compacted into its wedge, and each pressed wire has the area of the round wire. The
wires fill 92 % of a segment.

```@example gallery
design = let
    paper = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 3.5))
    center = stranded(copper; shape = Circular(5.6e-3 / 9), n = (1, 6, 12, 18, 24),
        lay = LayRatio(12), boundary = Circular(5.6e-3), fill = air, tag = :center)
    wedge = SectorShaped(
        5.9e-3, 20.0e-3, deg2rad(58), 0, 0.8e-3, Placement(0, 0))
    segment = stranded(copper; shape = Circular(0.94e-3), n = (1, 6, 12, 18, 24),
        lay = LayRatio(14), boundary = wedge, fill = air, start_angle = π / 6, tag = :segment,
        packing = PowerDiagram())
    conductor = Terminal(:core,
        Stranded(:core_fill, Circular(20.2e-3), paper,
            [center; repeat(segment, CircularPattern(6; r = 0))]))
    build(CableDesign, "milliken", conductor,
        Solid(:insulation, offset(conductor, 2.5e-3), polymer))
end
plot(design)
```

## Cores in one jacket

### Phase and earth cores

A cable of three insulated copper phase cores and three smaller earth cores in the gaps, in
a PVC filler under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator; electric = (; rho = 1.0e13, eps_r = 4.0))
    function insulated(name, a, t)
        wire = Terminal(name, core(copper; r = a))
        return Group(wire, insulation(wire, pvc; t))
    end
    phase(name) = insulated(name, 1.5e-3, 0.8e-3)
    earth(name) = insulated(name, 0.4e-3, 0.3e-3)
    r, g = 2.3e-3 / sinpi(1 / 3), 3.6e-3
    flexible = [@at member (d * cospi(θ), d * sinpi(θ))
                for (member, d, θ) in (
        (phase(:a), r, 0), (phase(:b), r, 2 / 3), (phase(:c), r, 4 / 3),
        (earth(:e1), g, 1 / 3), (earth(:e2), g, 1), (earth(:e3), g, 5 / 3))]
    @design "cores" begin
        Enclosure(:filler, Circular(5.5e-3), pvc, flexible)
        jacket(below, pvc; t = 1.5e-3)
    end
end
plot(design)
```

### Cores around a pilot core

A pilot core with six insulated copper cores of the same size around it, in a PVC filler
under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator; electric = (; rho = 1.0e13, eps_r = 4.0))
    function signal(name)
        wire = Terminal(name, core(copper; r = 0.7e-3))
        return Group(wire, insulation(wire, pvc; t = 0.5e-3))
    end
    around = cores(signal.((:c1, :c2, :c3, :c4, :c5, :c6)); r = 2.4e-3)
    pilot = [signal(:pilot); around]
    @design "cores" begin
        Enclosure(:filler, Circular(4.0e-3), pvc, pilot)
        jacket(below, pvc; t = 1.5e-3)
    end
end
plot(design)
```

### Cores in two layers

Insulated copper cores in two rings of 8 and 16, in a PVC filler under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator; electric = (; rho = 1.0e13, eps_r = 4.0))
    function signal(name)
        wire = Terminal(name, core(copper; r = 0.7e-3))
        return Group(wire, insulation(wire, pvc; t = 0.5e-3))
    end
    layers = [cores([signal(Symbol(prefix, k)) for k in 1:n]; r = 1.2e-3 / sinpi(1 / n))
              for (prefix, n) in ((:inner, 8), (:outer, 16))]
    control = [first(layers); last(layers)]
    @design "cores" begin
        Enclosure(:filler, Circular(8.0e-3), pvc, control)
        jacket(below, pvc; t = 1.5e-3)
    end
end
plot(design)
```

## Pipes and ducts

### Pipe inside a pipe

A cable of three insulated cores in oil inside a steel pipe and its jacket, off the axis of
a larger pipe with a coating.

```@example gallery
design = let
    oil = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.2))
    function phase(name)
        wire = Terminal(name, core(copper; r = 2.0e-3))
        return Group(wire, insulation(wire, polymer; t = 1.0e-3))
    end
    bundle = duct(oil; shape = Circular(8.0e-3), tag = :inner_fill,
        components = cores(phase.((:a, :b, :c)); r = 3.6e-3))
    wall = Terminal(:inner_pipe, sheath(bundle, steel; t = 1.0e-3, tag = :inner_pipe))
    inner = Group(bundle, wall, jacket(wall, polymer; t = 1.0e-3, tag = :inner_jacket))
    outer = Enclosure(:fill, Circular(30.0e-3), air, [@at inner (12.0e-3, 5.0e-3)])
    pipe = Terminal(:pipe, Solid(:pipe, offset(outer, 3.0e-3), steel))
    build(CableDesign, "nested", outer, pipe,
        Solid(:coating, offset(pipe, 2.0e-3), polymer))
end
plot(design)
```

### Rectangular duct

A row of three insulated copper cores in the air of a rectangular duct of 60 mm by 30 mm,
with a polymer wall.

```@example gallery
design = let
    function phase(name)
        wire = Terminal(name, core(copper; r = 5.0e-3))
        return Group(wire, insulation(wire, polymer; t = 3.0e-3))
    end
    components = [@at phase(name) (x, 0.0)
                  for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
    w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
    @design "duct" begin
        duct(air; shape = Rectangular(w, h), components)
        jacket(below, polymer; t, tag = :wall)
    end
end
plot(design)
```

### Rectangular duct with a metal wall

The same cores in the same duct with an aluminum wall under a polymer jacket.

```@example gallery
design = let
    function phase(name)
        wire = Terminal(name, core(copper; r = 5.0e-3))
        return Group(wire, insulation(wire, polymer; t = 3.0e-3))
    end
    components = [@at phase(name) (x, 0.0)
                  for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
    w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
    trunk = duct(air; shape = Rectangular(w, h), components)
    wall = Terminal(:trunk, sheath(trunk, aluminum; t, tag = :trunk))
    build(CableDesign, "trunk", trunk, wall, jacket(wall, polymer; t = 2.0e-3))
end
plot(design)
```

## Ropes

### Rope of stranded conductors

A rope of seven stranded conductors of 1 + 6 copper wires, one on the axis and six around
it, under an insulation.

```@example gallery
design = let
    strand = stranded(copper; shape = Circular(1.5e-3), n = (1, 6), lay = LayRatio(12),
        boundary = Circular(4.5e-3))
    laid = Terminal(:core,
        rope(strand; n = (1, 6), lay = LayRatio(14), boundary = Circular(13.5e-3)))
    build(CableDesign, "rope", laid,
        Solid(:insulation, offset(laid, 4.0e-3), polymer))
end
plot(design)
```

## Sector-shaped conductors

### Solid sector

A copper sector of 120° with rounded corners under an insulation of 1 mm.

```@example gallery
design = let
    sector = SectorShaped(
        0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
    conductor = Terminal(:core, Solid(:core, sector, copper))
    build(CableDesign, "sector_core", conductor,
        Solid(:insulation, offset(conductor, 1.0e-3), polymer))
end
plot(design)
```

### Stranded sector

An aluminum core of 19 wires in a sector-shaped air fill, under a PVC insulation. The core
is a round strand of wires of 1.14 mm in radius, a central wire with courses of 6 and 12
wires around it. The round wires do not fit in the sector. With
`packing = PowerDiagram()`, they are pressed into it, and the area of each wire is preserved.
The angle `start_angle` rotates the round strand in the sector.

```@example gallery
design = let
    wedge = SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    conductor = Terminal(:core,
        stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
            lay = LayRatio(12), boundary = wedge, fill = air, start_angle = π / 6,
            tag = :wires, packing = PowerDiagram()))
    build(CableDesign, "sector", conductor,
        Solid(:insulation, offset(conductor, 1.1e-3), pvc))
end
plot(design)
```

### Sector of round wires

The same sector around 19 wires of 1.05 mm in radius. With the default `packing`, the
wires are placed in the sector with their radii unchanged. No wire crosses another wire or the
sector, and each wire has the lay of its course.

```@example gallery
design = let
    wedge = SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    conductor = Terminal(:core,
        stranded(aluminum; shape = Circular(1.05e-3), n = (1, 6, 12),
            lay = LayRatio(12), boundary = wedge, fill = air, tag = :wires))
    build(CableDesign, "sector", conductor,
        Solid(:insulation, offset(conductor, 1.1e-3), pvc))
end
plot(design)
```

### Three-core cable of stranded sectors

A cable of three such cores, each under its PVC insulation, in a PVC filler under a neutral
of 30 copper wires and a jacket.

```@example gallery
design = let
    wedge = SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    strands = stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
        lay = LayRatio(12), boundary = wedge, fill = air, start_angle = π / 6, tag = :wires,
        packing = PowerDiagram())
    phase(name) = Group(Terminal(name, strands),
        Solid(:insulation, offset(strands, 1.1e-3), pvc))
    r_wire, r_center = 0.79e-3, 14.36e-3
    bundle = Enclosure(:filler, Circular(r_center - r_wire), pvc,
        cores(phase.((:a, :b, :c)); r = 0))
    strand = Circular(r_wire)
    neutral = Terminal(:neutral,
        Stranded(:neutral_fill, offset(bundle, 2r_wire), pvc,
            repeat(Solid(:neutral_wires, strand, copper),
                CircularPattern(30, boundary(bundle), strand))))
    build(CableDesign, "three_sectors", bundle, neutral,
        Solid(:jacket, offset(neutral, 2.1e-3), pvc))
end
plot(design)
```

## Single-core cables

### Solid wire

A solid copper wire of 4 mm radius.

```@example gallery
design = build(CableDesign, "solid_wire",
    Terminal(:core, core(copper; r = 4.0e-3)))
plot(design)
```

### Insulated solid wire

The copper wire of 4 mm radius under an insulation of 1 mm.

```@example gallery
design = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3)
    end
    insulation(below, polymer; t = 1.0e-3)
end
plot(design)
```

### Core with a sheath and an armor

A solid copper core under an insulation between two semiconductive screens, a copper sheath,
a bedding, a steel armor and a jacket.

```@example gallery
design = @design "core_and_tubes" begin
    @terminal :core begin
        core(copper; r = 10.0e-3)
    end
    screen(below, semicon; t = 1.0e-3)
    insulation(below, polymer; t = 8.0e-3)
    screen(below, semicon; t = 1.0e-3)
    @terminal :sheath begin
        sheath(below, copper; t = 1.0e-3)
    end
    bedding(below, polymer; t = 2.0e-3)
    @terminal :armor begin
        sheath(below, steel; t = 3.0e-3, tag = :armor)
    end
    jacket(below, polymer; t = 4.0e-3)
end
plot(design)
```

### Tube around a filler

A copper tube around an oil filler, under an insulation.

```@example gallery
design = let
    channel = filler(oil, Circular(5.0e-3))
    tube = Terminal(:core, core(copper, offset(channel, 5.0e-3)))
    build(CableDesign, "tube_and_filler", channel, tube,
        insulation(tube, polymer; t = 8.0e-3))
end
plot(design)
```

### Stranded core

A copper core of 1 + 6 + 12 round wires in an air fill.

```@example gallery
design = let
    a = 1.5e-3
    strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
        boundary = Circular(5a), fill = air)
    build(CableDesign, "bare_strands",
        Terminal(:core, strands))
end
plot(design)
```

### Rods around a central wire

A central copper wire and 6 + 12 square copper rods, each bent into an annular sector of its
area, in an air fill.

```@example gallery
design = let
    a = 1.5e-3
    wire = core(copper; r = a)
    rods = stranded(wire, copper; shape = Rectangular(2a, 2a), n = (6, 12),
        lay = LayRatio(12), boundary = offset(wire, 4a), fill = air)
    build(CableDesign, "bare_rods", Terminal(:core, Group(wire, rods)))
end
plot(design)
```

### Wires around a filler

A core of 12 + 18 copper wires in an oil fill, around an oil filler.

```@example gallery
design = let
    a = 1.5e-3
    channel = filler(oil, Circular(4a))
    hollow = stranded(channel, copper; shape = Circular(a), n = (12, 18),
        lay = LayRatio(12), boundary = offset(channel, 4a), fill = oil)
    build(CableDesign, "strands_and_filler", channel, Terminal(:core, hollow))
end
plot(design)
```

### Insulated stranded core

The core of 1 + 6 + 12 copper wires under an insulation.

```@example gallery
design = let
    a = 1.5e-3
    strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
        boundary = Circular(5a), fill = air)
    @design "insulated_strands" begin
        @terminal :core begin
            strands
        end
        insulation(below, polymer; t = 8.0e-3)
    end
end
plot(design)
```

### Insulated wires around a filler

The core of 12 + 18 copper wires around an oil filler, under an insulation.

```@example gallery
design = let
    a = 1.5e-3
    channel = filler(oil, Circular(4a))
    hollow = Terminal(:core,
        stranded(channel, copper; shape = Circular(a), n = (12, 18),
            lay = LayRatio(12), boundary = offset(channel, 4a), fill = oil))
    build(CableDesign, "insulated_strands_and_filler", channel, hollow,
        insulation(hollow, polymer; t = 8.0e-3))
end
plot(design)
```

### Screened stranded core

A core of 19 wires under a semiconductive tape of 12 strips and an insulation. The screen
over the insulation has 40 wires and a copper tape of 16 strips, under a jacket. The strips
of each tape cover about 90 % of the circle that they lie on.

```@example gallery
design = let
    a, b, w, t = 1.5e-3, 0.5e-3, 6.0e-3, 0.1e-3
    strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
        boundary = Circular(5a), fill = air)
    @design "screened_strands" begin
        @terminal :core begin
            strands
        end
        tape(below, semicon; w = 3.6e-3, t = 0.5e-3, n = 12, lay = LayRatio(10), fill = air,
            tag = :binder)
        insulation(below, polymer; t = 8.0e-3)
        @terminal :screen begin
            wires(below, copper; shape = Circular(b), n = 40, lay = LayRatio(10), fill = air,
                tag = :screen)
            tape(below, copper; w, t, n = 16, lay = LayRatio(10))
        end
        jacket(below, polymer; t = 2.0e-3)
    end
end
plot(design)
```

### Stranded core with a screen of flat wires

The core of 19 wires under an insulation, then a screen of 24 flat copper wires of 4 mm by
0.8 mm under a jacket. The flat wires lie side by side on the insulation, each bent into an
annular sector of its area.

```@example gallery
design = let
    a, w, t = 1.5e-3, 4.0e-3, 0.8e-3
    strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
        boundary = Circular(5a), fill = air)
    @design "flat_wire_screen" begin
        @terminal :core begin
            strands
        end
        insulation(below, polymer; t = 8.0e-3)
        @terminal :screen begin
            tape(below, copper; w, t, n = 24, lay = LayRatio(10), fill = air, tag = :screen)
        end
        jacket(below, polymer; t = 2.0e-3)
    end
end
plot(design)
```

## Cable systems

Each system is one of the [reference systems](computing.md#Reference-systems), and its `id`
is the name of its problem.

### 18/30 kV cables with a solid core in trefoil

A trefoil of three copies of the [18/30 kV cable with a solid core](@ref) that touch, the
lower two at 1 m depth.

```@example gallery
system = let
    spacing = 2r_ex(boundary(cable_30kv)) # [m]
    placements = trefoil(cable_30kv; spacing,
        at = Placement(0.0, -1.0 + spacing / (2sqrt(3)))) # [m]
    build(CableSystem, fill(cable_30kv, 3), placements;
        connections = [[:core => k, :sheath => 0] for k in 1:3],
        id = "cable_30kv_630mm2_trefoil", line_length = 1.0) # [m]
end
plot(system)
```

### 18/30 kV NA2XS2Y cables in trefoil

A trefoil of three copies of the [18/30 kV NA2XS2Y cable](@ref) that touch, about a center
at 1 m depth.

```@example gallery
system = let
    placements = trefoil(cable_30kv_na2xs2y; spacing = 2r_ex(boundary(cable_30kv_na2xs2y)),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_30kv_na2xs2y, 3), placements;
        connections = [[:core => 2k - 1, :sheath => 2k] for k in 1:3],
        id = "cable_30kv_na2xs2y_630mm2_trefoil", line_length = 1000.0)
end
plot(system)
```

### 132 kV cables in a row

A horizontal row of three copies of the [132 kV cable](@ref) at 1 m depth, 0.5 m apart.

```@example gallery
system = let
    placements = flat(cable_132kv; n = 3, spacing = 0.5, at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_132kv, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:3],
        id = "cable_132kv_630mm2_flathor", line_length = 1000.0)
end
plot(system)
```

### 18 kV cables in trefoil

A trefoil of three copies of the [18 kV cable](@ref) about a center at 1 m depth, their axes
1.1 outer diameters apart.

```@example gallery
system = let
    placements = trefoil(cable_18kv; spacing = 2.2r_ex(boundary(cable_18kv)),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_18kv, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:3],
        id = "cable_18kv_1000mm2_trefoil", line_length = 1000.0)
end
plot(system)
```

### 380 kV cables in a column

A vertical column of three copies of the [380 kV cable](@ref), 0.5 m apart, the top one at
1 m depth.

```@example gallery
system = let
    placements = flat(cable_380kv; n = 3, spacing = 0.5, angle = -π / 2,
        at = Placement(0.0, -1.5))
    build(CableSystem, fill(cable_380kv, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:3],
        id = "cable_380kv_2000mm2_flatver", line_length = 1000.0)
end
plot(system)
```

### 220 kV cables with a segmental core in trefoil

A trefoil of three copies of the [220 kV cable with segments of wires](@ref) about a center
at 1 m depth. Their axes are 1.1 outer diameters apart.

```@example gallery
system = let
    placements = trefoil(cable_220kv; spacing = 2.2r_ex(boundary(cable_220kv)),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_220kv, 3), placements;
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :foil => 3k] for k in 1:3],
        id = "cable_220kv_milliken_1x2500_252_trefoil", line_length = 1000.0)
end
plot(system)
```

### 640 kV bipole

A pair of the [640 kV cable](@ref) at 1 m depth, 1 m apart.

```@example gallery
system = let
    build(CableSystem, fill(cable_640kv, 2), [Placement(-0.5, -1.0), Placement(0.5, -1.0)];
        connections = [[:core => 3k - 2, :sheath => 3k - 1, :jacket => 3k] for k in 1:2],
        id = "cable_640kv_2000mm2_bipole", line_length = 1000.0)
end
plot(system)
```
