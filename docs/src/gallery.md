# Cable gallery

Each block of this page declares one cable, or one system of the cables above it, and draws
its cross-section with `plot`. The
package adds the method of `plot` for designs, blueprints and systems when Makie loads, here
through CairoMakie. Makie exports a `Circle` of its own, so the line `using LineCableModels: Circular`
after `using LineCableModels, CairoMakie` selects the primitive of the package.

```@setup gallery
using LineCableModels, CairoMakie
using LineCableModels: Circular
copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
library_copper = Material(:conductor, 1.7241e-8, 1, 0.999994, 20, 0.00393)
aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
polymer = Material(:insulator, 1.0e14, 2.3)
pvc = Material(:insulator, Inf, 8.0)
pe = material(kind = :insulator, rho = 1.0e15, eps_r = 2.3)
xlpe = material(kind = :insulator, rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3)
oil = Material(:insulator, 1.0e12, 2.2)
semicon = Material(:semicon, 1000.0, 1000.0)
air = material(kind = :insulator, rho = Inf)
```

## Cables of the reference systems

These cables are the designs of the [reference systems](computing.md#Reference-systems).

### Bare wire

A solid copper wire of 42.5 mm radius.

```@example gallery
design = let
    metal = Terminal(:core, Region(:core_metal, Circular(0.0425), library_copper))
    build(CableDesign, "bare_wire", metal)
end
plot(design)
```

### Insulated wire

The copper wire of 42.5 mm radius under an insulation of 1 mm.

```@example gallery
design = let
    insulation = Material(:insulator, 1.97e14, 2.3)
    metal = Terminal(:core, Region(:core_metal, Circular(0.0425), library_copper))
    build(CableDesign, "insulated_wire", metal,
        Region(:core_insulation, Offset(1.0e-3), insulation))
end
plot(design)
```

### Coaxial cable with circular strands

A copper core of 37 wires under an insulation between semiconductive screens, a sheath, a
bedding, an armor of 40 steel wires and a jacket.

```@example gallery
design = let
    strand = Circular(1.5e-3)
    courses = [Lay(Helix(LayRatio(12)),
                   Repeat(CircularPattern(n; r = 3.0e-3k),
                       Region(Symbol(:core_strands_, k), strand, copper)))
               for (k, n) in enumerate((6, 12, 18))]
    armour = Lay(Helix(LayRatio(10)),
        Repeat(CircularPattern(40; r = 26.5e-3),
            Region(:armour_wires, Circular(2.0e-3), steel)))
    build(CableDesign, "coaxial",
        Terminal(:core,
            Group(Region(:core_fill, Circular(10.5e-3), air),
                Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
        Region(:core_semicon_inner, Offset(1.0e-3), semicon),
        Region(:core_insulation, Offset(8.0e-3), polymer),
        Region(:core_semicon_outer, Offset(1.0e-3), semicon),
        Terminal(:sheath, Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
        Region(:sheath_bedding, Offset(3.0e-3), polymer),
        Terminal(:armour, Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
        Region(:armour_jacket, Offset(4.0e-3), polymer))
end
plot(design)
```

### Coaxial cable with rectangular strands

The same cable with a core of a central copper wire and 36 rectangular strands, each bent
into an annular sector of its area.

```@example gallery
design = let
    strand = Rectangular(3.0e-3, 3.0e-3)
    courses = [Lay(Helix(LayRatio(12)),
                   Repeat(CircularPattern(n; r = 3.0e-3k),
                       Region(Symbol(:core_strands_, k), strand, copper)))
               for (k, n) in enumerate((6, 12, 18))]
    armour = Lay(Helix(LayRatio(10)),
        Repeat(CircularPattern(40; r = 26.5e-3),
            Region(:armour_wires, Circular(2.0e-3), steel)))
    build(CableDesign, "coaxial",
        Terminal(:core,
            Group(Region(:core_fill, Circular(10.5e-3), air),
                Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
        Region(:core_semicon_inner, Offset(1.0e-3), semicon),
        Region(:core_insulation, Offset(8.0e-3), polymer),
        Region(:core_semicon_outer, Offset(1.0e-3), semicon),
        Terminal(:sheath, Region(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper)),
        Region(:sheath_bedding, Offset(3.0e-3), polymer),
        Terminal(:armour, Group(Region(:armour_fill, Offset(4.0e-3), air), armour)),
        Region(:armour_jacket, Offset(4.0e-3), polymer))
end
plot(design)
```

### Insulated sector

An aluminum sector of 119° with rounded corners, under a PVC insulation of 1.1 mm and a PVC
jacket of 3 mm.

```@example gallery
design = let
    span, t = deg2rad(119.0), 1.1e-3
    sector = LineCableModels.SectorShaped(
        0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
    build(CableDesign, "insulated_sector",
        Terminal(:core, Region(:core, sector, aluminum)),
        Region(:core_insulation, Offset(t), pvc),
        Region(:jacket, Offset(3.0e-3), pvc))
end
plot(design)
```

### 220 kV cable with a segmental core

A core of six aluminum segments under an XLPE insulation between semiconductive screens, a
screen of 65 copper wires, an aluminum foil and a jacket.

```@example gallery
design = let
    semiconductive = Material(:semicon, 0.06, 1000.0)
    segment = Region(:segment,
        LineCableModels.SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), aluminum)
    build(CableDesign, "milliken_220kv",
        Terminal(:core,
            Group(Region(:core_fill, Circular(31.15e-3), pe),
                Repeat(CircularPattern(6; r = 0.0), segment))),
        Region(:binder, Offset(0.5e-3), pe),
        Region(:semicon_inner, Offset(1.6e-3), semiconductive),
        Region(:xlpe, Offset(20.3e-3), xlpe),
        Region(:semicon_outer, Offset(1.3e-3), semiconductive),
        Region(:bedding_inner, Offset(0.3e-3), pe),
        Terminal(:sheath,
            wires(copper; shape = Circular(1.11e-3), n = 65,
                lay = LayRatio(5.5012442232492), fill = pe, tag = :screen)),
        Region(:bedding_outer, Offset(0.73e-3), pe),
        Terminal(:foil, Region(:foil, Offset(0.2e-3), aluminum)),
        Region(:jacket, Offset(4.8e-3), pe))
end
plot(design)
```

### 1 kV cable of three sectors

A cable of three aluminum sectors, each under its PVC insulation, in a PVC filler under a
neutral of 30 copper wires and a jacket.

```@example gallery
design = let
    span, t = deg2rad(119.0), 1.1e-3
    sector = LineCableModels.SectorShaped(
        0, 10.24e-3, span, t / sind(60), 1.02e-3, Placement(0, 0))
    function insulated(name, θ)
        member = Stack(Terminal(name, Region(name, sector, aluminum)),
            Region(Symbol(name, :_insulation), Offset(t), pvc))
        return Placement(0.0, 0.0, θ) => member
    end
    r_wire, r_center, r_outer = 0.79e-3, 14.36e-3, 17.25e-3
    build(CableDesign, "NAYCWY_3x95_30x2_5",
        Enclosure(Region(:filler, Circular(r_center - r_wire), pvc),
            (insulated(:a, 0.0), insulated(:b, 2π / 3),
                insulated(:c, 4π / 3))),
        Terminal(:neutral,
            Group(Region(:neutral_fill, Offset(2r_wire), pvc),
                Repeat(CircularPattern(30; r = Offset(0)),
                    Region(:neutral_wires, Circular(r_wire), copper)))),
        Region(:jacket, Offset(r_outer - r_center - r_wire), pvc))
end
plot(design)
```

### 36 kV pipe-type cable

A pipe-type cable of three round aluminum cores, each under its XLPE insulation, in an XLPE
filler inside a steel pipe under a polyethylene jacket.

```@example gallery
design = let
    pipe_aluminum = Material(:conductor, 3.365e-8, 1, 1, 20, 0.00429)
    pipe_steel = Material(:conductor, 7.0e-8, 1, 10, 20, 0.0045)
    offset = 2 * 28.0e-3 / sqrt(3)
    function round_core(name, θ)
        conductor = Region(name, Circular(19.5e-3, Placement(offset, 0.0)), pipe_aluminum)
        member = Stack(Terminal(name, conductor),
            Region(Symbol(name, :_insulation), Offset(8.5e-3), xlpe))
        return Placement(0.0, 0.0, θ) => member
    end
    build(CableDesign, "pipe_type_3x1000",
        Enclosure(Region(:filler, Circular(62.0e-3), xlpe),
            (round_core(:a, 0.0), round_core(:b, 2π / 3),
                round_core(:c, 4π / 3))),
        Terminal(:pipe, Region(:pipe, Offset(3.0e-3), pipe_steel)),
        Region(:jacket, Offset(5.0e-3), pe))
end
plot(design)
```

### 18/30 kV cable with a solid core

A solid aluminum core of 630 mm² under an XLPE insulation of 8 mm between semiconductive
screens, then a copper sheath under a polyethylene jacket.

```@example gallery
cable_30kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.0, 20.0, 0.00403) # [Ω·m], [°C], [1/°C]
    xlpe = Material(:insulator, 1.0e14, 2.3) # [Ω·m]
    polyethylene = Material(:insulator, 1.0e14, 2.3) # [Ω·m]
    @design "xlpe_18_30kv_1x630al" begin
        @terminal :core begin
            core(aluminum; r = 14.16e-3, tag = :core) # [m]
        end
        screen(semicon; t = 0.8e-3, tag = :semicon_inner) # [m]
        insulation(xlpe; t = 8.0e-3, tag = :insulation) # [m]
        screen(semicon; t = 0.8e-3, tag = :semicon_outer) # [m]
        @terminal :sheath begin
            sheath(copper; t = 0.3e-3, tag = :screen) # [m]
        end
        jacket(polyethylene; t = 2.5e-3, tag = :jacket) # [m]
    end
end
plot(cable_30kv)
```

### 18/30 kV NA2XS2Y cable

An aluminum core of 61 wires under an insulation between semiconductive screens, and a
screen of 60 copper wires with a tape under a jacket.

```@example gallery
cable_30kv_na2xs2y = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)

    r = 3.65e-3 / 2 # radius of a core wire [m]
    r_screen = 0.85e-3 / 2 # radius of a screen wire [m]
    @design "na2xs2y_1x630_35_18_30kv" begin
        @terminal :core begin
            # The central wire is a strand at the radius 0. The courses start at the angle 0,
            # and the even ones half a pitch further.
            Group(Region(:core_fill, Circular(9r), air),
                Stack(
                    Repeat(CircularPattern(1; r = 0.0), Region(:core, Circular(r), aluminum)),
                    (Lay(Helix(LayRatio(15.0)),
                         Repeat(CircularPattern(n; r = Offset(0), start_angle = φ0),
                             Region(:core, Circular(r), aluminum)))
                    for (n, φ0) in zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))...))
            screen(semicon1; t = 0.5e-3, tag = :inner_semiconductor)
            insulation(xlpe; t = 8.0e-3)
            screen(semicon2; t = 0.4e-3, tag = :outer_semiconductor)
        end
        @terminal :sheath begin
            Group(Region(:screen_matrix, Offset(2r_screen + 0.1e-3), air),
                Stack(
                    Lay(Helix(LayRatio(15.0)),
                        Repeat(CircularPattern(60; r = Offset(0)),
                            Region(:sheath_wires, Circular(r_screen), copper))),
                    Lay(Helix(LayRatio(15.0)),
                        Repeat(CircularPattern(1; r = Offset(0)),
                            Region(:sheath_copper_tape, Rectangular(15.0e-3, 0.1e-3), copper)))))
        end
        jacket(pe; t = 2.7e-3)
    end
end
plot(cable_30kv_na2xs2y)
```

### 132 kV cable

A copper core of 61 wires under an insulation of 16 mm and a screen of 19 wires, with an
aluminum tape under the jacket.

```@example gallery
cable_132kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)
    polyacrylate = Material(:semicon, 5.3e3, 32.3)
    matrix = Material(:insulator, Inf)

    r = 0.0036648500338805653 / 2 # radius of a core wire [m]
    r_screen = 0.0025881867280128637 / 2 # radius of a screen wire [m]
    @design "132kV_630mm2" begin
        @terminal :core begin
            # The central wire is a strand at the radius 0. The courses start at the angle 0,
            # and the even ones half a pitch further.
            Group(Region(:core_fill, Circular(9r), matrix),
                Stack(
                    Repeat(CircularPattern(1; r = 0.0), Region(:core, Circular(r), copper)),
                    (Lay(Helix(LayRatio(13.0)),
                         Repeat(CircularPattern(n; r = Offset(0), start_angle = φ0),
                             Region(:core, Circular(r), copper)))
                    for (n, φ0) in zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))...))
        end
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(xlpe; t = 16.0e-3, tag = :core_insulation)
        screen(semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            Group(Region(:screen_matrix, Offset(2r_screen + 0.1e-3), matrix),
                Stack(
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(19; r = Offset(0)),
                            Region(:sheath_wires, Circular(r_screen), copper))),
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(1; r = Offset(0)),
                            Region(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)))))
        end
        screen(polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
        @terminal :jacket begin
            sheath(aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(pe; t = 5.05e-3, tag = :jacket_insulation)
    end
end
plot(cable_132kv)
```

### 18 kV cable

An aluminum core of 61 wires under an insulation of 8.3 mm and a screen of 49 wires, with
an aluminum tape under the jacket.

```@example gallery
cable_18kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)
    polyacrylate = Material(:semicon, 5.3e3, 32.3)
    matrix = Material(:insulator, Inf)

    r = 4.19e-3 / 2 # radius of a core wire [m]
    @design "18kV_1000mm2" begin
        @terminal :core begin
            # The central wire is a strand at the radius 0. The courses start at the angle 0,
            # and the even ones half a pitch further.
            Group(Region(:core_fill, Circular(9r), matrix),
                Stack(
                    Repeat(CircularPattern(1; r = 0.0), Region(:core, Circular(r), aluminum)),
                    (Lay(Helix(LayRatio(q)),
                         Repeat(CircularPattern(n; r = Offset(0), start_angle = φ0),
                             Region(:core, Circular(r), aluminum)))
                    for (n, q, φ0) in zip((6, 12, 18, 24), (15.0, 13.5, 12.5, 11.0),
                        (0.0, π / 12, 0.0, π / 24)))...))
        end
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(xlpe; t = 8.3e-3, tag = :core_insulation)
        screen(semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            Group(Region(:screen_matrix, Offset(0.94e-3 + 0.1e-3), matrix),
                Stack(
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(49; r = Offset(0)),
                            Region(:sheath_wires, Circular(0.47e-3), copper))),
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(1; r = Offset(0)),
                            Region(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)))))
        end
        screen(polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
        @terminal :jacket begin
            sheath(aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(pe; t = 5.0e-5, tag = :jacket_pe_face)
        jacket(pe; t = 3.4e-3, tag = :jacket_insulation)
    end
end
plot(cable_18kv)
```

### 380 kV cable

A copper core of 61 wires under an insulation of 28 mm and a screen of 14 wires, with an
aluminum tape under the jacket.

```@example gallery
cable_380kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)
    polyacrylate = Material(:semicon, 5.3e3, 32.3)
    matrix = Material(:insulator, Inf)

    r = 0.006543707496202785 / 2 # radius of a core wire and of a screen wire [m]
    @design "380kV_2000mm2" begin
        @terminal :core begin
            # The central wire is a strand at the radius 0. The courses start at the angle 0,
            # and the even ones half a pitch further.
            Group(Region(:core_fill, Circular(9r), matrix),
                Stack(
                    Repeat(CircularPattern(1; r = 0.0), Region(:core, Circular(r), copper)),
                    (Lay(Helix(LayRatio(13.0)),
                         Repeat(CircularPattern(n; r = Offset(0), start_angle = φ0),
                             Region(:core, Circular(r), copper)))
                    for (n, φ0) in zip((6, 12, 18, 24), (0.0, π / 12, 0.0, π / 24)))...))
        end
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(xlpe; t = 28.0e-3, tag = :core_insulation)
        screen(semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            Group(Region(:screen_matrix, Offset(2r + 0.1e-3), matrix),
                Stack(
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(14; r = Offset(0)),
                            Region(:sheath_wires, Circular(r), copper))),
                    Lay(Helix(LayRatio(10.0)),
                        Repeat(CircularPattern(1; r = Offset(0)),
                            Region(:sheath_copper_tape, Rectangular(10.0e-3, 0.1e-3), copper)))))
        end
        screen(polyacrylate; t = 0.94e-3, tag = :sheath_water_blocking)
        @terminal :jacket begin
            sheath(aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(pe; t = 5.05e-3, tag = :jacket_insulation)
    end
end
plot(cable_380kv)
```

### 640 kV cable

A copper core of 61 wires under an insulation of 32 mm, with a lead screen and an aluminum
tape under the jacket. A circle with a radius of 26.9 mm presses the wires. They fill 90 % of
it, and each wire keeps the area that it has round.

```@example gallery
cable_640kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    lead = Material(:conductor, 21.4e-8, 1.0, 0.999983, 20.0, 0.00400)
    xlpe = Material(:insulator, 1.97e14, 2.5)
    pe = Material(:insulator, 1.97e14, 2.3)
    semicon1 = Material(:semicon, 1000.0, 1000.0)
    semicon2 = Material(:semicon, 500.0, 1000.0)
    polyacrylate = Material(:semicon, 5.3e3, 32.3)
    matrix = Material(:insulator, Inf)

    r = 0.0032718537481013924 # radius of a core wire [m]
    @design "640kV_2000mm2" begin
        @terminal :core begin
            stranded(copper; shape = Circular(r), n = (1, 6, 12, 18, 24),
                lay = LayRatio(13.0), boundary = Circular(26.9e-3), fill = matrix, tag = :core,
                packing = PowerDiagram())
        end
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_inner)
        screen(semicon1; t = 0.768e-3, tag = :core_semicon_inner)
        insulation(xlpe; t = 32.0e-3, tag = :core_insulation)
        screen(semicon2; t = 0.472e-3, tag = :core_semicon_outer)
        screen(polyacrylate; t = 0.3e-3, tag = :core_semicon_tape_outer)
        @terminal :sheath begin
            sheath(lead; t = 3.3e-3, tag = :sheath_lead_screen)
        end
        jacket(pe; t = 3.0e-3, tag = :sheath_inner)
        @terminal :jacket begin
            sheath(aluminum; t = 0.15e-3, tag = :jacket_aluminum_tape)
        end
        jacket(pe; t = 6.05e-3, tag = :jacket_insulation)
    end
end
plot(cable_640kv)
```

### 220 kV cable with segments of wires

The [220 kV cable with a segmental core](@ref) with 61 aluminum wires in each segment of its
core. A segment has a central wire and courses of 6, 12, 18 and 24 wires. Its sector presses
the wires, and each wire keeps the area that it has round. The wires run straight.

```@example gallery
cable_220kv = let
    aluminum = Material(:conductor, 2.8264e-8, 1.0, 1.000022, 20.0, 0.00429)
    copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
    pe = Material(:insulator, 1.97e14, 2.3)
    xlpe = material(kind = :insulator, rho = 1.97e14, eps_r = 2.5, tan_delta = 1.0e-3)
    carbon_pe = Material(:semicon, 0.06, 1000.0)

    R = 31.15e-3 # radius of the core [m]
    wedge = LineCableModels.SectorShaped(0, R, π / 3, 0, 0.04R, Placement(0, 0))
    segment = Group(Region(:segment_fill, wedge, pe),
        Packing(PowerDiagram(),
            Stack((Repeat(CircularPattern(n; r = Offset(0), start_angle = π / 6),
                       Region(:segment, Circular(1.475e-3), aluminum))
            for n in (1, 6, 12, 18, 24))...)))
    build(CableDesign, "220kv_eaxecew_1x2500_252",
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
end
plot(cable_220kv)
```

### Equivalent of the 220 kV cable

The blueprint of the cable above, as `make_blueprint` computes it. The 366 wires of
the core and their fill are one circle of one material. The 65 wires of the screen are one
annulus.

```@example gallery
plot(make_blueprint(cable_220kv))
```

## Segmental conductors

### Segmental core of wires

A core of 37 copper wires and six segments of 19 wires each, in a paper fill under an
insulation. The wires of the center are smaller than those of the segments. Each segment is
a round strand, a central wire with courses of 6 and 12 wires around it. Its compaction
presses it into its wedge, and each wire keeps the area that it has round.

```@example gallery
design = let
    paper = Material(:insulator, 1.0e12, 3.5)
    center = stranded(copper; shape = Circular(3.0e-3 / 7), n = (1, 6, 12, 18),
        lay = LayRatio(12), boundary = Circular(3.0e-3), fill = air, tag = :center)
    wedge = LineCableModels.SectorShaped(
        3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
    segment = stranded(copper; shape = Circular(0.6e-3), n = (1, 6, 12),
        lay = LayRatio(14), boundary = wedge, fill = air, start_angle = π / 6, tag = :segment,
        packing = PowerDiagram())
    build(CableDesign, "milliken",
        Terminal(:core,
            Group(Region(:core_fill, Circular(7.9e-3), paper),
                Stack(center, Repeat(CircularPattern(6; r = 0), segment)))),
        Region(:insulation, Offset(10.0e-3), polymer))
end
plot(design)
```

## Cores in one jacket

### Phase and earth cores

A cable of three insulated copper phase cores and three smaller earth cores in the gaps, in
a PVC filler under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator, 1.0e13, 4.0)
    phase = Stack(core(copper; r = 1.5e-3), insulation(pvc; t = 0.8e-3))
    earth = Stack(core(copper; r = 0.4e-3), insulation(pvc; t = 0.3e-3))
    r, g = 2.3e-3 / sinpi(1 / 3), 3.6e-3
    flexible = [Placement(d * cospi(θ), d * sinpi(θ)) => Terminal(name, part)
                for (name, part, d, θ) in (
        (:a, phase, r, 0), (:b, phase, r, 2 / 3), (:c, phase, r, 4 / 3),
        (:e1, earth, g, 1 / 3), (:e2, earth, g, 1), (:e3, earth, g, 5 / 3))]
    build(CableDesign, "cores",
        Enclosure(Region(:filler, Circular(5.5e-3), pvc), Tuple(flexible)),
        jacket(pvc; t = 1.5e-3))
end
plot(design)
```

### Cores around a pilot core

A pilot core with six insulated copper cores of the same size around it, in a PVC filler
under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator, 1.0e13, 4.0)
    signal = Stack(core(copper; r = 0.7e-3), insulation(pvc; t = 0.5e-3))
    around = cores(Terminal(:core, signal); r = 2.4e-3,
        names = (:c1, :c2, :c3, :c4, :c5, :c6))
    pilot = [Placement(0.0, 0.0) => Terminal(:pilot, signal); around...]
    build(CableDesign, "cores",
        Enclosure(Region(:filler, Circular(4.0e-3), pvc), Tuple(pilot)),
        jacket(pvc; t = 1.5e-3))
end
plot(design)
```

### Cores in two layers

Insulated copper cores in two rings of 8 and 16, in a PVC filler under a PVC jacket.

```@example gallery
design = let
    pvc = Material(:insulator, 1.0e13, 4.0)
    signal = Stack(core(copper; r = 0.7e-3), insulation(pvc; t = 0.5e-3))
    layers = [cores(Terminal(:core, signal); r = 1.2e-3 / sinpi(1 / n),
                  names = Tuple(Symbol(prefix, k) for k in 1:n))
              for (prefix, n) in ((:inner, 8), (:outer, 16))]
    control = [first(layers)..., last(layers)...]
    build(CableDesign, "cores",
        Enclosure(Region(:filler, Circular(8.0e-3), pvc), Tuple(control)),
        jacket(pvc; t = 1.5e-3))
end
plot(design)
```

## Pipes and ducts

### Pipe inside a pipe

A cable of three insulated cores in oil inside a steel pipe and its jacket, off the axis of
a larger pipe with a coating.

```@example gallery
design = let
    oil = Material(:insulator, 1.0e14, 2.2)
    phase = Terminal(:core,
        Stack(core(copper; r = 2.0e-3), insulation(polymer; t = 1.0e-3)))
    wall = (Terminal(:inner_pipe, sheath(steel; t = 1.0e-3, tag = :inner_pipe)),
        jacket(polymer; t = 1.0e-3, tag = :inner_jacket))
    inner = Assembly(
        duct(oil; shape = Circular(8.0e-3), tag = :inner_fill,
            components = cores(phase; r = 3.6e-3, names = (:a, :b, :c))), wall...)
    place = Placement(12.0e-3, 5.0e-3)
    build(CableDesign, "nested",
        Enclosure(Region(:fill, Circular(30.0e-3), air), (place => inner,)),
        Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
        Region(:coating, Offset(2.0e-3), polymer))
end
plot(design)
```

### Rectangular duct

A row of three insulated copper cores in the air of a rectangular duct of 60 mm by 30 mm,
with a polymer wall.

```@example gallery
design = let
    part = Stack(core(copper; r = 5.0e-3), insulation(polymer; t = 3.0e-3))
    members = [Placement(x, 0.0) => Terminal(name, part)
               for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
    components = Tuple(members)
    w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
    build(CableDesign, "duct", duct(air; shape = Rectangular(w, h), components),
        jacket(polymer; t, tag = :wall))
end
plot(design)
```

### Rectangular duct with a metal wall

The same cores in the same duct with an aluminum wall under a polymer jacket.

```@example gallery
design = let
    part = Stack(core(copper; r = 5.0e-3), insulation(polymer; t = 3.0e-3))
    members = [Placement(x, 0.0) => Terminal(name, part)
               for (name, x) in ((:a, -18.0e-3), (:b, 0.0), (:c, 18.0e-3))]
    components = Tuple(members)
    w, h, t = 60.0e-3, 30.0e-3, 3.0e-3
    build(CableDesign, "trunk", duct(air; shape = Rectangular(w, h), components),
        Terminal(:trunk, sheath(aluminum; t, tag = :trunk)), jacket(polymer; t = 2.0e-3))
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
    laid = rope(strand; n = (1, 6), lay = LayRatio(14), boundary = Circular(13.5e-3))
    build(CableDesign, "rope", Terminal(:core, laid),
        Region(:insulation, Offset(4.0e-3), polymer))
end
plot(design)
```

## Sector-shaped conductors

### Solid sector

A copper sector of 120° with rounded corners under an insulation of 1 mm.

```@example gallery
design = let
    sector = LineCableModels.SectorShaped(
        0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0))
    build(CableDesign, "sector_core",
        Terminal(:core, Region(:core, sector, copper)),
        Region(:insulation, Offset(1.0e-3), polymer))
end
plot(design)
```

### Stranded sector

An aluminum core of 19 wires in a sector-shaped air fill, under a PVC insulation. The core
is a round strand of wires of 1.14 mm in radius, a central wire with courses of 6 and 12
wires around it. The sector does not leave the wires round. With
`packing = PowerDiagram()`, the group presses them into it. Each wire keeps its area. The
angle `start_angle` turns the round strand in the sector.

```@example gallery
design = let
    wedge = LineCableModels.SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    core = stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
        lay = LayRatio(12), boundary = wedge, fill = air, start_angle = π / 6, tag = :wires,
        packing = PowerDiagram())
    build(CableDesign, "sector", Terminal(:core, core),
        Region(:insulation, Offset(1.1e-3), pvc))
end
plot(design)
```

### Sector of round wires

The same sector around 19 wires of 1.05 mm in radius. With the default `packing`, the
group places the wires in the sector, and each wire keeps its radius. No wire crosses
another wire or the sector, and each wire keeps the lay of its course.

```@example gallery
design = let
    wedge = LineCableModels.SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    core = stranded(aluminum; shape = Circular(1.05e-3), n = (1, 6, 12),
        lay = LayRatio(12), boundary = wedge, fill = air, tag = :wires)
    build(CableDesign, "sector", Terminal(:core, core),
        Region(:insulation, Offset(1.1e-3), pvc))
end
plot(design)
```

### Three-core cable of stranded sectors

A cable of three such cores, each under its PVC insulation, in a PVC filler under a neutral
of 30 copper wires and a jacket.

```@example gallery
design = let
    wedge = LineCableModels.SectorShaped(
        0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
    core = stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
        lay = LayRatio(12), boundary = wedge, fill = air, start_angle = π / 6, tag = :wires,
        packing = PowerDiagram())
    r_wire, r_center = 0.79e-3, 14.36e-3
    member = Terminal(:core, Stack(core, Region(:insulation, Offset(1.1e-3), pvc)))
    build(CableDesign, "three_sectors",
        Enclosure(Region(:filler, Circular(r_center - r_wire), pvc),
            cores(member; r = 0, names = (:a, :b, :c))),
        Terminal(:neutral,
            Group(Region(:neutral_fill, Offset(2r_wire), pvc),
                Repeat(CircularPattern(30; r = Offset(0)),
                    Region(:neutral_wires, Circular(r_wire), copper)))),
        Region(:jacket, Offset(2.1e-3), pvc))
end
plot(design)
```

## Single-core cables

### Solid wire

A solid copper wire of 4 mm radius.

```@example gallery
design = @design "solid_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3)
    end
end
plot(design)
```

### Insulated solid wire

The copper wire of 4 mm radius under an insulation of 1 mm.

```@example gallery
design = @design "insulated_wire" begin
    @terminal :core begin
        core(copper; r = 4.0e-3)
        insulation(polymer; t = 1.0e-3)
    end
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
        screen(semicon; t = 1.0e-3)
        insulation(polymer; t = 8.0e-3)
        screen(semicon; t = 1.0e-3)
    end
    @terminal :sheath begin
        sheath(copper; t = 1.0e-3)
        bedding(polymer; t = 2.0e-3)
    end
    @terminal :armor begin
        sheath(steel; t = 3.0e-3, tag = :armor)
        jacket(polymer; t = 4.0e-3)
    end
end
plot(design)
```

### Tube around a filler

A copper tube around an oil filler, under an insulation.

```@example gallery
design = @design "tube_and_filler" begin
    filler(oil; shape = Circular(5.0e-3))
    @terminal :core begin
        solid(copper; shape = Offset(5.0e-3))
        insulation(polymer; t = 8.0e-3)
    end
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
    @design "bare_strands" begin
        @terminal :core begin
            strands
        end
    end
end
plot(design)
```

### Rods around a central wire

A central copper wire and 6 + 12 square copper rods, each bent into an annular sector of its
area, in an air fill.

```@example gallery
design = let
    a = 1.5e-3
    @design "bare_rods" begin
        @terminal :core begin
            core(copper; r = a)
            stranded(
                copper; shape = Rectangular(2a, 2a), n = (6, 12), lay = LayRatio(12),
                boundary = Offset(4a), fill = air)
        end
    end
end
plot(design)
```

### Wires around a filler

A core of 12 + 18 copper wires in an oil fill, around an oil filler.

```@example gallery
design = let
    a = 1.5e-3
    hollow = stranded(copper; shape = Circular(a), n = (12, 18), lay = LayRatio(12),
        boundary = Offset(4a), fill = oil)
    @design "strands_and_filler" begin
        filler(oil; shape = Circular(4a))
        @terminal :core begin
            hollow
        end
    end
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
            insulation(polymer; t = 8.0e-3)
        end
    end
end
plot(design)
```

### Insulated wires around a filler

The core of 12 + 18 copper wires around an oil filler, under an insulation.

```@example gallery
design = let
    a = 1.5e-3
    hollow = stranded(copper; shape = Circular(a), n = (12, 18), lay = LayRatio(12),
        boundary = Offset(4a), fill = oil)
    @design "insulated_strands_and_filler" begin
        filler(oil; shape = Circular(4a))
        @terminal :core begin
            hollow
            insulation(polymer; t = 8.0e-3)
        end
    end
end
plot(design)
```

### Screened stranded core

A core of 19 wires under an open semiconductive tape and an insulation, then a screen of 40
wires and a tape under a jacket.

```@example gallery
design = let
    a, b, w, t = 1.5e-3, 0.5e-3, 10.0e-3, 0.1e-3
    strands = stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
        boundary = Circular(5a), fill = air)
    @design "screened_strands" begin
        @terminal :core begin
            strands
            tape(semicon; w = 20.0e-3, t = 0.5e-3, lay = LayRatio(10), fill = air,
                tag = :binder)
            insulation(polymer; t = 8.0e-3)
        end
        @terminal :screen begin
            wires(copper; shape = Circular(b), n = 40, lay = LayRatio(10), fill = air,
                tag = :screen)
            tape(copper; w, t, lay = LayRatio(10))
            jacket(polymer; t = 2.0e-3)
        end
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
            insulation(polymer; t = 8.0e-3)
        end
        @terminal :screen begin
            tape(copper; w, t, n = 24, lay = LayRatio(10), fill = air, tag = :screen)
            jacket(polymer; t = 2.0e-3)
        end
    end
end
plot(design)
```

## Cable systems

Each system is one of the [reference systems](computing.md#Reference-systems), under the name
of its problem.

### `cable_30kv_630mm2_trefoil`

A trefoil of three copies of the [18/30 kV cable with a solid core](@ref) that touch, the
lower two at 1 m depth.

```@example gallery
system = let
    spacing = 2r_ex(cable_30kv.outer) # [m]
    placements = trefoil(cable_30kv; spacing,
        at = Placement(0.0, -1.0 + spacing / (2sqrt(3)))) # [m]
    build(CableSystem, fill(cable_30kv, 3), placements;
        connections = [(core = k, sheath = 0) for k in 1:3],
        id = "cable_30kv_630mm2_trefoil", line_length = 1.0) # [m]
end
plot(system)
```

### `cable_30kv_na2xs2y_630mm2_trefoil`

A trefoil of three copies of the [18/30 kV NA2XS2Y cable](@ref) that touch, about a center
at 1 m depth.

```@example gallery
system = let
    placements = trefoil(cable_30kv_na2xs2y; spacing = 2r_ex(cable_30kv_na2xs2y.outer),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_30kv_na2xs2y, 3), placements;
        connections = [(core = 2k - 1, sheath = 2k) for k in 1:3],
        id = "cable_30kv_na2xs2y_630mm2_trefoil", line_length = 1000.0)
end
plot(system)
```

### `cable_132kv_630mm2_flathor`

A horizontal row of three copies of the [132 kV cable](@ref) at 1 m depth, 0.5 m apart.

```@example gallery
system = let
    placements = flat(cable_132kv; n = 3, spacing = 0.5, at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_132kv, 3), placements;
        connections = [(core = 3k - 2, sheath = 3k - 1, jacket = 3k) for k in 1:3],
        id = "cable_132kv_630mm2_flathor", line_length = 1000.0)
end
plot(system)
```

### `cable_18kv_1000mm2_trefoil`

A trefoil of three copies of the [18 kV cable](@ref) about a center at 1 m depth, their axes
1.1 outer diameters apart.

```@example gallery
system = let
    placements = trefoil(cable_18kv; spacing = 2.2r_ex(cable_18kv.outer),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_18kv, 3), placements;
        connections = [(core = 3k - 2, sheath = 3k - 1, jacket = 3k) for k in 1:3],
        id = "cable_18kv_1000mm2_trefoil", line_length = 1000.0)
end
plot(system)
```

### `cable_380kv_2000mm2_flatver`

A vertical column of three copies of the [380 kV cable](@ref), 0.5 m apart, the top one at
1 m depth.

```@example gallery
system = let
    placements = flat(cable_380kv; n = 3, spacing = 0.5, angle = -π / 2,
        at = Placement(0.0, -1.5))
    build(CableSystem, fill(cable_380kv, 3), placements;
        connections = [(core = 3k - 2, sheath = 3k - 1, jacket = 3k) for k in 1:3],
        id = "cable_380kv_2000mm2_flatver", line_length = 1000.0)
end
plot(system)
```

### `cable_220kv_milliken_1x2500_252_trefoil`

A trefoil of three copies of the [220 kV cable with segments of wires](@ref) about a center
at 1 m depth. Their axes are 1.1 outer diameters apart.

```@example gallery
system = let
    placements = trefoil(cable_220kv; spacing = 2.2r_ex(cable_220kv.outer),
        at = Placement(0.0, -1.0))
    build(CableSystem, fill(cable_220kv, 3), placements;
        connections = [(core = 3k - 2, sheath = 3k - 1, foil = 3k) for k in 1:3],
        id = "cable_220kv_milliken_1x2500_252_trefoil", line_length = 1000.0)
end
plot(system)
```

### `cable_640kv_2000mm2_bipole`

A pair of the [640 kV cable](@ref) at 1 m depth, 1 m apart.

```@example gallery
system = let
    build(CableSystem, fill(cable_640kv, 2), [Placement(-0.5, -1.0), Placement(0.5, -1.0)];
        connections = [(core = 3k - 2, sheath = 3k - 1, jacket = 3k) for k in 1:2],
        id = "cable_640kv_2000mm2_bipole", line_length = 1000.0)
end
plot(system)
```
