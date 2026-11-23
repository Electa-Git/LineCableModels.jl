using LineCableModels.DataModel: gmr, EmptyBoundary
using LineCableModels.BaseGeometry: Contour, gmd
using LineCableModels.Commons: tolerance

@testset "DataModel flatten" begin
    flatten = LineCableModels.flatten
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    polymer = Material(:insulator, 1.0e14, 2.3)
    air = material(kind = :insulator, rho = Inf)

    @testset "a region stands for a conductor of a resistance and a geometric mean radius" begin
        for S in (Circle(3.0e-3), Annulus(1.0e-3, 3.0e-3), Rectangle(10.0e-3, 5.0e-3))
            medium = Region(:tube, S, 2.5e-4, 1.1e-3, 20.0, 0.004).material
            @test medium.rho / area(S) ≈ 2.5e-4 rtol = 1e-12
            @test gmr(S, medium.mu_r) ≈ 1.1e-3 rtol = 1e-12
            @test (medium.T0, medium.alpha) == (20.0, 0.004)
        end
    end

    @testset "a terminal over one circle or annulus is its own equivalent" begin
        design = build(CableDesign, "thin_tube",
            Region(:bore, Circle(0.03 * (1 - 1e-8)), polymer),
            Terminal(:core, Region(:tube, Annulus(0.03 * (1 - 1e-8), 0.03), steel)),
            Region(:jacket, Offset(1e-3), polymer))
        core = flatten(design.tree.items[2])
        @test core.name == :core
        @test core.part.tag == :tube
        @test core.part.primitive === Annulus(0.03 * (1 - 1e-8), 0.03)
        @test core.part.material === steel
        wire = build(CableDesign, "wire",
            Terminal(:core, Region(:wire, Circle(2e-3, Placement(5e-3, 0)), copper)))
        @test flatten(only(wire.tree.items)).part.primitive ===
              Circle(2e-3, Placement(5e-3, 0))
    end

    @testset "a round outline is the cross-section, from where the part inside it ends" begin
        tube = flatten(Circle(5e-3), Circle(2e-3))
        @test [r_in(tube), r_ex(tube)] == [2e-3, 5e-3]
        @test flatten(Circle(5e-3), EmptyBoundary()) === Circle(5e-3)
        # The tube lies about the center of its outline.
        at = Placement(20e-3, -5e-3)
        moved = flatten(Circle(5e-3, at), Circle(2e-3, at))
        @test [r_in(moved), r_ex(moved)] == [2e-3, 5e-3]
        @test moved.at == at
    end

    @testset "any other outline is the cross-section itself" begin
        bar = Rectangle(10e-3, 5e-3)
        @test flatten(bar, EmptyBoundary()) === bar
    end

    @testset "a terminal over one region that is not round is its declaration" begin
        bar = Region(:bar, Rectangle(10e-3, 5e-3), copper)
        screen = Region(:screen, Offset(0.2e-3), copper)
        design = build(CableDesign, "bar", Terminal(:core, bar),
            Region(:insulation, Offset(1e-3), polymer), Terminal(:screen, screen))
        core, insulation, tube = design.tree.items
        @test flatten(core) == Terminal(:core, bar)
        # A layer that an offset declares has no cross-section of its own: it stays resolved.
        @test flatten(tube) === tube
        @test flatten(Terminal(:core, bar)) == Terminal(:core, bar)
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, and the fill is no layer.
    @testset "a conductor in a fill that is not round is the outline of the fill" begin
        square = Rectangle(20.0e-3, 20.0e-3)
        design = build(CableDesign, "square",
            Terminal(:core,
                Group(Region(:fill, square, polymer), Region(:wire, Circle(5.0e-3), copper))),
            Region(:insulation, Offset(2.0e-3), polymer))
        core, insulation = flatten(design.tree).items
        @test core.part.tag == :core
        @test core.part.primitive === square
        # The square has the resistance and the geometric mean radius of the wire.
        @test core.part.material.rho / area(square) ≈ copper.rho / (π * 5.0e-3^2) rtol = 1e-12
        @test gmr(square, core.part.material.mu_r) ≈ gmr(Circle(5.0e-3), 1.0) rtol = 1e-12
        @test core.part.material.alpha ≈ copper.alpha
        @test insulation == Region(:insulation, Offset(2.0e-3), polymer)
    end

    @testset "a conductor with a tube around it merges into the outline of the tube" begin
        bar = Region(:bar, Rectangle(10e-3, 5e-3), copper)
        design = build(CableDesign, "plated",
            Terminal(:core, Stack(bar, Region(:plating, Offset(0.5e-3), steel))),
            Region(:insulation, Offset(1e-3), polymer))
        # The plating is magnetic and the bar is not, and `flatten` warns of the merge.
        core,
        insulation = (@test_logs (
            :warn, r"merges metals of different relative permeability") flatten(design.tree)).items
        metal = design.regions[1:2]
        outline = core.part.primitive
        @test area(outline) ≈ sum(placed -> area(placed.shape), metal) rtol = 1e-12
        @test area(outline) / core.part.material.rho ≈
              sum(placed -> area(placed.shape) / placed.source.material.rho, metal) rtol = 1e-12
        @test insulation == Region(:insulation, Offset(1e-3), polymer)
        # The merged cable is a cable, and it is its own flattened form.
        cable = build(CableDesign, "merged", core, insulation)
        @test flatten(cable.tree) == Stack(core, insulation)
        @test area(cable.outer) ≈ area(design.outer) rtol = 1e-12
    end

    @testset "the strands of a terminal associate in parallel" begin
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circle(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        design = build(CableDesign, "stranded",
            Terminal(:core,
                Group(Region(:core_fill, Circle(7.5e-3), air),
                    Stack(Region(:core_centre, Circle(1.5e-3), copper), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        core = first(flatten(design.tree).items)
        region = core.part.part
        @test core.name == :core
        @test region.tag == :core
        @test r_in(region.primitive) == 0
        @test r_ex(region.primitive) ≈ 7.5e-3
        # The centre wire lies straight, and each of the 18 laid wires is longer by its
        # overlength.
        conductance = (1 + 18 / sqrt(1 + (π / 12)^2)) * π * 1.5e-3^2 / copper.rho
        @test region.material.rho / (π * 7.5e-3^2) ≈ inv(conductance) rtol = 1e-12
        @test region.material.alpha ≈ copper.alpha
        # Equal wires of unit permeability have the geometric mean radius of their
        # distances, with the weights of their conductances.
        wires = [placed.shape for placed in design.regions[1:19]]
        w = [1; fill(inv(sqrt(1 + (π / 12)^2)), 18)]
        w ./= sum(w)
        log_g = sum(w[i] * w[j] *
                    log(i == j ? gmr(wires[i], 1.0) :
                        hypot((centroid(wires[i]) .- centroid(wires[j]))...))
        for i in eachindex(wires), j in eachindex(wires))
        @test log(7.5e-3) - region.material.mu_r / 4 ≈ log_g
    end

    # The core of a Milliken cable is one group around seven groups of wires. One group is
    # the round center, and six are segments. The wires of a segment lie on two arcs about
    # the center of the cable, inside a wedge. The conductor is the circle of the fill of
    # paper around the segments.
    @testset "the groups inside a group associate once each, then together" begin
        paper = Material(:insulator, 1.0e12, 3.5)
        a = 1.0e-3
        center = stranded(copper; shape = Circle(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circle(3a), fill = air, tag = :center)
        arcs = [Lay(Helix(LayRatio(14)),
                    Repeat(CircularPattern(n; r, φ0 = -φ, span = 2φ),
                        Region(:segment_wires, Circle(a), copper)))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.Sector(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(Region(:segment_fill, wedge, air), Stack(arcs...))
        design = build(CableDesign, "milliken",
            Terminal(:core,
                Group(Region(:core_fill, Circle(7.9e-3), paper),
                    Stack(center, Repeat(CircularPattern(6; r = 0), segment)))),
            Region(:insulation, Offset(10.0e-3), polymer))
        @test [(row.name, length(row.regions)) for row in design.terminals] == [(:core, 37)]
        core, insulation = flatten(design.tree).items
        region = core.part.part
        @test region.primitive === Circle(7.9e-3)
        # The 7 wires of the center come first, then the 5 wires of each segment. Equal
        # wires have conductances in the inverse ratio of their overlengths.
        wires = [placed.shape
                 for placed in design.regions
                 if placed.source.material === copper]
        members = [[1:7]; [(8 + 5k):(12 + 5k) for k in 0:5]]
        G = [1; fill(inv(hypot(1, π / 12)), 6); fill(inv(hypot(1, π / 14)), 30)]
        R = copper.rho / (π * a^2 * sum(G))
        @test region.material.rho / area(region.primitive) ≈ R rtol = 1e-12
        # The geometric mean distance of two members weighs the distances between their
        # wires by the shares of the wires in each member. A member with itself gives its
        # geometric mean radius: one value for the center and one for the six segments.
        function mutual(A, B)
            return sum(G[i] * G[j] *
                       log(i == j ? gmr(wires[i], 1.0) :
                           hypot((centroid(wires[i]) .- centroid(wires[j]))...))
            for i in A, j in B) / (sum(G[A]) * sum(G[B]))
        end
        own = [mutual(members[1], members[1]); fill(mutual(members[2], members[2]), 6)]
        w = [sum(G[A]) for A in members] ./ sum(G)
        log_g = sum(w .^ 2 .* own) +
                2sum(w[k] * w[l] * mutual(members[k], members[l])
        for k in 1:7 for l in (k + 1):7)
        @test log(gmr(region.primitive, region.material.mu_r)) ≈ log_g rtol = 1e-12
        # A wire at the radius r of a course of lay ratio q makes 1 / (2 r q) turns per
        # unit length.
        turns = [0; fill(inv(2 * 2a * 12), 6);
                 repeat([fill(inv(2 * 4.7e-3 * 14), 2); fill(inv(2 * 6.7e-3 * 14), 3)], 6)]
        N = sum(G .* turns) / sum(G)
        @test core.part.helix.dir / pitch(core.part.helix, 7.9e-3) ≈ N rtol = 1e-12
        # The core computes as the solid conductor of that resistance, that geometric mean
        # radius and those turns does.
        solid = build(CableDesign, "solid",
            Terminal(:core,
                Lay(Helix(LayRatio(1 / (2 * 7.9e-3 * N))),
                    Region(:core, Circle(7.9e-3), R, exp(log_g), 20, copper.alpha))),
            Region(:insulation, Offset(10.0e-3), polymer))
        results = map((design, solid)) do cable
            system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
                connections = [(core = 1,)], id = cable.id, line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation())
        end
        @test first(results).Z ≈ last(results).Z rtol = 1e-12
        @test first(results).Y ≈ last(results).Y rtol = 1e-12
    end

    # A rope has seven members of seven wires each. One member lies on the axis of the rope
    # and six lie around it. A wire is the center of its member or one of the six around it.
    # The overlengths of the strand lay and of the rope lay multiply. The rope lay gives its
    # turns to every wire of a member around the axis. The strand lay gives turns in the
    # member on the axis alone, since in any other member it winds about the axis of that
    # member.
    @testset "the lays of a rope multiply their overlengths and add their turns about its axis" begin
        a = 1.5e-3
        member = stranded(copper; shape = Circle(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circle(3a))
        around = Repeat(CircularPattern(6; r = Offset(0)), member)
        ℓ_s, ℓ_r = hypot(1, π / 12), hypot(1, π / 14)
        N_s, N_r = inv(2 * 2a * 12), inv(2 * 6a * 14)
        # Each case gives the members around the axis. Then come the overlengths and the
        # turns of the wires, for the member on the axis and for a member around it.
        for (course, lengths, turns) in (
            (Lay(Helix(LayRatio(14)), around),
                [1; fill(ℓ_s, 6); ℓ_r; fill(ℓ_s * ℓ_r, 6)], [0; fill(N_s, 6); fill(N_r, 7)]),
            (around, [1; fill(ℓ_s, 6); 1; fill(ℓ_s, 6)], [0; fill(N_s, 6); zeros(7)]))
            design = build(CableDesign, "rope",
                Terminal(:core,
                    Group(Region(:rope_fill, Circle(9a), air), Stack(member, course))),
                Region(:insulation, Offset(4.0e-3), polymer))
            @test [(row.name, length(row.regions)) for row in design.terminals] ==
                  [(:core, 49)]
            core = first(flatten(design.tree).items)
            region = core.part.part
            @test [r_in(region.primitive), r_ex(region.primitive)] ≈ [0, 9a]
            # The 7 wires of the member on the axis come first, then the 7 of each member
            # around it.
            wires = [placed.shape
                     for placed in design.regions
                     if placed.source.material === copper]
            G = inv.([lengths[1:7]; repeat(lengths[8:14], 6)])
            @test region.material.rho / area(region.primitive) ≈
                  copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
            w = G ./ sum(G)
            log_g = sum(w[i] * w[j] *
                        log(i == j ? gmr(wires[i], 1.0) :
                            hypot((centroid(wires[i]) .- centroid(wires[j]))...))
            for i in eachindex(wires), j in eachindex(wires))
            @test log(gmr(region.primitive, region.material.mu_r)) ≈ log_g rtol = 1e-12
            N = sum(w .* [turns[1:7]; repeat(turns[8:14], 6)])
            @test core.part.helix.dir / pitch(core.part.helix, 9a) ≈ N rtol = 1e-12
        end
    end

    # The segments of a Milliken core follow one lay about its axis. A segment follows the
    # helix at the radius of the centroid of its wedge, and so does each of its wires.
    @testset "the segments of a core laid up take the lay at the centroid of their outline" begin
        a = 1.0e-3
        arcs = [Repeat(CircularPattern(n; r, φ0 = -φ, span = 2φ),
                    Region(:segment_wires, Circle(a), copper))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.Sector(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(Region(:segment_fill, wedge, air), Stack(arcs...))
        design = build(CableDesign, "segments",
            Terminal(:core,
                Group(Region(:core_fill, Circle(7.9e-3), air),
                    Stack(Region(:center, Circle(3.0e-3), copper),
                        Lay(Helix(LayRatio(14)),
                            Repeat(CircularPattern(6; r = 0), segment))))),
            Region(:insulation, Offset(10.0e-3), polymer))
        core = first(flatten(design.tree).items)
        region = core.part.part
        # The center is one wire of 3 mm, straight on the axis. Each of the 30 wires of the
        # segments is longer by the overlength of the lay.
        G = [9; fill(inv(hypot(1, π / 14)), 30)]
        @test region.material.rho / area(region.primitive) ≈
              copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
        N = sum(G[2:end]) / sum(G) * inv(2 * hypot(centroid(wedge)...) * 14)
        @test core.part.helix.dir / pitch(core.part.helix, 7.7e-3) ≈ N rtol = 1e-12
    end

    @testset "a terminal resolves to its conductor, with its layers beside it" begin
        # A layer declared inside the terminal is the layer declared after it. The design
        # has one resolved form, in which the terminal contains its metal alone.
        bar = Region(:bar, Rectangle(10e-3, 5e-3), copper)
        layer = Region(:insulation, Offset(1e-3), polymer)
        alone = build(CableDesign, "cable", Terminal(:core, bar), layer)
        inside = build(CableDesign, "cable", Terminal(:core, Stack(bar, layer)))
        @test [(row.name, row.regions) for row in inside.terminals] == [(:core, [1])]
        @test [nameof(typeof(item)) for item in alone.tree.items] == [:Terminal, :CablePart]
        @test alone.tree.items[1].part === alone.regions[1]
        # A stack inside a stack gives its parts in their order, and a terminal inside a
        # terminal gives its parts to the terminal around it.
        for parts in ((Terminal(:core, Stack(bar)), layer),
            (Stack(Terminal(:core, bar)), Stack(layer)),
            (Terminal(:core, Stack(Terminal(:bar, bar), layer)),),
            (Terminal(:core, Terminal(:bar, bar)), layer))
            @test build(CableDesign, "cable", parts...).tree == alone.tree
        end
        @test inside.tree == alone.tree
        # One region with all the metal of its terminal is its own flattened form.
        @test flatten(alone.tree) == Stack(Terminal(:core, bar), layer)
        # A group of one wire that fills its container flattens to that wire. A wire inside
        # a wider container flattens to the circle of the container, with the resistance of
        # the wire.
        wire = Region(:wire, Circle(5e-3), copper)
        filling = build(CableDesign, "filling",
            Terminal(:core, Group(Region(:fill, Circle(5e-3), polymer), wire)))
        @test flatten(filling.tree) == Stack(Terminal(:core, wire))
        grouped = build(CableDesign, "grouped",
            Terminal(:core, Group(Region(:fill, Circle(6e-3), polymer), wire)))
        conductor = only(flatten(grouped.tree).items).part
        @test conductor.primitive === Circle(6e-3)
        @test conductor.material.rho / 6e-3^2 ≈ copper.rho / 5e-3^2 rtol = 1e-12
        # One region that fills a container other than a circle flattens to that region too.
        for shape in
            (LineCableModels.Sector(0, 10e-3, 2π / 3, 1e-3, 1.5e-3, Placement(0, 0)),
            Rectangle(10e-3, 5e-3), LineCableModels.Ellipse(6e-3, 4e-3))
            core = Region(:core, shape, copper)
            filled = build(CableDesign, "filled",
                Terminal(:core, Group(Region(:fill, shape, polymer), core)))
            @test first(flatten(filled.tree).items) == Terminal(:core, core)
        end
        single = build(CableDesign, "single",
            Terminal(:core,
                stranded(copper; shape = Circle(5e-3), n = (1,), lay = LayRatio(12),
                    boundary = Circle(5e-3))))
        @test first(flatten(single.tree).items) ==
              Terminal(:core, Region(:stranded, Circle(5e-3), copper))
        # A tube around a filler, with the filler and the insulation inside the terminal.
        duct = Region(:duct, Circle(5e-3), polymer)
        tube = Region(:tube, Offset(5e-3), copper)
        outside = build(CableDesign, "cable", duct, Terminal(:core, tube), layer)
        for block in (Stack(duct, tube, layer), Stack(Stack(duct, tube), layer))
            @test build(CableDesign, "cable", Terminal(:core, block)).tree == outside.tree
        end
        @test [nameof(typeof(item)) for item in flatten(outside.tree).items] ==
              [:Region, :Terminal, :Region]
        # A conductor that `flatten` reduced, with the lay of its turns, is its own flattened
        # form with its layer inside its terminal or after it.
        reduced = Lay(Helix(Pitch(0.2)), Region(:core, Circle(5e-3), copper))
        inside = build(CableDesign, "cable", Terminal(:core, Stack(reduced, layer)))
        outside = build(CableDesign, "cable", Terminal(:core, reduced), layer)
        @test inside.tree == outside.tree
        @test first(flatten(inside.tree).items) == Terminal(:core, reduced)
        # A screen that an offset declares around the insulation of the bar keeps its
        # resolved part, with its jacket inside the terminal or after it.
        screen = Region(:screen, Offset(0.2e-3), copper)
        jacket = Region(:jacket, Offset(2e-3), polymer)
        inside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, Stack(screen, jacket)))
        outside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, screen), jacket)
        @test inside.tree == outside.tree
        @test flatten(inside.tree).items[3] == outside.tree.items[3]
        # The conductive parts of a terminal that follow one another are one conductor.
        sheath = Region(:sheath, Offset(1e-3), copper)
        joined = build(CableDesign, "cable", Terminal(:core, Stack(bar, sheath, layer)))
        @test [nameof(typeof(item)) for item in joined.tree.items] ==
              [:Terminal, :CablePart]
        @test first(joined.tree.items).part isa Stack
        # Conductors with a dielectric between them resolve to a terminal of the name on
        # each side of it. The coaxial reduction takes them as terminals of their own.
        apart = build(CableDesign, "cable", Terminal(:core, Stack(bar, layer, sheath)))
        @test apart.tree ==
              build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:core, sheath)).tree
        @test only(apart.terminals).regions == [1, 3]
        @test_throws "the terminal :core is declared in two parts of its stack" flatten(apart.tree)
    end

    @testset "a stack declares the conductor of a terminal in one part" begin
        tape = Region(:sheath_tape, Annulus(2e-3, 2.2e-3), copper)
        wires = Region(:sheath_tube, Offset(1e-3), copper)
        core = Region(:bore, Circle(2e-3), polymer)
        twice = build(CableDesign, "twice", core, Terminal(:sheath, tape),
            Terminal(:sheath, wires))
        @test_throws ArgumentError flatten(twice.tree)
        once = build(CableDesign, "once", core, Terminal(:sheath, Stack(tape, wires)))
        bore, sheath = flatten(once.tree).items
        @test sheath.name == :sheath
        @test [r_in(sheath.part.primitive), r_ex(sheath.part.primitive)] ≈ [2e-3, 3.2e-3]
    end

    # Metal of two terminals in contact is one node of the circuit. Wires of radius 1 mm
    # lie at 2 mm from the center, in a container of 3 mm or of 3.5 mm. The conductor is the
    # circle of its container, and a screen on the container is in contact with it.
    @testset "two terminals of a stack lie apart" begin
        contact = "the terminals :core and :screen are in contact with no dielectric between them"
        screen = Terminal(:screen, Region(:screen, Offset(1.0e-3), copper))
        wire = Terminal(:core, Region(:core, Circle(10.0e-3), copper))
        @test_throws contact flatten(build(CableDesign, "tubes", wire, screen))
        @test_throws contact flatten(build(CableDesign, "no_thickness", wire,
            Region(:film, Offset(0.0), polymer), screen))
        film = flatten(build(CableDesign, "film", wire,
            Region(:film, Offset(1.0e-6), polymer), screen).tree)
        @test [item.name for item in film.items if item isa Terminal] == [:core, :screen]
        strands = Stack(Region(:center, Circle(1.0e-3), copper),
            Repeat(CircularPattern(6; r = 2.0e-3), Region(:wire, Circle(1.0e-3), copper)))
        @test_throws contact flatten(build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circle(3.0e-3), air), strands)), screen))
        @test_throws contact flatten(build(CableDesign, "short",
            Terminal(:core, Group(Region(:core_fill, Circle(3.5e-3), air), strands)), screen))
        sector = Terminal(:core,
            Region(:core,
                LineCableModels.Sector(
                    0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)),
                copper))
        @test_throws contact flatten(build(CableDesign, "sector", sector, screen))
        @test length(flatten(build(CableDesign, "insulated_sector", sector,
            Region(:insulation, Offset(1.0e-3), polymer), screen).tree).items) == 3
    end

    @testset "a stack flattens to the tubes of its terminals and their layers" begin
        helix = Helix(LayRatio(12))
        courses = [Lay(helix,
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circle(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        strands = Stack(Region(:core_centre, Circle(1.5e-3), copper), courses...)
        design = build(CableDesign, "loose",
            Terminal(:core, Group(Region(:core_fill, Circle(8.0e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer),
            Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer))
        flat = flatten(design.tree)
        core, insulation, sheath, jacket = flat.items
        @test (core.name, insulation.tag, sheath.name, jacket.tag) ==
              (:core, :insulation, :sheath, :jacket)
        # The wires end 0.5 mm inside the container of their fill. The conductor is the
        # circle of the container, and the insulation is its annulus.
        tube = core.part.part.primitive
        @test tube === Circle(8.0e-3)
        @test [r_in(insulation.primitive), r_ex(insulation.primitive)] ≈ [8.0e-3, 11.0e-3]
        # The lay over the region of the core gives the turns of its current. Its helix has
        # the lay length 1 / N. The layers of the interval have the materials of their
        # declarations.
        radii = [3.0e-3, 6.0e-3]
        G = [1; fill(inv(overlength(helix, radii[1])), 6);
             fill(inv(overlength(helix, radii[2])), 12)]
        turns = [0; fill(inv(helix.dir * pitch(helix, radii[1])), 6);
                 fill(inv(helix.dir * pitch(helix, radii[2])), 12)]
        N = sum(G .* turns) / sum(G)
        @test core.part.helix.dir / pitch(core.part.helix, r_ex(tube)) ≈ N rtol = 1e-12
        @test insulation.material === polymer
        # A tube of one annulus has no turns.
        @test sheath.part.material === copper
        @test jacket.material === polymer

        reached = build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circle(7.5e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer))
        # Wires that reach the container of their group give the same two parts.
        core, insulation = flatten(reached.tree).items
        @test core.part.part.primitive === Circle(7.5e-3)

        nested = build(CableDesign, "nested",
            Stack(Terminal(:core, Region(:wire, Circle(2e-3), copper)),
                Region(:insulation, Offset(1e-3), polymer)),
            Region(:jacket, Offset(1e-3), polymer))
        @test length(flatten(nested.tree).items) == 3
    end

    @testset "a tape and its fill are one layer of the composite material" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        design = build(CableDesign, "open_tape",
            Terminal(:core, Region(:core, Circle(10.0e-3), copper)),
            tape(polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound),
            Region(:insulation, Offset(1.0e-3), polymer))
        core, layer, insulation = flatten(design.tree).items
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        @test layer.tag == :tape_fill
        @test layer.material isa Material{Float64, :insulator}
        @test [r_in(layer.primitive), r_ex(layer.primitive)] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / layer.material.rho ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test layer.material.eps_r ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test layer.material.eps_r * layer.material.tan_delta ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        @test insulation.material === polymer
    end

    @testset "the group of a terminal gives its conductor the outline of its container" begin
        # A core in a fill is the circle of the fill, with the resistance of the core.
        filled = build(CableDesign, "filled",
            Terminal(:core,
                Group(Region(:core_fill, Circle(16.0e-3), polymer),
                    Region(:core, Circle(10.0e-3), copper))),
            Region(:insulation, Offset(4.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), copper)))
        core, insulation, screen = flatten(filled.tree).items
        @test core.name == :core
        @test core.part.primitive === Circle(16.0e-3)
        @test core.part.material.rho / 16.0e-3^2 ≈ copper.rho / 10.0e-3^2 rtol = 1e-12
        @test screen.part.primitive === Annulus(20.0e-3, 21.0e-3)
        # A fill around a rod and the wires of a terminal gives a tube from the axis.
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circle(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        rod = build(CableDesign, "rod",
            Terminal(:core,
                Group(Region(:core_fill, Circle(7.5e-3), air),
                    Stack(Region(:rod, Circle(1.5e-3), polymer), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        tube, insulation = flatten(rod.tree).items
        region = tube.part.part
        @test tube.name == :core
        @test [r_in(region.primitive), r_ex(region.primitive)] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.rho * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test region.material.rho / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    @testset "foreach visits the regions of a resolved part from the inside out" begin
        design = build(CableDesign, "armoured",
            Terminal(:core, Region(:core, Circle(24.5e-3), copper)),
            Terminal(:armour,
                Group(Region(:armour_fill, Offset(4.0e-3), air),
                    Repeat(CircularPattern(40; r = 26.5e-3),
                        Region(:armour_wires, Circle(2.0e-3), steel)))))
        tags, areas = Symbol[], Float64[]
        foreach(design.tree) do placed
            push!(tags, placed.source.tag)
            push!(areas, area(placed.shape))
        end
        @test tags == [placed.source.tag for placed in design.regions]
        @test sum(areas) ≈ area(design.outer)
    end

    @testset "a layer that is no annulus is refused" begin
        design = build(CableDesign, "tube_split_dielectric",
            Region(:bore, Circle(1e-3), polymer),
            Terminal(:core, Region(:tube, Annulus(1e-3, 2e-3), copper)),
            Repeat(CircularPattern(2; r = Offset(0)),
                Region(:insulation, Rectangle(2.5π * 1e-3, 1e-3), polymer)))
        @test_throws ArgumentError flatten(design.tree)
    end

    @testset "a group about a center lies about that center when flattened" begin
        at = Placement(30e-3, 0)
        design = build(CableDesign, "aside",
            Terminal(:core,
                Group(Region(:core_fill, Circle(16.0e-3, at), polymer),
                    Region(:core, Circle(10.0e-3, at), copper))),
            Region(:jacket, Offset(2.0e-3), polymer))
        core, jacket = flatten(design.tree).items
        @test core.part.primitive === Circle(16.0e-3, at)
        @test jacket == Region(:jacket, Annulus(16.0e-3, 16.0e-3 + 2.0e-3, at), polymer)
    end

    @testset "the wires of a strand that cross their container take pressed outlines" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.Sector(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        core = stranded(aluminum; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
            boundary = sector, fill = air, packing = PowerDiagram())
        design = build(CableDesign, "sector", Terminal(:core, core),
            Region(:insulation, Offset(1.1e-3), polymer))
        wires = [placed.shape
                 for placed in design.regions if placed.source.material === aluminum]
        @test length(wires) == 19
        # Each wire keeps its area and lies within the sector. The common region of any two
        # wires is empty.
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
        @test all(wire -> wire ⊆ sector, wires)
        @test all(isempty((Contour(wires[i]) ∩ Contour(wires[j])).outer)
        for i in 1:19 for j in (i + 1):19)
        # The flattened conductor is the sector. Its metal is 19 round wires at the
        # centroids of the pressed wires. The lays are those of the round strand. The
        # central wire lies straight, and the others have the overlength of their lay ratio.
        region = flatten(design.tree).items[1].part.part
        @test region.primitive == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-7
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Round wires that overlap at their places have the geometric mean distance of
        # their disks.
        round = [Circle(a, Placement(centroid(wire)...)) for wire in wires]
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * log(gmd(round[i], round[j]))
        for i in 1:19 for j in (i + 1):19))
        @test gmr(region.primitive, region.material.mu_r) ≈ g rtol = 1e-9

        # The round strand lies in the circle around it. In a smaller circle its wires
        # do not fit round, and a group that packs nothing refuses wires that cross. With
        # a compaction, the group presses the strand about its center.
        insulation = Region(:insulation, Offset(1.0e-3), polymer)
        seven(R;
            kw...) = build(CableDesign, "seven",
            Terminal(:core,
                stranded(copper; shape = Circle(a), n = (1, 6), lay = LayRatio(12),
                    boundary = Circle(R), fill = air, kw...)), insulation)
        @test seven(3a) isa CableDesign
        @test_throws "the wires inside :stranded_fill take no places in its container" seven(2.8a)
        @test_throws "a region inside :stranded_fill must lie within its container" seven(
            2.8a; packing = identity)
        seven(R) = seven(R; packing = PowerDiagram())
        pressed = [placed.shape for placed in seven(2.8a).regions[1:7]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), pressed)
        @test hypot(centroid(pressed[1])...) <= 1e-9
        @test all(hypot(centroid(pressed[k])...) ≈ hypot(centroid(pressed[2])...)
        for k in 3:7)
        # Wires of more area than their container do not fit in it. Wires of the area of
        # their container leave their fill no area, and do not fit either.
        @test_throws DomainError seven(2.5a)
        @test_throws DomainError seven(sqrt(7) * a)
        # A container of 0.1 % more area than the wires presses them.
        tight = [placed.shape for placed in seven(sqrt(7 / 0.999) * a).regions[1:7]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), tight)
    end

    @testset "a circle of 0.99 of the round strand presses wires of $(1000a) mm" for a in
                                                                                     (
        0.5e-3, 1.0e-3, 1.05e-3, 1.2e-3)
        container = Circle(0.99 * 5a)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = container, fill = air, packing = PowerDiagram())))
        wires = [placed.shape for placed in design.regions[1:19]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a strand pressed by a millionth of its radius is the round strand" begin
        a = 1.05e-3
        nineteen(R;
            kw...) = build(CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = Circle(R), fill = air, kw...)))
        round = nineteen(5a)
        pressed = nineteen(5a * (1 - 1e-6); packing = PowerDiagram())
        # The round wires of the outer course cross the smaller circle, and the pressed
        # wires lie within it.
        container = Circle(5a * (1 - 1e-6))
        @test !all(placed -> placed.shape ⊆ container, round.regions[1:19])
        @test all(placed -> placed.shape ⊆ container, pressed.regions[1:19])
        # Each wire lies within a hundred thousandth of its radius of its round place.
        @test all(hypot((centroid(wire.shape) .- centroid(disk.shape))...) <= 1e-5 * a
        for (wire, disk) in zip(pressed.regions[1:19], round.regions[1:19]))
        μ = [flatten(design.tree).items[1].part.part.material.mu_r
             for design in (round, pressed)]
        @test μ[2] ≈ μ[1] rtol = 1e-5
    end

    @testset "a long container presses the wires of a strand" begin
        a = 0.6e-3
        for (n, container) in (((1, 6, 12), Rectangle(20.0e-3, 2.2e-3)),
            ((1, 6, 12),
                LineCableModels.Sector(0, 20.0e-3, deg2rad(15), 0, 0.2e-3, Placement(0, 0))),
            ((1, 6),
                LineCableModels.Sector(0, 8.0e-3, deg2rad(30), 0, 0.3e-3, Placement(0, 0))))
            design = build(CableDesign, "pressed",
                Terminal(:core,
                    stranded(copper; shape = Circle(a), n = n, lay = LayRatio(12),
                        boundary = container, fill = air,
                        packing = PowerDiagram())))
            wires = [placed.shape for placed in design.regions[1:(end - 1)]]
            @test length(wires) == sum(n)
            @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
            @test all(wire -> wire ⊆ container, wires)
            @test all(isempty((Contour(wires[i]) ∩ Contour(wires[j])).outer)
            for i in eachindex(wires) for j in (i + 1):lastindex(wires))
        end
        # A cell of a wire in an L is several regions, and the error gives the tag of
        # the fill.
        L = LineCableModels.DataModel.Polygon([
            (0.0, 0.0), (12.0e-3, 0.0), (12.0e-3, 3.0e-3),
            (3.0e-3, 3.0e-3), (3.0e-3, 12.0e-3), (0.0, 12.0e-3)])
        @test_throws "the wires inside :stranded_fill take no pressed outlines" build(
            CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = L, fill = air, packing = PowerDiagram())))
    end

    # A segment around a round center has a bore. A wire of its strand comes to rest in a
    # corner of its cell, round within a few nanometers.
    @testset "a segment with a bore presses wires of $a m" for a in
                                                               (
        prevfloat(0.75e-3), nextfloat(0.75e-3), 0.8706968222951244e-3)
        container = LineCableModels.Sector(
            5.9e-3, 20.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circle(a), n = (1, 6, 12, 18), lay = LayRatio(12),
                    boundary = container, fill = air, packing = PowerDiagram())))
        wires = [placed.shape for placed in design.regions[1:37]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a long rectangle holds the pressed wires of two radii" begin
        container = Rectangle(30.0e-3, 2.4e-3)
        course(n) = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(n; r = Offset(0)), Region(:wires, Circle(0.6e-3), copper)))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(Region(:core_fill, container, air),
                    Packing(PowerDiagram(),
                        Stack(Region(:centre, Circle(0.8e-3), copper), course(6), course(12))))))
        wires = [placed.shape for placed in design.regions[1:19]]
        @test all(isapprox.(area.(wires), π .* [0.8e-3; fill(0.6e-3, 18)] .^ 2; rtol = 1e-7))
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a quarter ring whose centroid lies in its bore gives a wire no first cell" begin
        a = 0.4e-3
        wires = [Circle(a);
                 [Circle(a, Placement(2a * cos(k * π / 3), 2a * sin(k * π / 3)))
                  for k in 0:5]]
        ring = LineCableModels.Sector(10.0e-3, 12.0e-3, π / 2, 0, 0, Placement(0, 0))
        @test_throws "the centroid of the container lies outside it" LineCableModels.DataModel.compact(
            PowerDiagram(), Contour(ring), wires)
    end

    @testset "a group presses a central wire that is a region of its own" begin
        a = 1.0e-3
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circle(a), copper)))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(Region(:core_fill, Circle(2.9a), air),
                    Packing(PowerDiagram(),
                        Stack(Region(:centre, Circle(a), copper), course)))))
        @test all(placed -> isapprox(area(placed.shape), π * a^2; rtol = 1e-7),
            design.regions[1:7])
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = flatten(design.tree).items[1].part.part
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(Circle(2.9a)) ≈
              copper.rho / (π * a^2 * (1 + 6 / ℓ)) rtol = 1e-7
        # A sector does not contain the central wire where its declaration places it. The
        # group presses it with the course, as it presses a course of one copy, which the
        # builder of a strand declares.
        sector = LineCableModels.Sector(0, 8.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        centre = Region(:centre, Circle(a), copper)
        own,
        copy = map((centre, Repeat(CircularPattern(1; r = Offset(0)), centre))) do first
            design = build(CableDesign, "pressed",
                Terminal(:core,
                    Group(Region(:core_fill, sector, air),
                        Packing(PowerDiagram(), Stack(first, course)))))
            [placed.shape for placed in design.regions[1:7]]
        end
        @test all(isapprox(area(wire), π * a^2; rtol = 1e-7) for wire in own)
        @test all(hypot((centroid(u) .- centroid(v))...) <= 1e-9
        for (u, v) in zip(own, copy))
    end

    @testset "an enclosure refuses contents that cross its container" begin
        wires = Repeat(CircularPattern(3; r = 6.0e-3), Region(:wires, Circle(5.0e-3), copper))
        @test_throws "a region inside :pipe_fill must lie within its container" build(
            CableDesign, "pipe",
            Terminal(:core, Enclosure(Region(:pipe_fill, Circle(10.5e-3), air), wires)))
        # A compaction is the contents of a group, and an enclosure has none.
        @test_throws "a Packing is the contents of a Group" build(CableDesign, "pipe",
            Terminal(:core,
                Enclosure(Region(:pipe_fill, Circle(10.5e-3), air),
                    Packing(PowerDiagram(), wires))))
    end

    @testset "a compaction presses round wires alone" begin
        bars = Repeat(CircularPattern(3; r = 3.0e-3), Region(:bars, Rectangle(2.0e-3, 1.0e-3), copper))
        @test_throws "the compaction inside :core_fill presses round wires" build(
            CableDesign, "bars",
            Terminal(:core,
                Group(Region(:core_fill, Circle(3.2e-3), air), Packing(PowerDiagram(), bars))))
    end

    @testset "the round wires of a strand that cross their container take places in it" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.Sector(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        core = stranded(aluminum; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
            boundary = sector, fill = air)
        design = build(CableDesign, "sector", Terminal(:core, core),
            Region(:insulation, Offset(1.1e-3), polymer))
        wires = [placed.shape
                 for placed in design.regions if placed.source.material === aluminum]
        @test length(wires) == 19
        # Each wire is a circle of its radius within the sector. The centers of any pair
        # of wires lie one diameter apart at least.
        @test all(wire -> wire isa Circle && wire.r == a, wires)
        @test all(wire -> wire ⊆ sector, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >= 2a
        for i in 1:19 for j in (i + 1):19)
        @test area(design.regions[20].shape) ≈ area(sector) - 19π * a^2 rtol = 1e-9
        # The flattened conductor is the sector. Its metal is the 19 wires at their
        # places, with the lays of the round strand.
        region = flatten(design.tree).items[1].part.part
        @test region.primitive == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-9
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * log(gmd(wires[i], wires[j]))
        for i in 1:19 for j in (i + 1):19))
        @test gmr(region.primitive, region.material.mu_r) ≈ g rtol = 1e-9
        # A group that packs nothing refuses the same wires.
        @test_throws "a region inside :stranded_fill must lie within its container" build(
            CableDesign, "sector",
            Terminal(:core,
                stranded(aluminum; shape = Circle(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = sector, fill = air, packing = identity)))
    end

    @testset "wires that lie within their container keep their places in a packing" begin
        strand(;
            kw...) = build(CableDesign, "strand",
            Terminal(:core,
                stranded(copper; shape = Circle(1.5e-3), n = (1, 6, 12, 18),
                    lay = LayRatio(12), boundary = Circle(10.5e-3), fill = air, kw...)),
            Region(:insulation, Offset(1.0e-3), polymer))
        packed, declared = strand(), strand(; packing = identity)
        @test [placed.shape for placed in packed.regions] ==
              [placed.shape for placed in declared.regions]
        @test flatten(packed) == flatten(declared)
        # The tree of the design shows the `Packing` around the wires.
        @test packed.tree.items[1].part.contents isa Packing
        @test packed.tree.items[1].part.contents.part ==
              declared.tree.items[1].part.contents
    end

    @testset "a packing places wires of two radii, and regions beside their courses" begin
        container = Rectangle(6.0e-3, 4.6e-3)
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circle(0.85e-3), copper)))
        design = build(CableDesign, "packed",
            Terminal(:core,
                Group(Region(:core_fill, container, air),
                    Packing(Stack(Region(:centre, Circle(0.95e-3), copper), course)))))
        wires = [placed.shape for placed in design.regions[1:7]]
        @test [wire.r for wire in wires] == [0.95e-3; fill(0.85e-3, 6)]
        @test all(wire -> wire ⊆ container, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >=
                  wires[i].r + wires[j].r
        for i in 1:7 for j in (i + 1):7)
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = flatten(design.tree).items[1].part.part
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(container) ≈
              copper.rho / (π * (0.95e-3^2 + 6 * 0.85e-3^2 / ℓ)) rtol = 1e-9
    end

    @testset "wires that find no places are refused with the radii that fit" begin
        a = 0.8e-3
        segment = LineCableModels.Sector(
            7a + 0.3e-3, 20.0e-3, deg2rad(58.0), 0, a, Placement(0, 0))
        r = sqrt(0.92 * area(segment) / 61π)
        wires = [Circle(r);
                 [Circle(r, Placement(2m * r * cospi(q / 3m), 2m * r * sinpi(q / 3m)))
                  for m in 1:4 for q in 0:(6m - 1)]]
        # Wires of 92 % of the area of the segment do not fit round. Julia 1.12.7 on
        # x86_64 Linux gave wires that lie apart with radii of 0.9309 times theirs, 80 % of
        # that area.
        failure = try
            LineCableModels.DataModel.pack(Contour(segment), wires)
        catch error
            error
        end
        @test failure isa DomainError
        @test 0.9 < failure.val < 0.95
        @test occursin("They lie apart with radii", failure.msg)
        # A region whose centroid lies in its bore has no copies of its outline about it.
        # The refusal of the group gives that reason with the tag of its fill.
        ring = LineCableModels.Sector(10.0e-3, 12.0e-3, π / 2, 0, 0, Placement(0, 0))
        @test_throws "the centroid of the container lies outside it" LineCableModels.DataModel.pack(
            Contour(ring), wires[1:7])
        @test_throws "the wires inside :stranded_fill take no places in its container: the centroid" build(
            CableDesign, "ring",
            Terminal(:core,
                stranded(copper; shape = Circle(0.6e-3), n = (1, 6), lay = LayRatio(12),
                    boundary = ring)))
        # Wires on one first place lie apart at no size, and the method ends.
        twice = Circle(0.4e-3, Placement(0.3e-3, 0))
        @test_throws "They lie apart with radii of 0.0 times theirs" LineCableModels.DataModel.pack(
            Contour(Circle(1.5e-3)), [twice, twice, Circle(0.4e-3, Placement(-0.3e-3, 0))])
    end

    @testset "a strand and its container turned together have the same places, turned" begin
        places(α) =
            let sector = LineCableModels.Sector(
                    0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60),
                    1.02e-3, Placement(0, 0, α))
                design = build(CableDesign, "turned",
                    Terminal(:core,
                        stranded(copper; shape = Circle(1.05e-3), n = (1, 6, 12),
                            lay = LayRatio(12), boundary = sector, fill = air, φ0 = α)))
                [(placed.shape.at.x, placed.shape.at.y) for placed in design.regions[1:19]]
            end
        # Julia 1.12.7 on x86_64 Linux gave differences of 9e-17 m at most.
        for α in (π / 2, 0.7)
            @test all(hypot((x * cos(α) - y * sin(α) - u, x * sin(α) + y * cos(α) - v)...) <
                      1e-12
            for ((x, y), (u, v)) in zip(places(0.0), places(α)))
        end
    end

    @testset "a packing moves round wires alone" begin
        bars = Repeat(CircularPattern(3; r = 3.0e-3), Region(:bars, Rectangle(2.0e-3, 1.0e-3), copper))
        @test_throws "a region inside :core_fill must lie within its container" build(
            CableDesign, "bars",
            Terminal(:core, Group(Region(:core_fill, Circle(3.2e-3), air), Packing(bars))))
        @test build(CableDesign, "bars",
            Terminal(:core, Group(Region(:core_fill, Circle(4.2e-3), air), Packing(bars)))) isa
              CableDesign
        @test_throws "a Packing is the contents of a Group" build(CableDesign, "bare",
            Terminal(:core, Packing(Region(:core, Circle(1.0e-3), copper))))
    end

    @testset "a cable of single regions that are not round is its own flattened form" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.Sector(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        parts = (Terminal(:core, Region(:core, sector, aluminum)),
            Region(:insulation, Offset(1.1e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(0.2e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer))
        design = build(CableDesign, "screened_sector", parts...)
        # The screen is a layer that an offset declares: it stays the resolved part.
        @test flatten(design.tree) ==
              Stack(parts[1], parts[2], design.tree.items[3], parts[4])
        @test flatten(Stack(parts...)) == Stack(parts...)
    end

    @testset "an enclosure and an assembly keep their form around flattened members" begin
        offset = 2 * 28.0e-3 / sqrt(3)
        at = Placement(offset, 0.0)
        members = Tuple(Placement(0.0,
                            0.0,
                            θ) => Stack(
                            Terminal(name, Region(name, Circle(19.5e-3, at), copper)),
                            Region(:insulation, Offset(8.5e-3), polymer))
        for (name, θ) in zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3)))
        design = build(CableDesign, "pipe_type",
            Enclosure(Region(:filler, Circle(62.0e-3), polymer), Assembly(members)),
            Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
            Region(:jacket, Offset(5.0e-3), polymer))
        flat = flatten(design.tree)
        # The enclosure keeps its resolved fill: the container without its three members.
        filler = first(design.tree.items).fill
        @test area(first(flat.items).fill.shape) ≈ π * (62.0e-3^2 - 3 * 28.0e-3^2) rtol = 1e-12
        @test flat == Stack(
            Enclosure(filler,
                Assembly(Tuple(Placement(0.0,
                                   0.0,
                                   θ) => Stack(
                                   Terminal(name, Region(name, Circle(19.5e-3, at), copper)),
                                   Region(:insulation,
                                       Annulus(19.5e-3, 19.5e-3 + 8.5e-3, at), polymer))
                for (name, θ) in zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3))))),
            Terminal(:pipe, Region(:pipe, Annulus(62.0e-3, 62.0e-3 + 3.0e-3), steel)),
            Region(:jacket, Annulus(62.0e-3 + 3.0e-3, 62.0e-3 + 3.0e-3 + 5.0e-3), polymer))
        @test flatten(flat) == flat
        # A rod, an enclosure declared by an offset and a binder around it.
        wire = Stack(Terminal(:core, Region(:core, Circle(0.5e-3), copper)),
            Region(:insulation, Offset(0.25e-3), polymer))
        placements = [Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ))
                      for θ in (0.0, 2π / 3, 4π / 3)]
        rod = build(CableDesign, "rod", Region(:rod, Circle(1.0e-3), polymer),
            Enclosure(Region(:fill, Offset(3.0e-3), air),
                Assembly(Tuple(at => wire for at in placements))),
            Region(:binder, Offset(0.2e-3), polymer))
        core = Stack(Terminal(:core, Region(:core, Circle(0.5e-3), copper)),
            Region(:insulation, Annulus(0.5e-3, 0.5e-3 + 0.25e-3), polymer))
        @test flatten(rod.tree) == Stack(Region(:rod, Circle(1.0e-3), polymer),
            Enclosure(rod.tree.items[2].fill,
                Assembly(Tuple(at => core for at in placements))),
            Region(:binder, Annulus(1.0e-3 + 3.0e-3, 1.0e-3 + 3.0e-3 + 0.2e-3), polymer))
    end

    @testset "a terminal around an assembly begins at the circle that contains its members" begin
        core = Stack(Terminal(:core, Region(:core, Circle(10.0e-3), copper)),
            Region(:insulation, Offset(2.0e-3), polymer))
        design = build(CableDesign, "tight",
            Assembly((Placement(0.0, 0.0) => core,)),
            Terminal(:screen,
                Group(Region(:screen_fill, Offset(2.0e-3), air),
                    Repeat(CircularPattern(30; r = Offset(0)),
                        Region(:screen_wires, Circle(1.0e-3), copper)))),
            Region(:jacket, Offset(2.0e-3), polymer))
        assembly, screen, jacket = flatten(design.tree).items
        @test only(assembly.members).second == Stack(
            Terminal(:core, Region(:core, Circle(10.0e-3), copper)),
            Region(:insulation, Annulus(10.0e-3, 10.0e-3 + 2.0e-3), polymer))
        @test [r_in(screen.part.primitive), r_ex(screen.part.primitive)] ≈
              [12.0e-3, 14.0e-3] rtol = 1e-12
        @test r_in(jacket.primitive) ≈ r_ex(screen.part.primitive) rtol = 1e-12
    end

    @testset "a repeat keeps its placements around its flattened part" begin
        core = Stack(Terminal(:core, Region(:core, Circle(1.0e-3), copper)),
            Region(:core_insulation, Offset(0.5e-3), polymer))
        design = build(CableDesign, "three_cores",
            Enclosure(Region(:pipe_fill, Circle(6.5e-3), polymer),
                Repeat(CircularPattern(3; r = 3.5e-3), core)))
        enclosure = only(flatten(design.tree).items)
        @test enclosure.fill.source == Region(:pipe_fill, Circle(6.5e-3), polymer)
        @test area(enclosure.fill.shape) ≈ π * (6.5e-3^2 - 3 * 1.5e-3^2) rtol = 1e-12
        @test enclosure.contents.pattern == only(design.tree.items).contents.pattern
        @test enclosure.contents.part == Stack(
            Terminal(:core, Region(:core, Circle(1.0e-3), copper)),
            Region(:core_insulation, Annulus(1.0e-3, 1.0e-3 + 0.5e-3), polymer))
        @test flatten(flatten(design.tree)) == flatten(design.tree)
    end

    # Each flattened reference is its own flattened form.
    @testset "a flattened reference flattens to itself" begin
        cases = [REFERENCES;
                 [case => include(joinpath(
                      @__DIR__, "..", "references", case, "problem.jl"))
                  for case in ("cable_30kv_630mm2_trefoil",
                     "cable_30kv_na2xs2y_630mm2_trefoil", "cable_132kv_630mm2_flathor",
                     "cable_18kv_1000mm2_trefoil", "cable_380kv_2000mm2_flatver",
                     "cable_220kv_milliken_1x2500_252_trefoil",
                     "cable_640kv_2000mm2_bipole")]]
        for (case, problem) in cases, design in unique(problem.system.designs)

            flat = flatten(design.tree)
            @test flatten(flat) == flat
        end
    end

    # A flattened single core is a cable, and it flattens to itself.
    @testset "a flattened single core builds" begin
        cases = [REFERENCES;
                 [case => include(joinpath(
                      @__DIR__, "..", "references", case, "problem.jl"))
                  for case in ("cable_30kv_630mm2_trefoil",
                     "cable_30kv_na2xs2y_630mm2_trefoil", "cable_132kv_630mm2_flathor",
                     "cable_18kv_1000mm2_trefoil", "cable_380kv_2000mm2_flatver",
                     "cable_220kv_milliken_1x2500_252_trefoil",
                     "cable_640kv_2000mm2_bipole")]]
        for (case, problem) in cases, design in unique(problem.system.designs)

            flat = flatten(design.tree)
            any(item -> item isa Enclosure, flat.items) && continue
            cable = build(CableDesign, design.id, flat.items...)
            @test flatten(cable.tree) == flat
            @test [row.name for row in cable.terminals] ==
                  [row.name for row in design.terminals]
        end
    end

    # A flattened tree keeps two kinds of resolved part. One is a layer that an offset
    # declares around an outline other than a circle, with a lay or without. The other is
    # the fill of an enclosure. The wires of a terminal flatten to one region with the lay of
    # their turns, a circle or the cross-section of their container.
    @testset "wires in parallel have the lumped quantities of one conductor" begin
        a, d = 1.0e-3, 5.0e-3
        wires = [Circle(a, Placement(-d / 2, 0.0)), Circle(a, Placement(d / 2, 0.0))]
        g = LineCableModels.DataModel.gmr(first(wires), copper.mu_r)
        tube = Circle(d / 2 + a)
        lumped = LineCableModels.DataModel.equivalent_rlcg(
            tube, wires, [copper, copper], [1.0, 1.0], [g, g], [0.0, 2.0])
        # Equal wires share the current. Their resistance is half that of one wire. Their
        # radius is the geometric mean of the radius of one wire and of their distance.
        @test lumped.R ≈ copper.rho / (2π * a^2) rtol = 1e-14
        @test lumped.g ≈ sqrt(g * d) rtol = 1e-13
        @test lumped.alpha ≈ copper.alpha rtol = 1e-14
        @test lumped.N ≈ 1.0 rtol = 1e-14
        # A wire of twice the length takes a third of the current.
        longer = LineCableModels.DataModel.equivalent_rlcg(
            tube, wires, [copper, copper], [1.0, 2.0], [g, g], [0.0, 3.0])
        @test longer.R ≈ copper.rho / (1.5π * a^2) rtol = 1e-14
        @test longer.N ≈ 1.0 rtol = 1e-14
        # The material gives the tube that resistance and that radius.
        medium = LineCableModels.DataModel.equivalent_material(
            tube, lumped.R, lumped.g, copper.T0, lumped.alpha)
        @test medium.rho ≈ lumped.R * area(tube) rtol = 1e-14
        @test LineCableModels.DataModel.gmr(tube, medium.mu_r) ≈ lumped.g rtol = 1e-12
        @test medium.alpha == lumped.alpha
        @test Region(:tube, tube, lumped.R, lumped.g, copper.T0, lumped.alpha).material ==
              medium
    end

    @testset "one cable declared in several ways has one blueprint" begin
        wires = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = 2.0e-3), Region(:wire, Circle(1.0e-3), copper)))
        strands = Stack(Region(:centre, Circle(1.0e-3), copper), wires)
        fill = Region(:core_fill, Circle(3.5e-3), air)
        declared = [
            build(CableDesign, "cable", Terminal(:core, Group(fill, strands)),
                Region(:insulation, Offset(4.0e-3), polymer)),
            build(CableDesign, "cable",
                Terminal(:core,
                    Stack(Group(fill, strands),
                        Region(:insulation, Annulus(3.5e-3, 3.5e-3 + 4.0e-3), polymer)))),
            build(CableDesign, "cable", Terminal(:core, Group(fill, Packing(strands))),
                Region(:insulation, Offset(4.0e-3), polymer))]
        blueprints = flatten.(declared)
        @test first(blueprints) isa LineCableModels.CableBlueprint
        @test all(==(first(blueprints)), blueprints)
        @test allequal(hash.(blueprints))
        # The tube of the core, its turns in the permeability of its interval, and one layer.
        @test first(blueprints).r_ex == [3.5e-3]
        @test only(first(blueprints).mu_r_ins) > 1
        @test first(blueprints).dielectric_ranges == [1:1]
    end

    @testset "laid cores are longer than the cable by the overlength of their helix" begin
        insulated = Stack(Terminal(:core, Region(:wire, Circle(1.0e-3), copper)),
            Region(:wire_insulation, Offset(0.5e-3), polymer))
        cores = Repeat(CircularPattern(3; r = 6.0e-3), insulated)
        fill = Region(:cores_fill, Circle(7.5e-3), air)
        straight = flatten(build(CableDesign, "cores", Enclosure(fill, cores)))
        for helix in (Helix(LayRatio(12)), Helix(Pitch(0.2); dir = -1))
            laid = flatten(build(CableDesign, "cores", Enclosure(fill, Lay(helix, cores))))
            ℓ = overlength(helix, 6.0e-3)
            @test ℓ > 1
            @test [medium.rho for medium in laid.material] ≈
                  ℓ .* [medium.rho for medium in straight.material] rtol = 1e-14
            # The helix lies about the axis of the cable and does not turn the current of
            # the cores. Every other value of the blueprint is that of the straight cores.
            @test [medium.mu_r for medium in laid.material] ==
                  [medium.mu_r for medium in straight.material]
            @test all(getfield(laid, field) == getfield(straight, field)
            for field in fieldnames(typeof(laid)) if field != :material)
        end
    end

    @testset "a flattened design builds again and flattens to itself" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.Sector(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        screen = Region(:screen, Offset(0.2e-3), copper)
        at = Placement(2 * 28.0e-3 / sqrt(3), 0.0)
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circle(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circle(0.85e-3), copper)))
        sectors = [build(CableDesign, "screened_sector",
                       Terminal(:core, Region(:core, sector, aluminum)),
                       Region(:insulation, Offset(1.1e-3), polymer), Terminal(:screen, part),
                       Region(:jacket, Offset(2.0e-3), polymer))
                   for part in (screen, Lay(Helix(LayRatio(10)), screen))]
        # The laid screen stays the resolved part, inside its lay.
        @test flatten(last(sectors).tree).items[3] == last(sectors).tree.items[3]
        for design in (sectors...,
            build(CableDesign, "pipe_type",
                Enclosure(Region(:filler, Circle(62.0e-3), polymer),
                    Assembly(Tuple(Placement(0.0,
                                       0.0,
                                       θ) => Stack(
                                       Terminal(name,
                                           Region(name, Circle(19.5e-3, at), copper)),
                                       Region(:insulation, Offset(8.5e-3), polymer))
                    for (name, θ) in zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3))))),
                Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
                Region(:jacket, Offset(5.0e-3), polymer)),
            build(CableDesign, "stranded",
                Terminal(:core,
                    Group(Region(:core_fill, Circle(7.5e-3), air),
                        Stack(Region(:core_centre, Circle(1.5e-3), copper), courses...))),
                Region(:insulation, Offset(3.0e-3), polymer)),
            build(CableDesign, "packed",
                Terminal(:core,
                    Group(Region(:core_fill, Rectangle(6.0e-3, 4.6e-3), air),
                        Packing(Stack(Region(:centre, Circle(0.95e-3), copper), course))))))
            flat = flatten(design.tree)
            @test flatten(build(CableDesign, design.id, flat).tree) == flat
        end
    end
end
