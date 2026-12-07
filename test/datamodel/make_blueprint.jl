using LineCableModels.DataModel: gmr, EmptyBoundary
using LineCableModels.BaseGeometry: Contour, gmd
using LineCableModels.Commons: tolerance

@testset "DataModel make_blueprint" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    polymer = Material(:insulator, 1.0e14, 2.3)
    air = material(kind = :insulator, rho = Inf)

    @testset "a region stands for a conductor of a resistance and a geometric mean radius" begin
        for S in (Circular(3.0e-3), Tubular(1.0e-3, 3.0e-3), Rectangular(10.0e-3, 5.0e-3))
            medium = Region(:tube, S, 2.5e-4, 1.1e-3, 20.0, 0.004).material
            @test medium.rho / area(S) ≈ 2.5e-4 rtol = 1e-12
            @test gmr(S, medium.mu_r) ≈ 1.1e-3 rtol = 1e-12
            @test (medium.T0, medium.alpha) == (20.0, 0.004)
        end
    end

    @testset "a terminal over one circle or annulus is its own equivalent" begin
        design = build(CableDesign, "thin_tube",
            Region(:bore, Circular(0.03 * (1 - 1e-8)), polymer),
            Terminal(:core, Region(:tube, Tubular(0.03 * (1 - 1e-8), 0.03), steel)),
            Region(:jacket, Offset(1e-3), polymer))
        blueprint = make_blueprint(design)
        # The region of the conductor has the name of its terminal and its own material.
        core = blueprint.regions[2]
        @test core.source == Region(:core, Tubular(0.03 * (1 - 1e-8), 0.03), steel)
        @test core.shape == Tubular(0.03 * (1 - 1e-8), 0.03)
        @test (blueprint.r_in, blueprint.r_ex) == ([0.03 * (1 - 1e-8)], [0.03])
        @test only(blueprint.material) == steel
        wire = build(CableDesign, "wire",
            Terminal(:core, Region(:wire, Circular(2e-3, Placement(5e-3, 0)), copper)))
        @test only(make_blueprint(wire).regions).shape == Circular(2e-3, Placement(5e-3, 0))
    end

    @testset "a round outline is the cross-section, from where the part inside it ends" begin
        tube = make_blueprint(Circular(5e-3), Circular(2e-3))
        @test [r_in(tube), r_ex(tube)] == [2e-3, 5e-3]
        @test make_blueprint(Circular(5e-3), EmptyBoundary()) === Circular(5e-3)
        # The tube lies about the center of its outline.
        at = Placement(20e-3, -5e-3)
        moved = make_blueprint(Circular(5e-3, at), Circular(2e-3, at))
        @test [r_in(moved), r_ex(moved)] == [2e-3, 5e-3]
        @test moved.at == at
    end

    @testset "any other outline is the cross-section itself" begin
        bar = Rectangular(10e-3, 5e-3)
        @test make_blueprint(bar, EmptyBoundary()) === bar
    end

    # A tape and a foil in contact around the insulation of a sector core are one terminal
    # of two regions. Their outline is no circle, and `make_blueprint` refuses to merge them.
    @testset "metal of several regions merges around a round part alone" begin
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        layers(parts...) = build(CableDesign, "taped_sector",
            Terminal(:core, Region(:core, sector, copper)),
            Region(:insulation, Offset(1.1e-3), polymer),
            Terminal(:screen, parts...), Region(:jacket, Offset(2.0e-3), polymer))
        tape = Region(:tape, Offset(0.2e-3), copper)
        @test_throws "merges the conductive regions of a terminal around a part into an annulus" make_blueprint(
            layers(Stack(tape, Region(:foil, Offset(0.1e-3), copper))))
        # One region of the two thicknesses is the conductor, and the design has a blueprint.
        screen = make_blueprint(layers(Region(:tape, Offset(0.3e-3), copper)))
        @test length(screen.r_in) == 2
    end

    @testset "a terminal over one region that is not round keeps its cross-section" begin
        bar = Region(:bar, Rectangular(10e-3, 5e-3), copper)
        screen = Region(:screen_tube, Offset(0.2e-3), copper)
        design = build(CableDesign, "bar", Terminal(:core, bar),
            Region(:insulation, Offset(1e-3), polymer), Terminal(:screen, screen))
        blueprint = make_blueprint(design)
        core, insulation, tube = blueprint.regions
        @test core.source == Region(:core, Rectangular(10e-3, 5e-3), copper)
        # A layer around the bar has the cross-section that the design resolved. Its region
        # declares its outline, and the blueprint contains no offset.
        @test [placed.shape for placed in blueprint.regions] ==
              [placed.shape for placed in design.regions]
        @test [placed.source.tag for placed in blueprint.regions] ==
              [:core, :insulation, :screen]
        @test insulation.source.primitive == boundary(insulation.shape)
        @test tube.source.primitive == boundary(tube.shape)
        @test tube.source.material === copper
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, and the fill is no layer.
    @testset "a conductor in a fill that is not round is the outline of the fill" begin
        square = Rectangular(20.0e-3, 20.0e-3)
        design = build(CableDesign, "square",
            Terminal(:core,
                Group(Region(:fill, square, polymer), Region(:wire, Circular(5.0e-3), copper))),
            Region(:insulation, Offset(2.0e-3), polymer))
        core, insulation = make_blueprint(design).regions
        @test core.source.tag == :core
        @test core.shape == square
        # The square has the resistance and the geometric mean radius of the wire.
        medium = core.source.material
        @test medium.rho / area(square) ≈ copper.rho / (π * 5.0e-3^2) rtol = 1e-12
        @test gmr(square, medium.mu_r) ≈ gmr(Circular(5.0e-3), 1.0) rtol = 1e-12
        @test medium.alpha ≈ copper.alpha
        @test insulation.source.tag == :insulation
        @test insulation.shape == last(design.regions).shape
    end

    @testset "a conductor with a tube around it merges into the outline of the tube" begin
        bar = Region(:bar, Rectangular(10e-3, 5e-3), copper)
        design = build(CableDesign, "plated",
            Terminal(:core, Stack(bar, Region(:plating, Offset(0.5e-3), steel))),
            Region(:insulation, Offset(1e-3), polymer))
        # The plating is magnetic and the bar is not, and `make_blueprint` warns of the merge.
        blueprint = @test_logs (
            :warn, r"merges metals of different relative permeability") make_blueprint(design)
        core, insulation = blueprint.regions
        metal = design.regions[1:2]
        outline = core.shape
        @test area(outline) ≈ sum(placed -> area(placed.shape), metal) rtol = 1e-12
        @test area(outline) / core.source.material.rho ≈
              sum(placed -> area(placed.shape) / placed.source.material.rho, metal) rtol = 1e-12
        @test insulation.shape == last(design.regions).shape
        # The one material of the conductor has one reference temperature.
        warm = Material(:conductor, 1.7241e-8, 1, 1, 25, 0.00393)
        @test_throws "the materials of the terminal :core must share one reference temperature" make_blueprint(
            build(CableDesign, "warm",
            Terminal(:core, Stack(bar, Region(:plating, Offset(0.5e-3), warm)))))
        # The cable that declares the one region of the conductor has the same blueprint.
        cable = build(CableDesign, "plated", Terminal(:core, core.source),
            Region(:insulation, Offset(1e-3), polymer))
        @test make_blueprint(cable) == blueprint
    end

    @testset "the strands of a terminal associate in parallel" begin
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circular(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        design = build(CableDesign, "stranded",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.5e-3), air),
                    Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        region = first(make_blueprint(design).regions).source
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
        center = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a), fill = air, tag = :center)
        arcs = [Lay(Helix(LayRatio(14)),
                    Repeat(CircularPattern(n; r, start_angle = -φ, span = 2φ),
                        Region(:segment_wires, Circular(a), copper)))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(Region(:segment_fill, wedge, air), Stack(arcs...))
        design = build(CableDesign, "milliken",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.9e-3), paper),
                    Stack(center, Repeat(CircularPattern(6; r = 0), segment)))),
            Region(:insulation, Offset(10.0e-3), polymer))
        @test [(row.name, length(row.regions)) for row in design.terminals] == [(:core, 37)]
        blueprint = make_blueprint(design)
        region = first(blueprint.regions).source
        @test region.primitive == Circular(7.9e-3)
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
        # The turns enter the permeability of the interval of the core, whose one layer has
        # the relative permeability 1.
        r_e, r_d = 7.9e-3, 7.9e-3 + 10.0e-3
        u = log(r_d / r_e)
        @test only(blueprint.mu_r_ins) ≈ 1 + 4π^2 * N^2 * r_d * r_e * sinh(u) / u rtol = 1e-12
        # The core computes as the solid conductor of that resistance, that geometric mean
        # radius and those turns does.
        solid = build(CableDesign, "solid",
            Terminal(:core,
                Lay(Helix(LayRatio(1 / (2 * 7.9e-3 * N))),
                    Region(:core, Circular(7.9e-3), R, exp(log_g), 20, copper.alpha))),
            Region(:insulation, Offset(10.0e-3), polymer))
        results = map((design, solid)) do cable
            system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
                connections = [[:core => 1]], id = cable.id, line_length = 1.0)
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
        member = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a))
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
                    Group(Region(:rope_fill, Circular(9a), air), Stack(member, course))),
                Region(:insulation, Offset(4.0e-3), polymer))
            @test [(row.name, length(row.regions)) for row in design.terminals] ==
                  [(:core, 49)]
            blueprint = make_blueprint(design)
            region = first(blueprint.regions).source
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
            r_e, r_d = 9a, 9a + 4.0e-3
            u = log(r_d / r_e)
            @test only(blueprint.mu_r_ins) ≈ 1 + 4π^2 * N^2 * r_d * r_e * sinh(u) / u rtol = 1e-12
        end
    end

    # The segments of a Milliken core follow one lay about its axis. A segment follows the
    # helix at the radius of the centroid of its wedge, and so does each of its wires.
    @testset "the segments of a core laid up take the lay at the centroid of their outline" begin
        a = 1.0e-3
        arcs = [Repeat(CircularPattern(n; r, start_angle = -φ, span = 2φ),
                    Region(:segment_wires, Circular(a), copper))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(Region(:segment_fill, wedge, air), Stack(arcs...))
        design = build(CableDesign, "segments",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.9e-3), air),
                    Stack(Region(:center, Circular(3.0e-3), copper),
                        Lay(Helix(LayRatio(14)),
                            Repeat(CircularPattern(6; r = 0), segment))))),
            Region(:insulation, Offset(10.0e-3), polymer))
        blueprint = make_blueprint(design)
        region = first(blueprint.regions).source
        # The center is one wire of 3 mm, straight on the axis. Each of the 30 wires of the
        # segments is longer by the overlength of the lay.
        G = [9; fill(inv(hypot(1, π / 14)), 30)]
        @test region.material.rho / area(region.primitive) ≈
              copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
        N = sum(G[2:end]) / sum(G) * inv(2 * hypot(centroid(wedge)...) * 14)
        r_e, r_d = 7.9e-3, 7.9e-3 + 10.0e-3
        u = log(r_d / r_e)
        @test only(blueprint.mu_r_ins) ≈ 1 + 4π^2 * N^2 * r_d * r_e * sinh(u) / u rtol = 1e-12
    end

    @testset "a terminal resolves to its conductor, with its layers beside it" begin
        # A layer declared inside the terminal is the layer declared after it. The design
        # has one resolved form, in which the terminal contains its metal alone.
        bar = Region(:bar, Rectangular(10e-3, 5e-3), copper)
        layer = Region(:insulation, Offset(1e-3), polymer)
        alone = build(CableDesign, "cable", Terminal(:core, bar), layer)
        inside = build(CableDesign, "cable", Terminal(:core, Stack(bar, layer)))
        @test [(row.name, row.regions) for row in inside.terminals] == [(:core, [1])]
        @test [nameof(typeof(item)) for item in alone.tree.parts] == [:Terminal, :CablePart]
        @test alone.tree.parts[1].part === alone.regions[1]
        # A stack inside a stack gives its parts in their order, and a terminal inside a
        # terminal gives its parts to the terminal around it.
        for parts in ((Terminal(:core, Stack(bar)), layer),
            (Stack(Terminal(:core, bar)), Stack(layer)),
            (Terminal(:core, Stack(Terminal(:bar, bar), layer)),),
            (Terminal(:core, Terminal(:bar, bar)), layer))
            @test build(CableDesign, "cable", parts...).tree == alone.tree
        end
        @test inside.tree == alone.tree
        # One region with all the metal of its terminal is the region of its conductor,
        # under the name of the terminal.
        @test first(make_blueprint(alone).regions).source ==
              Region(:core, bar.primitive, copper)
        @test make_blueprint(inside) == make_blueprint(alone)
        # A group of one wire that fills its container is that wire in the blueprint. A wire
        # inside a wider container is the circle of the container, with the resistance of
        # the wire.
        wire = Region(:wire, Circular(5e-3), copper)
        filling = build(CableDesign, "filling",
            Terminal(:core, Group(Region(:fill, Circular(5e-3), polymer), wire)))
        @test only(make_blueprint(filling).regions).source ==
              Region(:core, Circular(5e-3), copper)
        grouped = build(CableDesign, "grouped",
            Terminal(:core, Group(Region(:fill, Circular(6e-3), polymer), wire)))
        conductor = only(make_blueprint(grouped).regions).source
        @test conductor.primitive == Circular(6e-3)
        @test conductor.material.rho / 6e-3^2 ≈ copper.rho / 5e-3^2 rtol = 1e-12
        # One region that fills a container other than a circle is that region in the
        # blueprint too.
        for shape in
            (LineCableModels.SectorShaped(0, 10e-3, 2π / 3, 1e-3, 1.5e-3, Placement(0, 0)),
            Rectangular(10e-3, 5e-3), LineCableModels.Elliptic(6e-3, 4e-3))
            core = Region(:core, shape, copper)
            filled = build(CableDesign, "filled",
                Terminal(:core, Group(Region(:fill, shape, polymer), core)))
            @test only(make_blueprint(filled).regions).source == core
        end
        single = build(CableDesign, "single",
            Terminal(:core,
                stranded(copper; shape = Circular(5e-3), n = (1,), lay = LayRatio(12),
                    boundary = Circular(5e-3))))
        @test only(make_blueprint(single).regions).source ==
              Region(:core, Circular(5e-3), copper)
        # A tube around a filler, with the filler and the insulation inside the terminal.
        duct = Region(:duct, Circular(5e-3), polymer)
        tube = Region(:tube, Offset(5e-3), copper)
        outside = build(CableDesign, "cable", duct, Terminal(:core, tube), layer)
        for block in (Stack(duct, tube, layer), Stack(Stack(duct, tube), layer))
            @test build(CableDesign, "cable", Terminal(:core, block)).tree == outside.tree
        end
        hollow = make_blueprint(outside)
        @test [placed.source.tag for placed in hollow.regions] ==
              [:duct, :core, :insulation]
        @test (hollow.r_in, hollow.r_ex) == ([5e-3], [10e-3])
        # A conductor that one region and its lay declare has the turns of its helix, with
        # its layer inside its terminal or after it.
        reduced = Lay(Helix(Pitch(0.2)), Region(:core, Circular(5e-3), copper))
        inside = build(CableDesign, "cable", Terminal(:core, Stack(reduced, layer)))
        outside = build(CableDesign, "cable", Terminal(:core, reduced), layer)
        @test inside.tree == outside.tree
        @test make_blueprint(inside) == make_blueprint(outside)
        u = log(6e-3 / 5e-3)
        @test only(make_blueprint(inside).mu_r_ins) ≈
              1 + 4π^2 * 0.2^-2 * 6e-3 * 5e-3 * sinh(u) / u rtol = 1e-12
        # A screen that an offset declares around the insulation of the bar keeps its
        # resolved part, with its jacket inside the terminal or after it.
        screen = Region(:screen, Offset(0.2e-3), copper)
        jacket = Region(:jacket, Offset(2e-3), polymer)
        inside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, Stack(screen, jacket)))
        outside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, screen), jacket)
        @test inside.tree == outside.tree
        @test make_blueprint(inside) == make_blueprint(outside)
        @test make_blueprint(inside).regions[3].shape == inside.regions[3].shape
        # The conductive parts of a terminal that follow one another are one conductor.
        sheath = Region(:sheath, Offset(1e-3), copper)
        joined = build(CableDesign, "cable", Terminal(:core, Stack(bar, sheath, layer)))
        @test [nameof(typeof(item)) for item in joined.tree.parts] ==
              [:Terminal, :CablePart]
        @test first(joined.tree.parts).part isa Stack
        # Conductors with a dielectric between them resolve to a terminal of the name on
        # each side of it. The coaxial reduction takes them as terminals of their own.
        apart = build(CableDesign, "cable", Terminal(:core, Stack(bar, layer, sheath)))
        @test apart.tree ==
              build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:core, sheath)).tree
        @test only(apart.terminals).regions == [1, 3]
        @test_throws "the terminal :core is declared in two parts of its stack" make_blueprint(apart)
    end

    @testset "a stack declares the conductor of a terminal in one part" begin
        tape = Region(:sheath_tape, Tubular(2e-3, 2.2e-3), copper)
        wires = Region(:sheath_tube, Offset(1e-3), copper)
        core = Region(:bore, Circular(2e-3), polymer)
        twice = build(CableDesign, "twice", core, Terminal(:sheath, tape),
            Terminal(:sheath, wires))
        @test_throws ArgumentError make_blueprint(twice)
        once = build(CableDesign, "once", core, Terminal(:sheath, Stack(tape, wires)))
        bore, sheath = make_blueprint(once).regions
        @test sheath.source.tag == :sheath
        @test [r_in(sheath.shape), r_ex(sheath.shape)] ≈ [2e-3, 3.2e-3]
    end

    # Metal of two terminals in contact is one node of the circuit. Wires of radius 1 mm
    # lie at 2 mm from the center, in a container of 3 mm or of 3.5 mm. The conductor is the
    # circle of its container, and a screen on the container is in contact with it.
    @testset "two terminals of a stack lie apart" begin
        contact = "the terminals :core and :screen are in contact with no dielectric between them"
        screen = Terminal(:screen, Region(:screen, Offset(1.0e-3), copper))
        wire = Terminal(:core, Region(:core, Circular(10.0e-3), copper))
        @test_throws contact make_blueprint(build(CableDesign, "tubes", wire, screen))
        @test_throws contact make_blueprint(build(CableDesign, "no_thickness", wire,
            Region(:film, Offset(0.0), polymer), screen))
        film = make_blueprint(build(CableDesign, "film", wire,
            Region(:film, Offset(1.0e-6), polymer), screen))
        @test [placed.source.tag for placed in film.regions] == [:core, :film, :screen]
        @test length(film.r_in) == 2
        strands = Stack(Region(:center, Circular(1.0e-3), copper),
            Repeat(CircularPattern(6; r = 2.0e-3), Region(:wire, Circular(1.0e-3), copper)))
        @test_throws contact make_blueprint(build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circular(3.0e-3), air), strands)), screen))
        @test_throws contact make_blueprint(build(CableDesign, "short",
            Terminal(:core, Group(Region(:core_fill, Circular(3.5e-3), air), strands)), screen))
        sector = Terminal(:core,
            Region(:core,
                LineCableModels.SectorShaped(
                    0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)),
                copper))
        @test_throws contact make_blueprint(build(CableDesign, "sector", sector, screen))
        @test length(make_blueprint(build(CableDesign, "insulated_sector", sector,
            Region(:insulation, Offset(1.0e-3), polymer), screen)).regions) == 3
    end

    @testset "a stack is empty when each of its parts has no width" begin
        film = Region(:film, Offset(0.0), polymer)
        @test isempty(Stack(film, Region(:tape, Tubular(2.0e-3, 2.0e-3), polymer)))
        @test !isempty(Stack(film, Region(:tape, Offset(1.0e-6), polymer)))
    end

    @testset "a terminal is empty when its part has no width" begin
        @test isempty(Terminal(:screen, Region(:screen, Offset(0.0), copper)))
        design = build(CableDesign, "wire",
            Terminal(:core, Region(:core, Circular(1.0e-3), copper)))
        @test !isempty(only(design.tree.parts))
    end

    # A packing holds round wires, and a circle has a width.
    @testset "a packing of round wires is never empty" begin
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circular(0.85e-3), copper)))
        design = build(CableDesign, "packed",
            Terminal(:core,
                Group(Region(:core_fill, Rectangular(6.0e-3, 4.6e-3), air),
                    Packing(Stack(Region(:centre, Circular(0.95e-3), copper), course)))))
        @test !isempty(only(design.tree.parts).part.contents)
    end

    @testset "the blueprint of a stack has the tubes of its terminals and their layers" begin
        helix = Helix(LayRatio(12))
        courses = [Lay(helix,
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circular(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        strands = Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...)
        design = build(CableDesign, "loose",
            Terminal(:core, Group(Region(:core_fill, Circular(8.0e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer),
            Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer))
        blueprint = make_blueprint(design)
        core, insulation, sheath, jacket = blueprint.regions
        @test [placed.source.tag for placed in blueprint.regions] ==
              [:core, :insulation, :sheath, :jacket]
        # The wires end 0.5 mm inside the container of their fill. The conductor is the
        # circle of the container, and the insulation is its annulus.
        tube = core.shape
        @test tube == Circular(8.0e-3)
        @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [8.0e-3, 11.0e-3]
        # The turns of the current of the core enter the permeability of its interval. The
        # layers of the interval have the materials of their declarations.
        radii = [3.0e-3, 6.0e-3]
        G = [1; fill(inv(overlength(helix, radii[1])), 6);
             fill(inv(overlength(helix, radii[2])), 12)]
        turns = [0; fill(inv(helix.dir * pitch(helix, radii[1])), 6);
                 fill(inv(helix.dir * pitch(helix, radii[2])), 12)]
        N = sum(G .* turns) / sum(G)
        r_e, r_d = 8.0e-3, 11.0e-3
        u = log(r_d / r_e)
        @test blueprint.mu_r_ins[1] ≈ 1 + 4π^2 * N^2 * r_d * r_e * sinh(u) / u rtol = 1e-12
        @test insulation.source.material === polymer
        # A tube of one annulus has no turns.
        @test blueprint.mu_r_ins[2] == 1
        @test sheath.source.material === copper
        @test jacket.source.material === polymer

        reached = build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circular(7.5e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer))
        # Wires that reach the container of their group give the same two parts.
        core, insulation = make_blueprint(reached).regions
        @test core.shape == Circular(7.5e-3)

        nested = build(CableDesign, "nested",
            Stack(Terminal(:core, Region(:wire, Circular(2e-3), copper)),
                Region(:insulation, Offset(1e-3), polymer)),
            Region(:jacket, Offset(1e-3), polymer))
        @test length(make_blueprint(nested).regions) == 3
    end

    @testset "a tape and its fill are one layer of the composite material" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        design = build(CableDesign, "open_tape",
            Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            tape(polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound),
            Region(:insulation, Offset(1.0e-3), polymer))
        blueprint = make_blueprint(design)
        core, layer, insulation = blueprint.regions
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        medium = layer.source.material
        @test layer.source.tag == :tape_fill
        @test medium isa Material{Float64, :insulator}
        @test [r_in(layer.shape), r_ex(layer.shape)] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / medium.rho ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test medium.eps_r ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test medium.eps_r * medium.tan_delta ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        @test insulation.source.material === polymer
        # The composite is the material of the first layer of the interval of the core.
        @test first(blueprint.dielectric_material) == medium
    end

    @testset "the group of a terminal gives its conductor the outline of its container" begin
        # A core in a fill is the circle of the fill, with the resistance of the core.
        filled = build(CableDesign, "filled",
            Terminal(:core,
                Group(Region(:core_fill, Circular(16.0e-3), polymer),
                    Region(:core, Circular(10.0e-3), copper))),
            Region(:insulation, Offset(4.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), copper)))
        core, insulation, screen = make_blueprint(filled).regions
        @test core.source.tag == :core
        @test core.shape == Circular(16.0e-3)
        @test core.source.material.rho / 16.0e-3^2 ≈ copper.rho / 10.0e-3^2 rtol = 1e-12
        @test screen.shape == Tubular(20.0e-3, 21.0e-3)
        # A fill around a rod and the wires of a terminal gives a tube from the axis.
        courses = [Lay(Helix(LayRatio(12)),
                       Repeat(CircularPattern(n; r = 3.0e-3k),
                           Region(Symbol(:wires_, k), Circular(1.5e-3), copper)))
                   for (k, n) in enumerate((6, 12))]
        rod = build(CableDesign, "rod",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.5e-3), air),
                    Stack(Region(:rod, Circular(1.5e-3), polymer), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        tube, insulation = make_blueprint(rod).regions
        region = tube.source
        @test region.tag == :core
        @test [r_in(region.primitive), r_ex(region.primitive)] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.rho * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test region.material.rho / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    @testset "foreach visits the regions of a resolved part from the inside out" begin
        design = build(CableDesign, "armoured",
            Terminal(:core, Region(:core, Circular(24.5e-3), copper)),
            Terminal(:armour,
                Group(Region(:armour_fill, Offset(4.0e-3), air),
                    Repeat(CircularPattern(40; r = 26.5e-3),
                        Region(:armour_wires, Circular(2.0e-3), steel)))))
        tags, areas = Symbol[], Float64[]
        foreach(design.tree) do placed
            push!(tags, placed.source.tag)
            push!(areas, area(placed.shape))
        end
        @test tags == [placed.source.tag for placed in design.regions]
        @test sum(areas) ≈ area(design.outer)
    end

    # The pipe-type cable places its cores as a tuple of components. The laid cores are a
    # lay of a repeat, and the duct bank is a repeat of ducts inside its enclosure. The
    # packed strand lies in no enclosure.
    @testset "foreach visits the regions of a design in the order of its regions" begin
        pipe = first(Dict(REFERENCES)["three_cores_steel_pipe"].system.designs)
        laid = build(CableDesign, "laid_cores",
            Enclosure(Region(:cores_fill, Circular(7.5e-3), air),
                Lay(Helix(LayRatio(12)),
                    Repeat(CircularPattern(3; r = 6.0e-3),
                        Stack(Terminal(:core, Region(:wire, Circular(1.0e-3), copper)),
                            Region(:wire_insulation, Offset(0.5e-3), polymer))))))
        bank = build(CableDesign, "bank",
            Enclosure(Region(:bank, Rectangular(0.3, 0.2), polymer),
                Repeat(LinearPattern(2, 0.12),
                    Enclosure(Region(:hole, Circular(0.05), air),
                        Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))))))
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circular(0.85e-3), copper)))
        packed = build(CableDesign, "packed",
            Terminal(:core,
                Group(Region(:core_fill, Rectangular(6.0e-3, 4.6e-3), air),
                    Packing(Stack(Region(:centre, Circular(0.95e-3), copper), course)))))
        for design in (pipe, laid, bank, packed)
            tags = Symbol[]
            foreach(placed -> push!(tags, placed.source.tag), design.tree)
            @test tags == [placed.source.tag for placed in design.regions]
        end
    end

    @testset "a layer that is no annulus is refused" begin
        design = build(CableDesign, "tube_split_dielectric",
            Region(:bore, Circular(1e-3), polymer),
            Terminal(:core, Region(:tube, Tubular(1e-3, 2e-3), copper)),
            Repeat(CircularPattern(2; r = Offset(0)),
                Region(:insulation, Rectangular(2.5π * 1e-3, 1e-3), polymer)))
        @test_throws ArgumentError make_blueprint(design)
    end

    @testset "a group about a center lies about that center in the blueprint" begin
        at = Placement(30e-3, 0)
        design = build(CableDesign, "aside",
            Terminal(:core,
                Group(Region(:core_fill, Circular(16.0e-3, at), polymer),
                    Region(:core, Circular(10.0e-3, at), copper))),
            Region(:jacket, Offset(2.0e-3), polymer))
        core, jacket = make_blueprint(design).regions
        @test core.shape == Circular(16.0e-3, at)
        @test jacket.source ==
              Region(:jacket, Tubular(16.0e-3, 16.0e-3 + 2.0e-3, at), polymer)
    end

    @testset "the wires of a strand that cross their container take pressed outlines" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        core = stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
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
        # The conductor of the blueprint is the sector. Its metal is 19 round wires at the
        # centroids of the pressed wires. The lays are those of the round strand. The
        # central wire lies straight, and the others have the overlength of their lay ratio.
        region = first(make_blueprint(design).regions).source
        @test region.primitive == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-7
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Round wires that overlap at their places have the geometric mean distance of
        # their disks.
        round = [Circular(a, Placement(centroid(wire)...)) for wire in wires]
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
                stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                    boundary = Circular(R), fill = air, kw...)), insulation)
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
        container = Circular(0.99 * 5a)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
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
                stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = Circular(R), fill = air, kw...)))
        round = nineteen(5a)
        pressed = nineteen(5a * (1 - 1e-6); packing = PowerDiagram())
        # The round wires of the outer course cross the smaller circle, and the pressed
        # wires lie within it.
        container = Circular(5a * (1 - 1e-6))
        @test !all(placed -> placed.shape ⊆ container, round.regions[1:19])
        @test all(placed -> placed.shape ⊆ container, pressed.regions[1:19])
        # Each wire lies within a hundred thousandth of its radius of its round place.
        @test all(hypot((centroid(wire.shape) .- centroid(disk.shape))...) <= 1e-5 * a
        for (wire, disk) in zip(pressed.regions[1:19], round.regions[1:19]))
        μ = [first(make_blueprint(design).regions).source.material.mu_r
             for design in (round, pressed)]
        @test μ[2] ≈ μ[1] rtol = 1e-5
    end

    @testset "a long container presses the wires of a strand" begin
        a = 0.6e-3
        for (n, container) in (((1, 6, 12), Rectangular(20.0e-3, 2.2e-3)),
            ((1, 6, 12),
                LineCableModels.SectorShaped(
                    0, 20.0e-3, deg2rad(15), 0, 0.2e-3, Placement(0, 0))),
            ((1, 6),
                LineCableModels.SectorShaped(
                    0, 8.0e-3, deg2rad(30), 0, 0.3e-3, Placement(0, 0))))
            design = build(CableDesign, "pressed",
                Terminal(:core,
                    stranded(copper; shape = Circular(a), n = n, lay = LayRatio(12),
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
        L = LineCableModels.DataModel.Polygonal([
            (0.0, 0.0), (12.0e-3, 0.0), (12.0e-3, 3.0e-3),
            (3.0e-3, 3.0e-3), (3.0e-3, 12.0e-3), (0.0, 12.0e-3)])
        @test_throws "the wires inside :stranded_fill take no pressed outlines" build(
            CableDesign, "pressed",
            Terminal(:core,
                stranded(copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = L, fill = air, packing = PowerDiagram())))
    end

    # A segment around a round center has a bore. A wire of its strand comes to rest in a
    # corner of its cell, round within a few nanometers.
    @testset "a segment with a bore presses wires of $a m" for a in
                                                               (
        prevfloat(0.75e-3), nextfloat(0.75e-3), 0.8706968222951244e-3)
        container = LineCableModels.SectorShaped(
            5.9e-3, 20.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                stranded(
                    copper; shape = Circular(a), n = (1, 6, 12, 18), lay = LayRatio(12),
                    boundary = container, fill = air, packing = PowerDiagram())))
        wires = [placed.shape for placed in design.regions[1:37]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a long rectangle holds the pressed wires of two radii" begin
        container = Rectangular(30.0e-3, 2.4e-3)
        course(n) = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(n; r = Offset(0)), Region(:wires, Circular(0.6e-3), copper)))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(Region(:core_fill, container, air),
                    Packing(PowerDiagram(),
                        Stack(Region(:centre, Circular(0.8e-3), copper), course(6), course(12))))))
        wires = [placed.shape for placed in design.regions[1:19]]
        @test all(isapprox.(area.(wires), π .* [0.8e-3; fill(0.6e-3, 18)] .^ 2; rtol = 1e-7))
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a quarter ring whose centroid lies in its bore gives a wire no first cell" begin
        a = 0.4e-3
        wires = [Circular(a);
                 [Circular(a, Placement(2a * cos(k * π / 3), 2a * sin(k * π / 3)))
                  for k in 0:5]]
        ring = LineCableModels.SectorShaped(10.0e-3, 12.0e-3, π / 2, 0, 0, Placement(0, 0))
        @test_throws "the centroid of the container lies outside it" LineCableModels.DataModel.compact(
            PowerDiagram(), Contour(ring), wires)
    end

    @testset "a group presses a central wire that is a region of its own" begin
        a = 1.0e-3
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circular(a), copper)))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(Region(:core_fill, Circular(2.9a), air),
                    Packing(PowerDiagram(),
                        Stack(Region(:centre, Circular(a), copper), course)))))
        @test all(placed -> isapprox(area(placed.shape), π * a^2; rtol = 1e-7),
            design.regions[1:7])
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(make_blueprint(design).regions).source
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(Circular(2.9a)) ≈
              copper.rho / (π * a^2 * (1 + 6 / ℓ)) rtol = 1e-7
        # A sector does not contain the central wire where its declaration places it. The
        # group presses it with the course, as it presses a course of one copy, which the
        # builder of a strand declares.
        sector = LineCableModels.SectorShaped(0, 8.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        centre = Region(:centre, Circular(a), copper)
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

    @testset "an enclosure refuses components that cross its container" begin
        wires = Repeat(CircularPattern(3; r = 6.0e-3), Region(:wires, Circular(5.0e-3), copper))
        @test_throws "a region inside :pipe_fill must lie within its container" build(
            CableDesign, "pipe",
            Terminal(:core, Enclosure(Region(:pipe_fill, Circular(10.5e-3), air), wires)))
    end

    @testset "a compaction presses round wires alone" begin
        bars = Repeat(CircularPattern(3; r = 3.0e-3), Region(:bars, Rectangular(2.0e-3, 1.0e-3), copper))
        @test_throws "the compaction inside :core_fill presses round wires" build(
            CableDesign, "bars",
            Terminal(:core,
                Group(Region(:core_fill, Circular(3.2e-3), air), Packing(PowerDiagram(), bars))))
    end

    @testset "the round wires of a strand that cross their container take places in it" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        core = stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
            boundary = sector, fill = air)
        design = build(CableDesign, "sector", Terminal(:core, core),
            Region(:insulation, Offset(1.1e-3), polymer))
        wires = [placed.shape
                 for placed in design.regions if placed.source.material === aluminum]
        @test length(wires) == 19
        # Each wire is a circle of its radius within the sector. The centers of any pair
        # of wires lie one diameter apart at least.
        @test all(wire -> wire isa Circular && wire.r == a, wires)
        @test all(wire -> wire ⊆ sector, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >= 2a
        for i in 1:19 for j in (i + 1):19)
        @test area(design.regions[20].shape) ≈ area(sector) - 19π * a^2 rtol = 1e-9
        # The conductor of the blueprint is the sector. Its metal is the 19 wires at their
        # places, with the lays of the round strand.
        region = first(make_blueprint(design).regions).source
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
                stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                    boundary = sector, fill = air, packing = identity)))
    end

    @testset "wires that lie within their container keep their places in a packing" begin
        strand(;
            kw...) = build(CableDesign, "strand",
            Terminal(:core,
                stranded(copper; shape = Circular(1.5e-3), n = (1, 6, 12, 18),
                    lay = LayRatio(12), boundary = Circular(10.5e-3), fill = air, kw...)),
            Region(:insulation, Offset(1.0e-3), polymer))
        packed, declared = strand(), strand(; packing = identity)
        @test [placed.shape for placed in packed.regions] ==
              [placed.shape for placed in declared.regions]
        @test make_blueprint(packed) == make_blueprint(declared)
        # The tree of the design shows the `Packing` around the wires.
        @test packed.tree.parts[1].part.contents isa Packing
        @test packed.tree.parts[1].part.contents.part ==
              declared.tree.parts[1].part.contents
    end

    @testset "a packing places wires of two radii, and regions beside their courses" begin
        container = Rectangular(6.0e-3, 4.6e-3)
        course = Lay(Helix(LayRatio(12)),
            Repeat(CircularPattern(6; r = Offset(0)), Region(:wires, Circular(0.85e-3), copper)))
        design = build(CableDesign, "packed",
            Terminal(:core,
                Group(Region(:core_fill, container, air),
                    Packing(Stack(Region(:centre, Circular(0.95e-3), copper), course)))))
        wires = [placed.shape for placed in design.regions[1:7]]
        @test [wire.r for wire in wires] == [0.95e-3; fill(0.85e-3, 6)]
        @test all(wire -> wire ⊆ container, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >=
                  wires[i].r + wires[j].r
        for i in 1:7 for j in (i + 1):7)
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(make_blueprint(design).regions).source
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(container) ≈
              copper.rho / (π * (0.95e-3^2 + 6 * 0.85e-3^2 / ℓ)) rtol = 1e-9
    end

    @testset "wires that find no places are refused with the radii that fit" begin
        a = 0.8e-3
        segment = LineCableModels.SectorShaped(
            7a + 0.3e-3, 20.0e-3, deg2rad(58.0), 0, a, Placement(0, 0))
        r = sqrt(0.92 * area(segment) / 61π)
        wires = [Circular(r);
                 [Circular(r, Placement(2m * r * cospi(q / 3m), 2m * r * sinpi(q / 3m)))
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
        ring = LineCableModels.SectorShaped(10.0e-3, 12.0e-3, π / 2, 0, 0, Placement(0, 0))
        @test_throws "the centroid of the container lies outside it" LineCableModels.DataModel.pack(
            Contour(ring), wires[1:7])
        @test_throws "the wires inside :stranded_fill take no places in its container: the centroid" build(
            CableDesign, "ring",
            Terminal(:core,
                stranded(copper; shape = Circular(0.6e-3), n = (1, 6), lay = LayRatio(12),
                    boundary = ring)))
        # Wires on one first place lie apart at no size, and the method ends.
        twice = Circular(0.4e-3, Placement(0.3e-3, 0))
        @test_throws "They lie apart with radii of 0.0 times theirs" LineCableModels.DataModel.pack(
            Contour(Circular(1.5e-3)), [
                twice, twice, Circular(0.4e-3, Placement(-0.3e-3, 0))])
    end

    @testset "a strand and its container turned together have the same places, turned" begin
        places(α) =
            let sector = LineCableModels.SectorShaped(
                    0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60),
                    1.02e-3, Placement(0, 0, α))
                design = build(CableDesign, "turned",
                    Terminal(:core,
                        stranded(copper; shape = Circular(1.05e-3), n = (1, 6, 12),
                            lay = LayRatio(12), boundary = sector, fill = air, start_angle = α)))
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
        bars = Repeat(CircularPattern(3; r = 3.0e-3), Region(:bars, Rectangular(2.0e-3, 1.0e-3), copper))
        @test_throws "a region inside :core_fill must lie within its container" build(
            CableDesign, "bars",
            Terminal(:core, Group(Region(:core_fill, Circular(3.2e-3), air), Packing(bars))))
        @test build(CableDesign, "bars",
            Terminal(:core, Group(Region(:core_fill, Circular(4.2e-3), air), Packing(bars)))) isa
              CableDesign
        @test_throws "a Packing is the contents of a Group" build(CableDesign, "bare",
            Terminal(:core, Packing(Region(:core, Circular(1.0e-3), copper))))
    end

    @testset "a cable of single regions that are not round keeps its cross-sections" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        screen = Region(:screen_tube, Offset(0.2e-3), copper)
        straight,
        laid = map((screen, Lay(Helix(LayRatio(10)), screen))) do part
            return build(CableDesign, "screened_sector",
                Terminal(:core, Region(:sector, sector, aluminum)),
                Region(:insulation, Offset(1.1e-3), polymer), Terminal(:screen, part),
                Region(:jacket, Offset(2.0e-3), polymer))
        end
        blueprint = make_blueprint(straight)
        # The regions of the blueprint are those of the design, each conductor under the
        # name of its terminal.
        @test [placed.shape for placed in blueprint.regions] ==
              [placed.shape for placed in straight.regions]
        @test [placed.source.tag for placed in blueprint.regions] ==
              [:core, :insulation, :screen, :jacket]
        @test [placed.source.material for placed in blueprint.regions] ==
              [aluminum, polymer, copper, polymer]
        # A lay over the screen turns its current, in the permeability of its interval.
        # Each other value of the blueprint is that of the straight screen.
        turned = make_blueprint(laid)
        @test blueprint.mu_r_ins[2] == 1
        @test turned.mu_r_ins[2] > 1
        @test all(getfield(turned, field) == getfield(blueprint, field)
        for field in fieldnames(typeof(turned)) if field != :mu_r_ins)
    end

    @testset "an enclosure keeps its fill around the regions of its components" begin
        offset = 2 * 28.0e-3 / sqrt(3)
        at = Placement(offset, 0.0)
        angles = (0.0, 2π / 3, 4π / 3)
        members = Tuple(Placement(0.0,
                            0.0,
                            θ) => Stack(
                            Terminal(name, Region(name, Circular(19.5e-3, at), copper)),
                            Region(:insulation, Offset(8.5e-3), polymer))
        for (name, θ) in zip((:a, :b, :c), angles))
        design = build(CableDesign, "pipe_type",
            Enclosure(Region(:filler, Circular(62.0e-3), polymer), members),
            Terminal(:pipe, Region(:pipe, Offset(3.0e-3), steel)),
            Region(:jacket, Offset(5.0e-3), polymer))
        blueprint = make_blueprint(design)
        regions = blueprint.regions
        @test [placed.source.tag for placed in regions] ==
              [:a, :insulation, :b, :insulation, :c, :insulation, :filler, :pipe, :jacket]
        # Each core lies at its place in the cable, with its insulation about it.
        for (k, θ) in enumerate(angles)
            core, insulation = regions[2k - 1], regions[2k]
            @test core.shape isa Circular && r_ex(core.shape) == 19.5e-3
            @test collect(centroid(core.shape)) ≈ offset .* [cos(θ), sin(θ)] atol = 1e-15
            @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [19.5e-3, 28.0e-3]
            @test collect(centroid(insulation.shape)) ≈ collect(centroid(core.shape))
        end
        # The enclosure keeps its resolved fill: the container without its three members.
        @test area(regions[7].shape) ≈ π * (62.0e-3^2 - 3 * 28.0e-3^2) rtol = 1e-12
        @test regions[7].source == Region(:filler, Circular(62.0e-3), polymer)
        @test regions[8].source == Region(:pipe, Tubular(62.0e-3, 62.0e-3 + 3.0e-3), steel)
        @test regions[9].source ==
              Region(:jacket, Tubular(62.0e-3 + 3.0e-3, 62.0e-3 + 3.0e-3 + 5.0e-3), polymer)
        @test sum(placed -> area(placed.shape), regions) ≈ area(design.outer) rtol = 1e-12
        # A rod, an enclosure declared by an offset and a binder around it.
        wire = Stack(Terminal(:core, Region(:core, Circular(0.5e-3), copper)),
            Region(:insulation, Offset(0.25e-3), polymer))
        placements = [Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)) for θ in angles]
        rod = build(CableDesign, "rod", Region(:rod, Circular(1.0e-3), polymer),
            Enclosure(Region(:fill, Offset(3.0e-3), air),
                Tuple(at => wire for at in placements)),
            Region(:binder, Offset(0.2e-3), polymer))
        regions = make_blueprint(rod).regions
        @test [placed.source.tag for placed in regions] ==
              [:rod, :core, :insulation, :core, :insulation, :core, :insulation, :fill,
            :binder]
        @test [placed.shape for placed in regions[2:2:6]] ==
              [Circular(0.5e-3, at) for at in placements]
        # The fill that an offset declares is a region of its outline, the circle of 4 mm.
        @test regions[8].source == Region(:fill, Circular(1.0e-3 + 3.0e-3), air)
        @test regions[8].shape == rod.regions[8].shape
        @test regions[9].source ==
              Region(:binder, Tubular(1.0e-3 + 3.0e-3, 1.0e-3 + 3.0e-3 + 0.2e-3), polymer)
    end

    @testset "each copy of a repeat is a stack at its placement" begin
        core = Stack(Terminal(:core, Region(:core, Circular(1.0e-3), copper)),
            Region(:core_insulation, Offset(0.5e-3), polymer))
        design = build(CableDesign, "three_cores",
            Enclosure(Region(:pipe_fill, Circular(6.5e-3), polymer),
                Repeat(CircularPattern(3; r = 3.5e-3), core)))
        blueprint = make_blueprint(design)
        regions = blueprint.regions
        @test [placed.source.tag for placed in regions] ==
              [:core, :core_insulation, :core, :core_insulation, :core, :core_insulation,
            :pipe_fill]
        places = only(design.tree.parts).components.pattern
        @test [placed.shape for placed in regions[1:2:5]] ==
              [Circular(1.0e-3, at) for at in places]
        @test [placed.shape for placed in regions[2:2:6]] ==
              [Tubular(1.0e-3, 1.0e-3 + 0.5e-3, at) for at in places]
        @test last(regions).source == Region(:pipe_fill, Circular(6.5e-3), polymer)
        @test area(last(regions).shape) ≈ π * (6.5e-3^2 - 3 * 1.5e-3^2) rtol = 1e-12
        # The cable has no conductor around its cores. Each core is a stack about its axis.
        @test blueprint.stacks == [4:3, 1:1, 2:2, 3:3]
        @test blueprint.positions[2:4] == [(at.x, at.y) for at in places]
    end

    # The regions of the blueprint of each reference cover its outline. Its conductors are
    # the terminals of the design, in their order.
    @testset "the blueprint of a reference covers its outline, one region per terminal" begin
        cases = [REFERENCES;
                 [case => include(joinpath(
                      @__DIR__, "..", "references", case, "problem.jl"))
                  for case in ("cable_30kv_630mm2_trefoil",
                     "cable_30kv_na2xs2y_630mm2_trefoil", "cable_132kv_630mm2_flathor",
                     "cable_18kv_1000mm2_trefoil", "cable_380kv_2000mm2_flatver",
                     "cable_220kv_milliken_1x2500_252_trefoil",
                     "cable_640kv_2000mm2_bipole")]]
        for (case, problem) in cases, design in unique(problem.system.designs)

            blueprint = make_blueprint(design)
            @test sum(placed -> area(placed.shape), blueprint.regions) ≈ area(design.outer) rtol = 1e-9
            @test [placed.source.tag
                   for placed in blueprint.regions
                   if placed.source.material isa LineCableModels.DataModel.CONDUCTOR] ==
                  [row.name for row in design.terminals]
            @test length(blueprint.r_in) == length(design.terminals)
            # A region that the blueprint keeps has the cross-section of one region of the
            # design, with the material of that region. A dielectric region also has its
            # tag, and a conductor the name of its terminal.
            kept = [(placed, other)
                    for placed in blueprint.regions
                    for other in design.regions
                    if other.shape == placed.shape]
            @test !isempty(kept)
            @test all(placed.source.material == other.source.material
            for (placed, other) in kept)
            @test all(placed.source.tag == other.source.tag
            for (placed, other) in kept
            if !(other.source.material isa LineCableModels.DataModel.CONDUCTOR))
        end
    end

    @testset "wires in parallel have the lumped quantities of one conductor" begin
        a, d = 1.0e-3, 5.0e-3
        wires = [Circular(a, Placement(-d / 2, 0.0)), Circular(a, Placement(d / 2, 0.0))]
        g = LineCableModels.DataModel.gmr(first(wires), copper.mu_r)
        tube = Circular(d / 2 + a)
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
            Repeat(CircularPattern(6; r = 2.0e-3), Region(:wire, Circular(1.0e-3), copper)))
        strands = Stack(Region(:centre, Circular(1.0e-3), copper), wires)
        fill = Region(:core_fill, Circular(3.5e-3), air)
        declared = [
            build(CableDesign, "cable", Terminal(:core, Group(fill, strands)),
                Region(:insulation, Offset(4.0e-3), polymer)),
            build(CableDesign, "cable",
                Terminal(:core,
                    Stack(Group(fill, strands),
                        Region(:insulation, Tubular(3.5e-3, 3.5e-3 + 4.0e-3), polymer)))),
            build(CableDesign, "cable", Terminal(:core, Group(fill, Packing(strands))),
                Region(:insulation, Offset(4.0e-3), polymer))]
        blueprints = make_blueprint.(declared)
        @test first(blueprints) isa LineCableModels.CableBlueprint
        @test all(==(first(blueprints)), blueprints)
        @test allequal(hash.(blueprints))
        # A wire is the core of a cable in a pipe that lies in a pipe. The wire alone has
        # the blueprint of the wire that fills a group of its own. The place of each region
        # is equal to the last bit.
        wire = Region(:core, Circular(1.0e-3, Placement(0.1e-3, 0.05e-3)), copper)
        nested = map((
            wire, Group(Region(:core_fill, wire.primitive, polymer), wire))) do metal
            core = Stack(Terminal(:core, metal), Region(:insulation, Offset(0.5e-3), polymer))
            inner = Assembly(
                Enclosure(Region(:inner_fill, Circular(7.0e-3), polymer),
                    Tuple(Placement(4.2e-3 * cos(θ), 4.2e-3 * sin(θ), θ + 0.3) => core
                    for θ in (0.1, 0.1 + 2π / 3, 0.1 + 4π / 3))),
                Terminal(:pipe, Region(:pipe, Offset(0.5e-3), steel)),
                Region(:jacket, Offset(0.5e-3), polymer))
            return make_blueprint(build(CableDesign, "nested",
                Enclosure(Region(:outer_fill, Circular(30.0e-3), air),
                    (Placement(10.3e-3, 2.1e-3, 0.7) => inner,
                        Placement(-10.1e-3, -1.3e-3, -1.1) => inner))))
        end
        @test first(nested) == last(nested)
        # The tube of the core, its turns in the permeability of its interval, and one layer.
        @test first(blueprints).r_ex == [3.5e-3]
        @test only(first(blueprints).mu_r_ins) > 1
        @test first(blueprints).dielectric_ranges == [1:1]
    end

    @testset "laid cores are longer than the cable by the overlength of their helix" begin
        insulated = Stack(Terminal(:core, Region(:wire, Circular(1.0e-3), copper)),
            Region(:wire_insulation, Offset(0.5e-3), polymer))
        cores = Repeat(CircularPattern(3; r = 6.0e-3), insulated)
        fill = Region(:cores_fill, Circular(7.5e-3), air)
        straight = make_blueprint(build(CableDesign, "cores", Enclosure(fill, cores)))
        for helix in (Helix(LayRatio(12)), Helix(Pitch(0.2); dir = -1))
            laid = make_blueprint(build(CableDesign, "cores", Enclosure(fill, Lay(helix, cores))))
            ℓ = overlength(helix, 6.0e-3)
            @test ℓ > 1
            @test [medium.rho for medium in laid.material] ≈
                  ℓ .* [medium.rho for medium in straight.material] rtol = 1e-14
            # The helix lies about the axis of the cable and does not turn the current of
            # the cores. Every other value of the blueprint is that of the straight cores.
            @test [medium.mu_r for medium in laid.material] ==
                  [medium.mu_r for medium in straight.material]
            @test all(getfield(laid, field) == getfield(straight, field)
            for field in fieldnames(typeof(laid)) if !(field in (:material, :regions)))
            # The region of each core has the resistivity of its tube, and each region its
            # cross-section in the straight cable.
            @test [placed.shape for placed in laid.regions] ==
                  [placed.shape for placed in straight.regions]
            @test [placed.source.material for placed in laid.regions[1:2:5]] ==
                  laid.material
            @test [placed.source.material for placed in laid.regions[2:2:6]] ==
                  [placed.source.material for placed in straight.regions[2:2:6]]
        end
    end
end
