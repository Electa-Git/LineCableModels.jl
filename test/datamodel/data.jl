using LineCableModels.DataModel: equivalent_material, gmr, solenoid_correction
using LineCableModels.BaseGeometry: Contour
using QuadGK: quadgk
using LineCableModels.Commons: tolerance

@testset "DataModel CableData" begin
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    steel = Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)
    polymer = Material(:insulator, 1.0e14, 2.3)
    air = material(kind = :insulator, rho = Inf)
    # The linkage of the axial field with the turns: strand `i` links the field of strand
    # `j` over the smaller of their two circles.
    linked(w,
        N,
        r) = sum(w[i] * w[j] * N[i] * N[j] * min(r[i], r[j])^2
    for i in eachindex(w), j in eachindex(w))

    @testset "a region stands for a conductor of a resistance and a geometric mean radius" begin
        for S in (Circular(3.0e-3), Tubular(1.0e-3, 3.0e-3), Rectangular(10.0e-3, 5.0e-3))
            medium = Region(:tube, S, 2.5e-4, 1.1e-3, 20.0, 0.004).material
            @test medium.rho / area(S) ≈ 2.5e-4 rtol = 1e-12
            @test gmr(S, medium.mu_r) ≈ 1.1e-3 rtol = 1e-12
            @test (medium.T0, medium.alpha) == (20.0, 0.004)
        end
    end

    # A sector that is laid on its own lies on its axis, and its current flows at the radius of
    # its perimeter. The derivatives of the terms of two courses are those of their sums.
    @testset "the axial terms of a sector and their derivatives" begin
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.27e-3, 1.02e-3, Placement(0, 0))
        r = perimeter(sector) / 2π
        @test collect(solenoid_correction(sector, [1.0], [2.0], [sector])) ≈
              [2.0, 2r^2, 4r^2] rtol = 1e-12
        function terms(a)
            wires = [Circular(a, Placement(k * 2a, zero(a))) for k in 1:2]
            return collect(solenoid_correction(
                Circular(5a), [one(a) / 3, 2one(a) / 3], [one(a), -2one(a)], wires))
        end
        a = 1.5e-3
        Φ, Λ = 4 / 3 - 64 / 3, 4 / 9 + 2 * (-4 / 9) * 4 + 16 / 9 * 16
        @test terms(a) ≈ [-1, Φ * a^2, Λ * a^2] rtol = 1e-12
        @test ForwardDiff.derivative(terms, a) ≈ [0, 2Φ * a, 2Λ * a] rtol = 1e-12
    end

    @testset "a terminal over one circle or annulus is its own equivalent" begin
        design = build(CableDesign, "thin_tube",
            Region(:bore, Circular(0.03 * (1 - 1e-8)), polymer),
            Terminal(:core, Region(:tube, Tubular(0.03 * (1 - 1e-8), 0.03), steel)),
            Region(:jacket, Offset(1e-3), polymer))
        data = CableData(design)
        # The region of the conductor has the name of its terminal and its own material.
        core = data.regions[2]
        @test core.source == Region(:core, Tubular(0.03 * (1 - 1e-8), 0.03), steel)
        @test core.shape == Tubular(0.03 * (1 - 1e-8), 0.03)
        (; r_in, r_ex, material) = only(conductors(data))
        @test (r_in, r_ex) == (0.03 * (1 - 1e-8), 0.03)
        @test material == steel
        wire = build(CableDesign, "wire",
            Terminal(:core, Region(:wire, Circular(2e-3, Placement(5e-3, 0)), copper)))
        @test only(CableData(wire).regions).shape == Circular(2e-3, Placement(5e-3, 0))
    end

    @testset "a round outline is the cross-section, from where the part inside it ends" begin
        tube = Tubular(Circular(2e-3), Circular(5e-3))
        @test [r_in(tube), r_ex(tube)] == [2e-3, 5e-3]
        # The tube lies about the center of its outline.
        at = Placement(20e-3, -5e-3)
        moved = Tubular(Circular(2e-3, at), Circular(5e-3, at))
        @test [r_in(moved), r_ex(moved)] == [2e-3, 5e-3]
        @test moved.at == at
    end

    # A tape and a foil in contact around the insulation of a sector core are one terminal
    # of two regions. Their outline is no circle, and `CableData` refuses to merge them.
    @testset "metal of several regions merges around a round part alone" begin
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        layers(parts...) = build(CableDesign, "taped_sector",
            Terminal(:core, Region(:core, sector, copper)),
            Region(:insulation, Offset(1.1e-3), polymer),
            Terminal(:screen, parts...), Region(:jacket, Offset(2.0e-3), polymer))
        tape = Region(:tape, Offset(0.2e-3), copper)
        @test_throws "merges the conductive regions of a terminal around a part into an annulus" CableData(
            layers(Stack(tape, Region(:foil, Offset(0.1e-3), copper))))
        # One region of the two thicknesses is the conductor, and the design has its data.
        screen = CableData(layers(Region(:tape, Offset(0.3e-3), copper)))
        @test length(conductors(screen)) == 2
    end

    @testset "a terminal over one region that is not round keeps its cross-section" begin
        bar = Region(:bar, Rectangular(10e-3, 5e-3), copper)
        screen = Region(:screen_tube, Offset(0.2e-3), copper)
        design = build(CableDesign, "bar", Terminal(:core, bar),
            Region(:insulation, Offset(1e-3), polymer), Terminal(:screen, screen))
        data = CableData(design)
        core, insulation, tube = data.regions
        @test core.source == Region(:core, Rectangular(10e-3, 5e-3), copper)
        # A layer around the bar has the cross-section that the design resolved. Its region
        # declares its outline, and the data contain no offset.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in design.regions]
        @test [placed.source.tag for placed in data.regions] ==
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
        core, insulation = CableData(design).regions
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
        # The plating is magnetic and the bar is not, and `CableData` warns of the merge.
        data = @test_logs (
            :warn, r"merges metals of different relative permeability") CableData(design)
        core, insulation = data.regions
        metal = design.regions[1:2]
        outline = core.shape
        @test area(outline) ≈ sum(placed -> area(placed.shape), metal) rtol = 1e-12
        @test area(outline) / core.source.material.rho ≈
              sum(placed -> area(placed.shape) / placed.source.material.rho, metal) rtol = 1e-12
        @test insulation.shape == last(design.regions).shape
        # The one material of the conductor has one reference temperature.
        warm = Material(:conductor, 1.7241e-8, 1, 1, 25, 0.00393)
        @test_throws "the materials of the terminal :core must share one reference temperature" CableData(
            build(CableDesign, "warm",
            Terminal(:core, Stack(bar, Region(:plating, Offset(0.5e-3), warm)))))
        # The cable that declares the one region of the conductor has the same data.
        cable = build(CableDesign, "plated", Terminal(:core, core.source),
            Region(:insulation, Offset(1e-3), polymer))
        @test CableData(cable) == data
    end

    @testset "the strands of a terminal associate in parallel" begin
        courses = [Repeat(CircularPattern(n; r = 3.0e-3k, lay = Helix(LayRatio(12))),
                       Region(Symbol(:wires_, k), Circular(1.5e-3), copper))
                   for (k, n) in enumerate((6, 12))]
        design = build(CableDesign, "stranded",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.5e-3), air),
                    Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        region = first(CableData(design).regions).source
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
                        abs(centroid(wires[i]) - centroid(wires[j])))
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
        arcs = [Repeat(
                    CircularPattern(
                        n; r, start_angle = -φ, span = 2φ, lay = Helix(LayRatio(14))),
                    Region(:segment_wires, Circular(a), copper))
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
        data = CableData(design)
        region = first(data.regions).source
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
                           abs(centroid(wires[i]) - centroid(wires[j])))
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
        axial = (
            w = G ./ sum(G), N = turns, r = [abs(centroid(wire)) for wire in wires])
        conductor = only(conductors(data))
        @test conductor.turns ≈ sum(axial.w .* axial.N) rtol = 1e-12
        @test conductor.flux ≈ sum(axial.w .* axial.N .* axial.r .^ 2) rtol = 1e-12
        @test conductor.linkage ≈ linked(axial...) rtol = 1e-12
        # The turns leave the permeability of the layer around the core as declared.
        @test only(dielectrics(data)).material.mu_r == 1
        # The core computes as the solid conductor of that resistance and that geometric
        # mean radius does, with the axial energy of its own helices.
        solid = build(CableDesign, "solid",
            Terminal(:core, Region(
                :core, Circular(7.9e-3), R, exp(log_g), 20, copper.alpha)),
            Region(:insulation, Offset(10.0e-3), polymer))
        results = map((design, solid)) do cable
            system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
                connections = [[:core => 1]], id = cable.id, line_length = 1.0)
            return compute(
                LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation())
        end
        ΔZ = [im * 2π * f * 4π * 1e-7 * π * conductor.linkage for f in (50.0, 1.0e4)]
        @test first(results).Z[1, 1, :] ≈ last(results).Z[1, 1, :] .+ ΔZ rtol = 1e-9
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
            (Repeat(CircularPattern(6; r = Offset(0), lay = Helix(LayRatio(14))), member),
                [1; fill(ℓ_s, 6); ℓ_r; fill(ℓ_s * ℓ_r, 6)], [0; fill(N_s, 6); fill(N_r, 7)]),
            (around, [1; fill(ℓ_s, 6); 1; fill(ℓ_s, 6)], [0; fill(N_s, 6); zeros(7)]))
            design = build(CableDesign, "rope",
                Terminal(:core,
                    Group(Region(:rope_fill, Circular(9a), air), Stack(member, course))),
                Region(:insulation, Offset(4.0e-3), polymer))
            @test [(row.name, length(row.regions)) for row in design.terminals] ==
                  [(:core, 49)]
            data = CableData(design)
            region = first(data.regions).source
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
                            abs(centroid(wires[i]) - centroid(wires[j])))
            for i in eachindex(wires), j in eachindex(wires))
            @test log(gmr(region.primitive, region.material.mu_r)) ≈ log_g rtol = 1e-12
            N = [turns[1:7]; repeat(turns[8:14], 6)]
            r = [abs(centroid(wire)) for wire in wires]
            conductor = only(conductors(data))
            @test conductor.turns ≈ sum(w .* N) rtol = 1e-12
            @test conductor.flux ≈ sum(w .* N .* r .^ 2) rtol = 1e-12
            @test conductor.linkage ≈ linked(w, N, r) rtol = 1e-12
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
                        Repeat(CircularPattern(6; r = 0, lay = Helix(LayRatio(14))), segment)))),
            Region(:insulation, Offset(10.0e-3), polymer))
        data = CableData(design)
        region = first(data.regions).source
        # The center is one wire of 3 mm, straight on the axis. Each of the 30 wires of the
        # segments is longer by the overlength of the lay.
        G = [9; fill(inv(hypot(1, π / 14)), 30)]
        @test region.material.rho / area(region.primitive) ≈
              copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
        N = sum(G[2:end]) / sum(G) * inv(2 * abs(centroid(wedge)) * 14)
        @test only(conductors(data)).turns ≈ N rtol = 1e-12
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
        @test first(CableData(alone).regions).source ==
              Region(:core, bar.primitive, copper)
        @test CableData(inside) == CableData(alone)
        # A group of one wire that fills its container is that wire in the data. A wire
        # inside a wider container is the circle of the container, with the resistance of
        # the wire.
        wire = Region(:wire, Circular(5e-3), copper)
        filling = build(CableDesign, "filling",
            Terminal(:core, Group(Region(:fill, Circular(5e-3), polymer), wire)))
        @test only(CableData(filling).regions).source ==
              Region(:core, Circular(5e-3), copper)
        grouped = build(CableDesign, "grouped",
            Terminal(:core, Group(Region(:fill, Circular(6e-3), polymer), wire)))
        conductor = only(CableData(grouped).regions).source
        @test conductor.primitive == Circular(6e-3)
        @test conductor.material.rho / 6e-3^2 ≈ copper.rho / 5e-3^2 rtol = 1e-12
        # One region that fills a container other than a circle is that region in the
        # data too.
        for shape in
            (LineCableModels.SectorShaped(0, 10e-3, 2π / 3, 1e-3, 1.5e-3, Placement(0, 0)),
            Rectangular(10e-3, 5e-3), LineCableModels.Elliptic(6e-3, 4e-3))
            core = Region(:core, shape, copper)
            filled = build(CableDesign, "filled",
                Terminal(:core, Group(Region(:fill, shape, polymer), core)))
            @test only(CableData(filled).regions).source == core
        end
        single = build(CableDesign, "single",
            Terminal(:core,
                stranded(copper; shape = Circular(5e-3), n = (1,), lay = LayRatio(12),
                    boundary = Circular(5e-3))))
        @test only(CableData(single).regions).source ==
              Region(:core, Circular(5e-3), copper)
        # A tube around a filler, with the filler and the insulation inside the terminal.
        duct = Region(:duct, Circular(5e-3), polymer)
        tube = Region(:tube, Offset(5e-3), copper)
        outside = build(CableDesign, "cable", duct, Terminal(:core, tube), layer)
        for block in (Stack(duct, tube, layer), Stack(Stack(duct, tube), layer))
            @test build(CableDesign, "cable", Terminal(:core, block)).tree == outside.tree
        end
        hollow = CableData(outside)
        @test [placed.source.tag for placed in hollow.regions] ==
              [:duct, :core, :insulation]
        @test [(row.r_in, row.r_ex) for row in conductors(hollow)] == [(5e-3, 10e-3)]
        # A conductor that one region and its lay declare has the turns of its helix, with
        # its layer inside its terminal or after it.
        reduced = Region(:core, Circular(5e-3), copper; lay = Helix(Pitch(0.2)))
        inside = build(CableDesign, "cable", Terminal(:core, Stack(reduced, layer)))
        outside = build(CableDesign, "cable", Terminal(:core, reduced), layer)
        @test inside.tree == outside.tree
        @test CableData(inside) == CableData(outside)
        # One region follows its helix at its outer radius.
        (; turns, flux, linkage) = only(conductors(CableData(inside)))
        @test [turns, flux, linkage] ≈ [1 / 0.2, 5e-3^2 / 0.2, 5e-3^2 / 0.2^2] rtol = 1e-12
        # A screen that an offset declares around the insulation of the bar keeps its
        # resolved part, with its jacket inside the terminal or after it.
        screen = Region(:screen, Offset(0.2e-3), copper)
        jacket = Region(:jacket, Offset(2e-3), polymer)
        inside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, Stack(screen, jacket)))
        outside = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:screen, screen), jacket)
        @test inside.tree == outside.tree
        @test CableData(inside) == CableData(outside)
        @test CableData(inside).regions[3].shape == inside.regions[3].shape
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
        @test_throws "a terminal is declared in two parts of one stack, whose terminals are [:core, :core]" CableData(apart)
    end

    @testset "a stack declares the conductor of a terminal in one part" begin
        tape = Region(:sheath_tape, Tubular(2e-3, 2.2e-3), copper)
        wires = Region(:sheath_tube, Offset(1e-3), copper)
        core = Region(:bore, Circular(2e-3), polymer)
        twice = build(CableDesign, "twice", core, Terminal(:sheath, tape),
            Terminal(:sheath, wires))
        @test_throws ArgumentError CableData(twice)
        once = build(CableDesign, "once", core, Terminal(:sheath, Stack(tape, wires)))
        bore, sheath = CableData(once).regions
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
        @test_throws contact CableData(build(CableDesign, "tubes", wire, screen))
        @test_throws contact CableData(build(CableDesign, "no_thickness", wire,
            Region(:film, Offset(0.0), polymer), screen))
        film = CableData(build(CableDesign, "film", wire,
            Region(:film, Offset(1.0e-6), polymer), screen))
        @test [placed.source.tag for placed in film.regions] == [:core, :film, :screen]
        @test length(conductors(film)) == 2
        strands = Stack(Region(:center, Circular(1.0e-3), copper),
            Repeat(CircularPattern(6; r = 2.0e-3), Region(:wire, Circular(1.0e-3), copper)))
        @test_throws contact CableData(build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circular(3.0e-3), air), strands)), screen))
        @test_throws contact CableData(build(CableDesign, "short",
            Terminal(:core, Group(Region(:core_fill, Circular(3.5e-3), air), strands)), screen))
        sector = Terminal(:core,
            Region(:core,
                LineCableModels.SectorShaped(
                    0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)),
                copper))
        @test_throws contact CableData(build(CableDesign, "sector", sector, screen))
        @test length(CableData(build(CableDesign, "insulated_sector", sector,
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
        course = Repeat(CircularPattern(6; r = Offset(0), lay = Helix(LayRatio(12))),
            Region(:wires, Circular(0.85e-3), copper))
        design = build(CableDesign, "packed",
            Terminal(:core,
                Group(Region(:core_fill, Rectangular(6.0e-3, 4.6e-3), air),
                    Packing(Stack(Region(:centre, Circular(0.95e-3), copper), course)))))
        @test !isempty(only(design.tree.parts).part.contents)
    end

    @testset "the data of a stack have the tubes of its terminals and their layers" begin
        helix = Helix(LayRatio(12))
        courses = [Repeat(CircularPattern(n; r = 3.0e-3k, lay = helix),
                       Region(Symbol(:wires_, k), Circular(1.5e-3), copper))
                   for (k, n) in enumerate((6, 12))]
        strands = Stack(Region(:core_centre, Circular(1.5e-3), copper), courses...)
        design = build(CableDesign, "loose",
            Terminal(:core, Group(Region(:core_fill, Circular(8.0e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer),
            Terminal(:sheath, Region(:sheath, Offset(1.0e-3), copper)),
            Region(:jacket, Offset(2.0e-3), polymer))
        data = CableData(design)
        core, insulation, sheath, jacket = data.regions
        @test [placed.source.tag for placed in data.regions] ==
              [:core, :insulation, :sheath, :jacket]
        # The wires end 0.5 mm inside the container of their fill. The conductor is the
        # circle of the container, and the insulation is its annulus.
        tube = core.shape
        @test tube == Circular(8.0e-3)
        @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [8.0e-3, 11.0e-3]
        # The current of the core has the turns of its two courses, weighed by their
        # conductances. The layers of the interval have the materials of their declarations.
        radii = [3.0e-3, 6.0e-3]
        G = [1; fill(inv(overlength(helix, radii[1])), 6);
             fill(inv(overlength(helix, radii[2])), 12)]
        turns = [0; fill(inv(helix.dir * pitch(helix, radii[1])), 6);
                 fill(inv(helix.dir * pitch(helix, radii[2])), 12)]
        w, r = G ./ sum(G), [0; fill(radii[1], 6); fill(radii[2], 12)]
        @test conductors(data)[1].turns ≈ sum(w .* turns) rtol = 1e-12
        @test conductors(data)[1].flux ≈ sum(w .* turns .* r .^ 2) rtol = 1e-12
        @test conductors(data)[1].linkage ≈ linked(w, turns, r) rtol = 1e-12
        @test insulation.source.material === polymer
        # A tube of one annulus has no turns.
        @test iszero(conductors(data)[2].turns) && iszero(conductors(data)[2].linkage)
        @test sheath.source.material === copper
        @test jacket.source.material === polymer

        reached = build(CableDesign, "reached",
            Terminal(:core, Group(Region(:core_fill, Circular(7.5e-3), air), strands)),
            Region(:insulation, Offset(3.0e-3), polymer))
        # Wires that reach the container of their group give the same two parts.
        core, insulation = CableData(reached).regions
        @test core.shape == Circular(7.5e-3)

        nested = build(CableDesign, "nested",
            Stack(Terminal(:core, Region(:wire, Circular(2e-3), copper)),
                Region(:insulation, Offset(1e-3), polymer)),
            Region(:jacket, Offset(1e-3), polymer))
        @test length(CableData(nested).regions) == 3
    end

    @testset "a tape and its fill are one layer of the composite material" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        design = build(CableDesign, "open_tape",
            Terminal(:core, Region(:core, Circular(10.0e-3), copper)),
            tape(polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10), fill = compound),
            Region(:insulation, Offset(1.0e-3), polymer))
        data = CableData(design)
        core, layer, insulation = data.regions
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
        @test first(dielectrics(data)).material == medium
    end

    @testset "the group of a terminal gives its conductor the outline of its container" begin
        # A core in a fill is the circle of the fill, with the resistance of the core.
        filled = build(CableDesign, "filled",
            Terminal(:core,
                Group(Region(:core_fill, Circular(16.0e-3), polymer),
                    Region(:core, Circular(10.0e-3), copper))),
            Region(:insulation, Offset(4.0e-3), polymer),
            Terminal(:screen, Region(:screen, Offset(1.0e-3), copper)))
        core, insulation, screen = CableData(filled).regions
        @test core.source.tag == :core
        @test core.shape == Circular(16.0e-3)
        @test core.source.material.rho / 16.0e-3^2 ≈ copper.rho / 10.0e-3^2 rtol = 1e-12
        @test screen.shape == Tubular(20.0e-3, 21.0e-3)
        # A fill around a rod and the wires of a terminal gives a tube from the axis.
        courses = [Repeat(CircularPattern(n; r = 3.0e-3k, lay = Helix(LayRatio(12))),
                       Region(Symbol(:wires_, k), Circular(1.5e-3), copper))
                   for (k, n) in enumerate((6, 12))]
        rod = build(CableDesign, "rod",
            Terminal(:core,
                Group(Region(:core_fill, Circular(7.5e-3), air),
                    Stack(Region(:rod, Circular(1.5e-3), polymer), courses...))),
            Region(:insulation, Offset(3.0e-3), polymer))
        tube, insulation = CableData(rod).regions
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
                Repeat(CircularPattern(3; r = 6.0e-3, lay = Helix(LayRatio(12))),
                    Stack(Terminal(:core, Region(:wire, Circular(1.0e-3), copper)),
                        Region(:wire_insulation, Offset(0.5e-3), polymer)))))
        bank = build(CableDesign, "bank",
            Enclosure(Region(:bank, Rectangular(0.3, 0.2), polymer),
                Repeat(LinearPattern(2, 0.12),
                    Enclosure(Region(:hole, Circular(0.05), air),
                        Placement(0.0, 0.0) => Terminal(:core, Region(:core, Circular(0.01), copper))))))
        course = Repeat(CircularPattern(6; r = Offset(0), lay = Helix(LayRatio(12))),
            Region(:wires, Circular(0.85e-3), copper))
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
        @test_throws ArgumentError CableData(design)
    end

    @testset "a group about a center lies about that center in the data" begin
        at = Placement(30e-3, 0)
        design = build(CableDesign, "aside",
            Terminal(:core,
                Group(Region(:core_fill, Circular(16.0e-3, at), polymer),
                    Region(:core, Circular(10.0e-3, at), copper))),
            Region(:jacket, Offset(2.0e-3), polymer))
        core, jacket = CableData(design).regions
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
        @test all(isempty((Contour(wires[i]) ∩ Contour(wires[j])).paths)
        for i in 1:19 for j in (i + 1):19)
        # The conductor of the data is the sector. Its metal is 19 round wires at the
        # centroids of the pressed wires. The lays are those of the round strand. The
        # central wire lies straight, and the others have the overlength of their lay ratio.
        region = first(CableData(design).regions).source
        @test region.primitive == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-7
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Round wires that overlap at their places have the geometric mean distance of
        # their disks: the mean over one disk of the potential of the other, log ρ outside
        # and log a - (a² - ρ²)/(2a²) inside at the distance ρ from its center, taken on the
        # arcs of the circles about that center that lie in the first disk.
        function radial(d)
            d >= 2a && return log(d)
            U(ρ) = ρ >= a ? log(ρ) : log(a) - (a^2 - ρ^2) / (2a^2)
            ℓ(ρ) = 2ρ * acos(clamp((ρ^2 + d^2 - a^2) / (2ρ * d), -1, 1))
            knots = sort!(filter(x -> 0 < x < a + d, [abs(a - d), a]))
            return first(quadgk(ρ -> U(ρ) * ℓ(ρ), 0, knots..., a + d; rtol = 1e-13)) /
                   (π * a^2)
        end
        centers = [complex(centroid(wire)...) for wire in wires]
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * radial(abs(centers[i] - centers[j]))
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
        @test abs(centroid(pressed[1])) <= 1e-9
        @test all(abs(centroid(pressed[k])) ≈ abs(centroid(pressed[2]))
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
        @test all(abs(centroid(wire.shape) - centroid(disk.shape)) <= 1e-5 * a
        for (wire, disk) in zip(pressed.regions[1:19], round.regions[1:19]))
        μ = [first(CableData(design).regions).source.material.mu_r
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
            @test all(isempty((Contour(wires[i]) ∩ Contour(wires[j])).paths)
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
        course(n) = Repeat(CircularPattern(n; r = Offset(0), lay = Helix(LayRatio(12))),
            Region(:wires, Circular(0.6e-3), copper))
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
        course = Repeat(CircularPattern(6; r = Offset(0), lay = Helix(LayRatio(12))),
            Region(:wires, Circular(a), copper))
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(Region(:core_fill, Circular(2.9a), air),
                    Packing(PowerDiagram(),
                        Stack(Region(:centre, Circular(a), copper), course)))))
        @test all(placed -> isapprox(area(placed.shape), π * a^2; rtol = 1e-7),
            design.regions[1:7])
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(CableData(design).regions).source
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
        @test all(abs(centroid(u) - centroid(v)) <= 1e-9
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
        # The conductor of the data is the sector. Its metal is the 19 wires at their
        # places, with the lays of the round strand.
        region = first(CableData(design).regions).source
        @test region.primitive == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-9
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Disks apart lie at the distance of their centers.
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * log(abs(wires[j].at(0) - wires[i].at(0)))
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
        @test CableData(packed) == CableData(declared)
        # The tree of the design shows the `Packing` around the wires.
        @test packed.tree.parts[1].part.contents isa Packing
        @test packed.tree.parts[1].part.contents.part ==
              declared.tree.parts[1].part.contents
    end

    @testset "a packing places wires of two radii, and regions beside their courses" begin
        container = Rectangular(6.0e-3, 4.6e-3)
        course = Repeat(CircularPattern(6; r = Offset(0), lay = Helix(LayRatio(12))),
            Region(:wires, Circular(0.85e-3), copper))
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
        region = first(CableData(design).regions).source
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
        laid = map((screen,
            Region(:screen_tube, Offset(0.2e-3), copper; lay = Helix(LayRatio(10))))) do part
            return build(CableDesign, "screened_sector",
                Terminal(:core, Region(:sector, sector, aluminum)),
                Region(:insulation, Offset(1.1e-3), polymer), Terminal(:screen, part),
                Region(:jacket, Offset(2.0e-3), polymer))
        end
        data = CableData(straight)
        # The regions of the data are those of the design, each conductor under the
        # name of its terminal.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in straight.regions]
        @test [placed.source.tag for placed in data.regions] ==
              [:core, :insulation, :screen, :jacket]
        @test [placed.source.material for placed in data.regions] ==
              [aluminum, polymer, copper, polymer]
        # A lay over the screen turns its current. Each other value of the data is that of
        # the straight screen.
        turned = CableData(laid)
        @test iszero(conductors(data)[2].turns)
        @test conductors(turned)[2].turns > 0
        axial = (; turns = 0.0, flux = 0.0, linkage = 0.0)
        @test [(; row..., axial...) for row in conductors(turned)] == conductors(data)
        @test dielectrics(turned) == dielectrics(data) && turned.regions == data.regions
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
        placed = regions(CableData(design))
        @test [region.source.tag for region in placed] ==
              [:a, :insulation, :b, :insulation, :c, :insulation, :filler, :pipe, :jacket]
        # Each core lies at its place in the cable, with its insulation about it.
        for (k, θ) in enumerate(angles)
            core, insulation = placed[2k - 1], placed[2k]
            @test core.shape isa Circular && r_ex(core.shape) == 19.5e-3
            @test centroid(core.shape) ≈ offset * cis(θ) atol = 1e-15
            @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [19.5e-3, 28.0e-3]
            @test centroid(insulation.shape) ≈ centroid(core.shape)
        end
        # The enclosure keeps its resolved fill: the container without its three members.
        @test area(placed[7].shape) ≈ π * (62.0e-3^2 - 3 * 28.0e-3^2) rtol = 1e-12
        @test placed[7].source == Region(:filler, Circular(62.0e-3), polymer)
        @test placed[8].source == Region(:pipe, Tubular(62.0e-3, 62.0e-3 + 3.0e-3), steel)
        @test placed[9].source ==
              Region(:jacket, Tubular(62.0e-3 + 3.0e-3, 62.0e-3 + 3.0e-3 + 5.0e-3), polymer)
        @test sum(region -> area(region.shape), placed) ≈ area(design.outer) rtol = 1e-12
        # A rod, an enclosure declared by an offset and a binder around it.
        wire = Stack(Terminal(:core, Region(:core, Circular(0.5e-3), copper)),
            Region(:insulation, Offset(0.25e-3), polymer))
        placements = [Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)) for θ in angles]
        rod = build(CableDesign, "rod", Region(:rod, Circular(1.0e-3), polymer),
            Enclosure(Region(:fill, Offset(3.0e-3), air),
                Tuple(at => wire for at in placements)),
            Region(:binder, Offset(0.2e-3), polymer))
        placed = regions(CableData(rod))
        @test [region.source.tag for region in placed] ==
              [:core, :insulation, :core, :insulation, :core, :insulation, :rod, :fill,
            :binder]
        @test [region.shape for region in placed[1:2:5]] ==
              [Circular(0.5e-3, at) for at in placements]
        # The fill that an offset declares is a region of its outline, the circle of 4 mm.
        @test placed[8].source == Region(:fill, Circular(1.0e-3 + 3.0e-3), air)
        @test placed[8].shape == rod.regions[8].shape
        @test placed[9].source ==
              Region(:binder, Tubular(1.0e-3 + 3.0e-3, 1.0e-3 + 3.0e-3 + 0.2e-3), polymer)
    end

    @testset "each copy of a repeat is a member at its placement" begin
        core = Stack(Terminal(:core, Region(:core, Circular(1.0e-3), copper)),
            Region(:core_insulation, Offset(0.5e-3), polymer))
        design = build(CableDesign, "three_cores",
            Enclosure(Region(:pipe_fill, Circular(6.5e-3), polymer),
                Repeat(CircularPattern(3; r = 3.5e-3), core)))
        data = CableData(design)
        placed = regions(data)
        @test [region.source.tag for region in placed] ==
              [:core, :core_insulation, :core, :core_insulation, :core, :core_insulation,
            :pipe_fill]
        places = placements(only(design.tree.parts).components).placements
        @test [region.shape for region in placed[1:2:5]] ==
              [Circular(1.0e-3, at) for at in places]
        @test [region.shape for region in placed[2:2:6]] ==
              [Tubular(1.0e-3, 1.0e-3 + 0.5e-3, at) for at in places]
        @test last(placed).source == Region(:pipe_fill, Circular(6.5e-3), polymer)
        @test area(last(placed).shape) ≈ π * (6.5e-3^2 - 3 * 1.5e-3^2) rtol = 1e-12
        # The cable has no conductor around its cores. Each core is a member about its axis.
        @test length.(data.members) == [1, 1, 1]
        @test isempty(conductors(data) ∩ data.tubes)
        @test centroid.(data.members) == [at(0) for at in places]
    end

    # The regions of the data of each reference cover its outline. Its conductors are
    # the terminals of the design, in their order.
    @testset "the data of a reference cover its outline, one region per terminal" begin
        cases = [REFERENCES;
                 [case => include(joinpath(
                      @__DIR__, "..", "references", case, "problem.jl"))
                  for case in ("cable_30kv_630mm2_trefoil",
                     "cable_30kv_na2xs2y_630mm2_trefoil", "cable_132kv_630mm2_flathor",
                     "cable_18kv_1000mm2_trefoil", "cable_380kv_2000mm2_flatver",
                     "cable_220kv_milliken_1x2500_252_trefoil",
                     "cable_640kv_2000mm2_bipole")]]
        for (case, problem) in cases, design in unique(problem.system.designs)

            data = CableData(design)
            @test sum(placed -> area(placed.shape), regions(data)) ≈ area(design.outer) rtol = 1e-9
            @test [placed.source.tag
                   for placed in regions(data)
                   if placed.source.material isa LineCableModels.DataModel.CONDUCTOR] ==
                  [row.name for row in design.terminals]
            @test length(conductors(data)) == length(design.terminals)
            # A region that the data keep has the cross-section of one region of the
            # design, with the material of that region. A dielectric region also has its
            # tag, and a conductor the name of its terminal.
            kept = [(placed, other)
                    for placed in regions(data)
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
        strands(lengths,
            turns) = LineCableModels.DataModel.Strand{Float64}[(; S, material = copper,
                                                                   ℓ, N, g)
                                                               for (S, ℓ, N) in
                                                                   zip(wires, lengths, turns)]
        lumped = LineCableModels.DataModel.equivalent_circuit(
            tube, strands((1.0, 1.0), (0.0, 2.0)))
        # Equal wires share the current. Their resistance is half that of one wire. Their
        # radius is the geometric mean of the radius of one wire and of their distance.
        @test lumped.R ≈ copper.rho / (2π * a^2) rtol = 1e-14
        @test lumped.g ≈ sqrt(g * d) rtol = 1e-13
        @test lumped.alpha ≈ copper.alpha rtol = 1e-14
        @test lumped.turns ≈ 1.0 rtol = 1e-14
        # A wire of twice the length takes a third of the current.
        longer = LineCableModels.DataModel.equivalent_circuit(
            tube, strands((1.0, 2.0), (0.0, 3.0)))
        @test longer.R ≈ copper.rho / (1.5π * a^2) rtol = 1e-14
        @test longer.turns ≈ 1.0 rtol = 1e-14
        # The material gives the tube that resistance and that radius.
        medium = equivalent_material(
            tube, lumped.R, lumped.g, copper.T0, lumped.alpha)
        @test medium.rho ≈ lumped.R * area(tube) rtol = 1e-14
        @test LineCableModels.DataModel.gmr(tube, medium.mu_r) ≈ lumped.g rtol = 1e-12
        @test medium.alpha == lumped.alpha
        @test Region(:tube, tube, lumped.R, lumped.g, copper.T0, lumped.alpha).material ==
              medium
    end

    @testset "one cable declared in several ways has one equivalent" begin
        wires = Repeat(CircularPattern(6; r = 2.0e-3, lay = Helix(LayRatio(12))),
            Region(:wire, Circular(1.0e-3), copper))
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
        equivalents = CableData.(declared)
        @test first(equivalents) isa CableData
        @test all(==(first(equivalents)), equivalents)
        @test allequal(hash.(equivalents))
        # A wire is the core of a cable in a pipe that lies in a pipe. The wire alone has
        # the data of the wire that fills a group of its own. The place of each region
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
            return CableData(build(CableDesign, "nested",
                Enclosure(Region(:outer_fill, Circular(30.0e-3), air),
                    (Placement(10.3e-3, 2.1e-3, 0.7) => inner,
                        Placement(-10.1e-3, -1.3e-3, -1.1) => inner))))
        end
        @test first(nested) == last(nested)
        # The tube of the core, the turns of its current and one layer.
        core = only(conductors(first(equivalents)))
        @test core.r_ex == 3.5e-3
        @test core.turns > 0
        @test length(dielectrics(first(equivalents))) == 1
    end

    @testset "laid cores are longer than the cable by the overlength of their helix" begin
        insulated = Stack(Terminal(:core, Region(:wire, Circular(1.0e-3), copper)),
            Region(:wire_insulation, Offset(0.5e-3), polymer))
        cores = Repeat(CircularPattern(3; r = 6.0e-3), insulated)
        fill = Region(:cores_fill, Circular(7.5e-3), air)
        straight = CableData(build(CableDesign, "cores", Enclosure(fill, cores)))
        for helix in (Helix(LayRatio(12)), Helix(Pitch(0.2); dir = -1))
            laid = CableData(build(CableDesign,
                "cores",
                Enclosure(fill, Repeat(CircularPattern(3; r = 6.0e-3, lay = helix), insulated))))
            ℓ = overlength(helix, 6.0e-3)
            @test ℓ > 1
            @test [row.material.rho for row in conductors(laid)] ≈
                  ℓ .* [row.material.rho for row in conductors(straight)] rtol = 1e-14
            # The helix lies about the axis of the cable and does not turn the current of
            # the cores. Every other value of the data is that of the straight cores.
            @test [row.material.mu_r for row in conductors(laid)] ==
                  [row.material.mu_r for row in conductors(straight)]
            @test [(; row..., material = copper) for row in conductors(laid)] ==
                  [(; row..., material = copper) for row in conductors(straight)]
            @test dielectrics(laid) == dielectrics(straight)
            @test centroid.(laid.members) == centroid.(straight.members)
            # The region of each core has the resistivity of its tube, and each region its
            # cross-section in the straight cable.
            @test [placed.shape for placed in regions(laid)] ==
                  [placed.shape for placed in regions(straight)]
            @test [placed.source.material for placed in regions(laid)[1:2:5]] ==
                  [row.material for row in conductors(laid)]
            @test [placed.source.material for placed in regions(laid)[2:2:6]] ==
                  [placed.source.material for placed in regions(straight)[2:2:6]]
        end
    end

    @testset "dielectrics side by side combine by their fractions of the area" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        semicon = Material(:semicon, 1000.0, 1000.0)
        composite = equivalent_material([polyester, compound], [0.25, 0.75])
        @test composite isa Material{Float64, :insulator}
        @test 1 / composite.rho ≈ 0.25 / 1.0e15 + 0.75 / 1.0e13
        @test composite.eps_r ≈ 0.25 * 3.3 + 0.75 * 2.2
        @test composite.eps_r * composite.tan_delta ≈
              0.25 * 3.3 * 2.0e-3 + 0.75 * 2.2 * 5.0e-4
        @test equivalent_material([polyester, semicon], [0.5, 0.5]) isa
              Material{Float64, :semicon}
        @test equivalent_material([compound], [1.0]) === compound
        # The weighted sums of these fractions give a loss tangent of 0.0004999999999999999.
        @test equivalent_material([compound, compound], [0.3, 0.7]) === compound
    end
end
