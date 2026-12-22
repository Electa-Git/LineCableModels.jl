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

    @testset "a material stands for a conductor of a resistance and a geometric mean radius" begin
        for S in (Circular(3.0e-3), Tubular(1.0e-3, 3.0e-3), Rectangular(10.0e-3, 5.0e-3))
            medium = equivalent_material(S, 2.5e-4, 1.1e-3, 20.0, 0.004)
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
        bore = CablePart(:bore, Circular(0.03 * (1 - 1e-8)), polymer)
        tube = Terminal(:core, CablePart(:tube, Tubular(0.03 * (1 - 1e-8), 0.03), steel))
        design = build(CableDesign, "thin_tube", bore, tube,
            CablePart(:jacket, offset(tube, 1e-3), polymer))
        data = CableData(design)
        # The region of the conductor has the name of its terminal and its own material.
        core = data.regions[2]
        @test core == CablePart(:core, Tubular(0.03 * (1 - 1e-8), 0.03), steel)
        (; r_in, r_ex, material) = only(conductors(data))
        @test (r_in, r_ex) == (0.03 * (1 - 1e-8), 0.03)
        @test material == steel
        wire = build(CableDesign, "wire",
            Terminal(:core, CablePart(:wire, Circular(2e-3, Placement(5e-3, 0)), copper)))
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
        core = Terminal(:core, CablePart(:core, sector, copper))
        insulation = CablePart(:insulation, offset(core, 1.1e-3), polymer)
        tape = CablePart(:tape, offset(insulation, 0.2e-3), copper)
        two = Terminal(:screen, Stack(tape, CablePart(:foil, offset(tape, 0.1e-3), copper)))
        @test_throws "merges the conductive regions of a terminal around a part into an annulus" CableData(
            build(CableDesign, "taped_sector", core, insulation, two,
            CablePart(:jacket, offset(two, 2.0e-3), polymer)))
        # One region of the two thicknesses is the conductor, and the design has its data.
        one = Terminal(:screen, CablePart(:tape, offset(insulation, 0.3e-3), copper))
        screen = CableData(build(CableDesign, "taped_sector", core, insulation, one,
            CablePart(:jacket, offset(one, 2.0e-3), polymer)))
        @test length(conductors(screen)) == 2
    end

    @testset "a terminal over one region that is not round keeps its cross-section" begin
        bar = Terminal(:core, CablePart(:bar, Rectangular(10e-3, 5e-3), copper))
        layer = CablePart(:insulation, offset(bar, 1e-3), polymer)
        screen = Terminal(:screen, CablePart(:screen_tube, offset(layer, 0.2e-3), copper))
        design = build(CableDesign, "bar", bar, layer, screen)
        data = CableData(design)
        core, insulation, tube = data.regions
        @test core == CablePart(:core, Rectangular(10e-3, 5e-3), copper)
        # A layer around the bar has in the data the cross-section that it has in the design.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in design.regions]
        @test [placed.tag for placed in data.regions] == [:core, :insulation, :screen]
        @test tube.material === copper
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, and the fill is no layer.
    @testset "a conductor in a fill that is not round is the outline of the fill" begin
        square = Rectangular(20.0e-3, 20.0e-3)
        strand = Terminal(:core,
            Group(:fill, square, polymer, [CablePart(:wire, Circular(5.0e-3), copper)]))
        design = build(CableDesign, "square", strand,
            CablePart(:insulation, offset(strand, 2.0e-3), polymer))
        core, insulation = CableData(design).regions
        @test core.tag == :core
        @test core.shape == square
        # The square has the resistance and the geometric mean radius of the wire.
        medium = core.material
        @test medium.rho / area(square) ≈ copper.rho / (π * 5.0e-3^2) rtol = 1e-12
        @test gmr(square, medium.mu_r) ≈ gmr(Circular(5.0e-3), 1.0) rtol = 1e-12
        @test medium.alpha ≈ copper.alpha
        @test insulation.tag == :insulation
        @test insulation.shape == last(design.regions).shape
    end

    @testset "a conductor with a tube around it merges into the outline of the tube" begin
        bar = CablePart(:bar, Rectangular(10e-3, 5e-3), copper)
        plated = Terminal(:core, Stack(bar, CablePart(:plating, offset(bar, 0.5e-3), steel)))
        design = build(CableDesign, "plated", plated,
            CablePart(:insulation, offset(plated, 1e-3), polymer))
        # The plating is magnetic and the bar is not, and `CableData` warns of the merge.
        data = @test_logs (
            :warn, r"merges metals of different relative permeability") CableData(design)
        core, insulation = data.regions
        metal = design.regions[1:2]
        outline = core.shape
        @test area(outline) ≈ sum(placed -> area(placed.shape), metal) rtol = 1e-12
        @test area(outline) / core.material.rho ≈
              sum(placed -> area(placed.shape) / placed.material.rho, metal) rtol = 1e-12
        @test insulation.shape == last(design.regions).shape
        # The one material of the conductor has one reference temperature.
        warm = Material(:conductor, 1.7241e-8, 1, 1, 25, 0.00393)
        @test_throws "the materials of the terminal :core must share one reference temperature" CableData(
            build(CableDesign, "warm",
            Terminal(:core, Stack(bar, CablePart(:plating, offset(bar, 0.5e-3), warm)))))
        # The cable that declares the one region of the conductor has the same data.
        cable = build(CableDesign, "plated", Terminal(:core, core),
            CablePart(:insulation, offset(core, 1e-3), polymer))
        @test CableData(cable) == data
    end

    @testset "the strands of a terminal associate in parallel" begin
        courses = [helical.(
                       repeat(CablePart(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        strand = Terminal(:core,
            Group(:core_fill, Circular(7.5e-3), air,
                [CablePart(:core_centre, Circular(1.5e-3), copper); courses...]))
        design = build(CableDesign, "stranded", strand,
            CablePart(:insulation, offset(strand, 3.0e-3), polymer))
        region = first(CableData(design).regions)
        @test region.tag == :core
        @test r_in(region.shape) == 0
        @test r_ex(region.shape) ≈ 7.5e-3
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
        arcs = [helical.(
                    repeat(CablePart(:segment_wires, Circular(a), copper),
                        CircularPattern(n; r, start_angle = -φ, span = 2φ)), LayRatio(14), r)
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(:segment_fill, wedge, air, [arcs[1]; arcs[2]])
        strand = Terminal(:core,
            Group(:core_fill, Circular(7.9e-3), paper,
                [center; repeat(segment, CircularPattern(6; r = 0))]))
        design = build(CableDesign, "milliken", strand,
            CablePart(:insulation, offset(strand, 10.0e-3), polymer))
        @test [(row.name, length(row.regions)) for row in design.terminals] == [(:core, 37)]
        data = CableData(design)
        region = first(data.regions)
        @test region.shape == Circular(7.9e-3)
        # The 7 wires of the center come first, then the 5 wires of each segment. Equal
        # wires have conductances in the inverse ratio of their overlengths.
        wires = [placed.shape for placed in design.regions if placed.material === copper]
        members = [[1:7]; [(8 + 5k):(12 + 5k) for k in 0:5]]
        G = [1; fill(inv(hypot(1, π / 12)), 6); fill(inv(hypot(1, π / 14)), 30)]
        R = copper.rho / (π * a^2 * sum(G))
        @test region.material.rho / area(region.shape) ≈ R rtol = 1e-12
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
        @test log(gmr(region.shape, region.material.mu_r)) ≈ log_g rtol = 1e-12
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
        rod = Terminal(:core,
            CablePart(:core, Circular(7.9e-3),
                equivalent_material(Circular(7.9e-3), R, exp(log_g), 20, copper.alpha)))
        solid = build(CableDesign, "solid", rod,
            CablePart(:insulation, offset(rod, 10.0e-3), polymer))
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
        around = repeat(member, CircularPattern(6, boundary(member), boundary(member)))
        ℓ_s, ℓ_r = hypot(1, π / 12), hypot(1, π / 14)
        N_s, N_r = inv(2 * 2a * 12), inv(2 * 6a * 14)
        # Each case gives the members around the axis. Then come the overlengths and the
        # turns of the wires, for the member on the axis and for a member around it.
        for (course, lengths, turns) in (
            (helical.(around, LayRatio(14), 6a),
                [1; fill(ℓ_s, 6); ℓ_r; fill(ℓ_s * ℓ_r, 6)], [0; fill(N_s, 6); fill(N_r, 7)]),
            (around, [1; fill(ℓ_s, 6); 1; fill(ℓ_s, 6)], [0; fill(N_s, 6); zeros(7)]))
            strand = Terminal(:core, Group(:rope_fill, Circular(9a), air, [member; course]))
            design = build(CableDesign, "rope", strand,
                CablePart(:insulation, offset(strand, 4.0e-3), polymer))
            @test [(row.name, length(row.regions)) for row in design.terminals] ==
                  [(:core, 49)]
            data = CableData(design)
            region = first(data.regions)
            @test [r_in(region.shape), r_ex(region.shape)] ≈ [0, 9a]
            # The 7 wires of the member on the axis come first, then the 7 of each member
            # around it.
            wires = [placed.shape
                     for placed in design.regions if placed.material === copper]
            G = inv.([lengths[1:7]; repeat(lengths[8:14], 6)])
            @test region.material.rho / area(region.shape) ≈
                  copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
            w = G ./ sum(G)
            log_g = sum(w[i] * w[j] *
                        log(i == j ? gmr(wires[i], 1.0) :
                            abs(centroid(wires[i]) - centroid(wires[j])))
            for i in eachindex(wires), j in eachindex(wires))
            @test log(gmr(region.shape, region.material.mu_r)) ≈ log_g rtol = 1e-12
            N = [turns[1:7]; repeat(turns[8:14], 6)]
            r = [abs(centroid(wire)) for wire in wires]
            conductor = only(conductors(data))
            @test conductor.turns ≈ sum(w .* N) rtol = 1e-12
            @test conductor.flux ≈ sum(w .* N .* r .^ 2) rtol = 1e-12
            @test conductor.linkage ≈ linked(w, N, r) rtol = 1e-12
        end
    end

    # The segments of a Milliken core follow one lay about its axis. A segment laid at the
    # radius of the centroid of its wedge gives that helix to each of its wires.
    @testset "the wires of a segment laid up take the helix of the segment" begin
        a = 1.0e-3
        arcs = [repeat(CablePart(:segment_wires, Circular(a), copper),
                    CircularPattern(n; r, start_angle = -φ, span = 2φ))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Group(:segment_fill, wedge, air, [arcs[1]; arcs[2]])
        strand = Terminal(:core,
            Group(:core_fill, Circular(7.9e-3), air,
                [CablePart(:center, Circular(3.0e-3), copper);
                 helical.(repeat(segment, CircularPattern(6; r = 0)), LayRatio(14),
                     abs(centroid(wedge)))]))
        design = build(CableDesign, "segments", strand,
            CablePart(:insulation, offset(strand, 10.0e-3), polymer))
        data = CableData(design)
        region = first(data.regions)
        # The center is one wire of 3 mm, straight on the axis. Each of the 30 wires of the
        # segments is longer by the overlength of the lay.
        G = [9; fill(inv(hypot(1, π / 14)), 30)]
        @test region.material.rho / area(region.shape) ≈
              copper.rho / (π * a^2 * sum(G)) rtol = 1e-12
        N = sum(G[2:end]) / sum(G) * inv(2 * abs(centroid(wedge)) * 14)
        @test only(conductors(data)).turns ≈ N rtol = 1e-12
    end

    @testset "a terminal is the parts of one conductor, with its layers beside it" begin
        bar = CablePart(:bar, Rectangular(10e-3, 5e-3), copper)
        layer = CablePart(:insulation, offset(bar, 1e-3), polymer)
        alone = build(CableDesign, "cable", Terminal(:core, bar), layer)
        @test [(row.name, row.regions) for row in alone.terminals] == [(:core, [1])]
        @test [nameof(typeof(item)) for item in alone.tree.items] == [:Terminal, :CablePart]
        @test alone.tree.items[1].part === alone.regions[1]
        # A dielectric layer stands beside the terminal. A terminal refuses a stack with a
        # dielectric part, and a terminal inside it.
        @test_throws "the terminal :core contains a dielectric part of its stack" Terminal(
            :core, Stack(bar, layer))
        @test_throws "the terminal :core contains the terminal :bar" Terminal(
            :core, Terminal(:bar, bar))
        @test_throws "the terminal :core contains the terminal :bar" Terminal(
            :core, Stack(Terminal(:bar, bar), layer))
        # A stack inside a stack gives its parts in their order.
        @test build(CableDesign, "cable", Stack(Terminal(:core, bar)), Stack(layer)).tree ==
              alone.tree
        # One region with all the metal of its terminal is the region of its conductor,
        # under the name of the terminal. A stack of that one region has the same data.
        @test first(CableData(alone).regions) == CablePart(:core, bar.shape, copper)
        @test CableData(build(CableDesign, "cable", Terminal(:core, Stack(bar)), layer)) ==
              CableData(alone)
        # A group of one wire that fills its container is that wire in the data. A wire
        # inside a wider container is the circle of the container, with the resistance of
        # the wire.
        wire = CablePart(:wire, Circular(5e-3), copper)
        filling = build(CableDesign, "filling",
            Terminal(:core, Group(:fill, Circular(5e-3), polymer, [wire])))
        @test only(CableData(filling).regions) == CablePart(:core, Circular(5e-3), copper)
        grouped = build(CableDesign, "grouped",
            Terminal(:core, Group(:fill, Circular(6e-3), polymer, [wire])))
        conductor = only(CableData(grouped).regions)
        @test conductor.shape == Circular(6e-3)
        @test conductor.material.rho / 6e-3^2 ≈ copper.rho / 5e-3^2 rtol = 1e-12
        # One region that fills a container other than a circle is that region in the
        # data too.
        for shape in
            (LineCableModels.SectorShaped(0, 10e-3, 2π / 3, 1e-3, 1.5e-3, Placement(0, 0)),
            Rectangular(10e-3, 5e-3), LineCableModels.Elliptic(6e-3, 4e-3))
            core = CablePart(:core, shape, copper)
            filled = build(CableDesign, "filled",
                Terminal(:core, Group(:fill, shape, polymer, [core])))
            @test only(CableData(filled).regions) == core
        end
        single = build(CableDesign, "single",
            Terminal(:core,
                stranded(copper; shape = Circular(5e-3), n = (1,), lay = LayRatio(12),
                    boundary = Circular(5e-3))))
        @test only(CableData(single).regions) == CablePart(:core, Circular(5e-3), copper)
        # A tube around a filler. The filler stands before the terminal of the tube, and a
        # terminal refuses it in its stack.
        bore = CablePart(:duct, Circular(5e-3), polymer)
        tube = CablePart(:tube, offset(bore, 5e-3), copper)
        @test_throws "the terminal :core contains a dielectric part of its stack" Terminal(
            :core, Stack(bore, tube))
        hollow = CableData(build(CableDesign, "cable", bore, Terminal(:core, tube),
            CablePart(:insulation, offset(tube, 1e-3), polymer)))
        @test [placed.tag for placed in hollow.regions] == [:duct, :core, :insulation]
        @test [(row.r_in, row.r_ex) for row in conductors(hollow)] == [(5e-3, 10e-3)]
        # A conductor that one region and its lay declare has the turns of its helix, here
        # at its outer radius.
        rod = Terminal(:core,
            helical(CablePart(:core, Circular(5e-3), copper), Pitch(0.2), 5e-3))
        laid = build(CableDesign, "cable", rod,
            CablePart(:insulation, offset(rod, 1e-3), polymer))
        (; turns, flux, linkage) = only(conductors(CableData(laid)))
        @test [turns, flux, linkage] ≈ [1 / 0.2, 5e-3^2 / 0.2, 5e-3^2 / 0.2^2] rtol = 1e-12
        # A screen around the insulation of the bar has in the data the cross-section that
        # it has in the design.
        screen = Terminal(:screen, CablePart(:screen, offset(layer, 0.2e-3), copper))
        screened = build(CableDesign, "cable", Terminal(:core, bar), layer, screen,
            CablePart(:jacket, offset(screen, 2e-3), polymer))
        @test CableData(screened).regions[3].shape == screened.regions[3].shape
        # The conductive parts of a terminal that follow one another are one conductor.
        plated = Terminal(:core, Stack(bar, CablePart(:sheath, offset(bar, 1e-3), copper)))
        joined = build(CableDesign, "cable", plated,
            CablePart(:insulation, offset(plated, 1e-3), polymer))
        @test first(joined.tree.items).part isa Stack
        @test [(row.name, row.regions) for row in joined.terminals] == [(:core, [1, 2])]
        # Conductors with a dielectric between them are a terminal on each side of it. Two
        # terminals of one name are two rows of the table, and the coaxial reduction
        # refuses them.
        apart = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:core, CablePart(:sheath, offset(layer, 1e-3), copper)))
        @test [(row.name, row.regions) for row in apart.terminals] ==
              [(:core, [1]), (:core, [3])]
        @test_throws "a terminal is declared in two parts of one stack, whose terminals are [:core, :core]" CableData(apart)
    end

    @testset "a stack declares the conductor of a terminal in one part" begin
        bore = CablePart(:bore, Circular(2e-3), polymer)
        tape = CablePart(:sheath_tape, Tubular(2e-3, 2.2e-3), copper)
        tube = CablePart(:sheath_tube, offset(tape, 1e-3), copper)
        twice = build(CableDesign, "twice", bore, Terminal(:sheath, tape),
            Terminal(:sheath, tube))
        @test_throws ArgumentError CableData(twice)
        once = build(CableDesign, "once", bore, Terminal(:sheath, Stack(tape, tube)))
        filler, sheath = CableData(once).regions
        @test sheath.tag == :sheath
        @test [r_in(sheath.shape), r_ex(sheath.shape)] ≈ [2e-3, 3.2e-3]
    end

    # Metal of two terminals in contact is one node of the circuit. Wires of radius 1 mm
    # lie at 2 mm from the center, in a container of 3 mm or of 3.5 mm. The conductor is the
    # circle of its container, and a screen on the container is in contact with it.
    @testset "two terminals of a stack lie apart" begin
        contact = "the terminals :core and :screen are in contact with no dielectric between them"
        wire = Terminal(:core, CablePart(:core, Circular(10.0e-3), copper))
        @test_throws contact CableData(build(CableDesign, "tubes", wire,
            Terminal(:screen, CablePart(:screen, offset(wire, 1.0e-3), copper))))
        gap = CablePart(:film, offset(wire, 0.0), polymer)
        @test_throws contact CableData(build(CableDesign, "no_thickness", wire, gap,
            Terminal(:screen, CablePart(:screen, offset(gap, 1.0e-3), copper))))
        layer = CablePart(:film, offset(wire, 1.0e-6), polymer)
        film = CableData(build(CableDesign, "film", wire, layer,
            Terminal(:screen, CablePart(:screen, offset(layer, 1.0e-3), copper))))
        @test [placed.tag for placed in film.regions] == [:core, :film, :screen]
        @test length(conductors(film)) == 2
        strands = [CablePart(:center, Circular(1.0e-3), copper);
                   repeat(CablePart(:wire, Circular(1.0e-3), copper),
                       CircularPattern(6; r = 2.0e-3))]
        reached = Terminal(:core, Group(:core_fill, Circular(3.0e-3), air, strands))
        @test_throws contact CableData(build(CableDesign, "reached", reached,
            Terminal(:screen, CablePart(:screen, offset(reached, 1.0e-3), copper))))
        short = Terminal(:core, Group(:core_fill, Circular(3.5e-3), air, strands))
        @test_throws contact CableData(build(CableDesign, "short", short,
            Terminal(:screen, CablePart(:screen, offset(short, 1.0e-3), copper))))
        sector = Terminal(:core,
            CablePart(:core,
                LineCableModels.SectorShaped(
                    0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)),
                copper))
        @test_throws contact CableData(build(CableDesign, "sector", sector,
            Terminal(:screen, CablePart(:screen, offset(sector, 1.0e-3), copper))))
        insulation = CablePart(:insulation, offset(sector, 1.0e-3), polymer)
        @test length(CableData(build(CableDesign, "insulated_sector", sector, insulation,
            Terminal(:screen, CablePart(:screen, offset(insulation, 1.0e-3), copper)))).regions) ==
              3
    end

    @testset "a stack is empty when each of its parts has no width" begin
        film = CablePart(:film, offset(Circular(2.0e-3), 0.0), polymer)
        @test isempty(Stack(film, CablePart(:tape, Tubular(2.0e-3, 2.0e-3), polymer)))
        @test !isempty(Stack(film, CablePart(:tape, offset(film, 1.0e-6), polymer)))
    end

    @testset "a terminal is empty when its part has no width" begin
        @test isempty(
            Terminal(:screen, CablePart(:screen, offset(Circular(1.0e-3), 0.0), copper)))
        design = build(CableDesign, "wire",
            Terminal(:core, CablePart(:core, Circular(1.0e-3), copper)))
        @test !isempty(only(design.tree.items))
    end

    @testset "the data of a stack have the tubes of its terminals and their layers" begin
        lay = LayRatio(12)
        courses = [helical.(
                       repeat(CablePart(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), lay, 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        strands = [CablePart(:core_centre, Circular(1.5e-3), copper); courses...]
        loose = Terminal(:core, Group(:core_fill, Circular(8.0e-3), air, strands))
        layer = CablePart(:insulation, offset(loose, 3.0e-3), polymer)
        tube = Terminal(:sheath, CablePart(:sheath, offset(layer, 1.0e-3), copper))
        design = build(CableDesign, "loose", loose, layer, tube,
            CablePart(:jacket, offset(tube, 2.0e-3), polymer))
        data = CableData(design)
        core, insulation, sheath, jacket = data.regions
        @test [placed.tag for placed in data.regions] ==
              [:core, :insulation, :sheath, :jacket]
        # The wires end 0.5 mm inside the container of their fill. The conductor is the
        # circle of the container, and the insulation is its annulus.
        @test core.shape == Circular(8.0e-3)
        @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [8.0e-3, 11.0e-3]
        # The current of the core has the turns of its two courses, weighed by their
        # conductances. The layers of the interval have the materials of their declarations.
        radii = [3.0e-3, 6.0e-3]
        G = [1; fill(inv(overlength(lay, radii[1])), 6);
             fill(inv(overlength(lay, radii[2])), 12)]
        turns = [0; fill(inv(pitch(lay, radii[1])), 6); fill(inv(pitch(lay, radii[2])), 12)]
        w, r = G ./ sum(G), [0; fill(radii[1], 6); fill(radii[2], 12)]
        @test conductors(data)[1].turns ≈ sum(w .* turns) rtol = 1e-12
        @test conductors(data)[1].flux ≈ sum(w .* turns .* r .^ 2) rtol = 1e-12
        @test conductors(data)[1].linkage ≈ linked(w, turns, r) rtol = 1e-12
        @test insulation.material === polymer
        # A tube of one annulus has no turns.
        @test iszero(conductors(data)[2].turns) && iszero(conductors(data)[2].linkage)
        @test sheath.material === copper
        @test jacket.material === polymer

        tight = Terminal(:core, Group(:core_fill, Circular(7.5e-3), air, strands))
        reached = build(CableDesign, "reached", tight,
            CablePart(:insulation, offset(tight, 3.0e-3), polymer))
        # Wires that reach the container of their group give the same two parts.
        core, insulation = CableData(reached).regions
        @test core.shape == Circular(7.5e-3)

        wire = Terminal(:core, CablePart(:wire, Circular(2e-3), copper))
        inner = CablePart(:insulation, offset(wire, 1e-3), polymer)
        nested = build(CableDesign, "nested", Stack(wire, inner),
            CablePart(:jacket, offset(inner, 1e-3), polymer))
        @test length(CableData(nested).regions) == 3
    end

    @testset "a tape and its fill are one layer of the composite material" begin
        polyester = material(kind = :insulator, rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3)
        compound = material(kind = :insulator, rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4)
        wire = Terminal(:core, CablePart(:core, Circular(10.0e-3), copper))
        wrap = tape(wire, polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10),
            fill = compound)
        design = build(CableDesign, "open_tape", wire, wrap,
            CablePart(:insulation, offset(wrap, 1.0e-3), polymer))
        data = CableData(design)
        core, layer, insulation = data.regions
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        medium = layer.material
        @test layer.tag == :tape_fill
        @test medium isa Material{Float64, :insulator}
        @test [r_in(layer.shape), r_ex(layer.shape)] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / medium.rho ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test medium.eps_r ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test medium.eps_r * medium.tan_delta ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        @test insulation.material === polymer
        # The composite is the material of the first layer of the interval of the core.
        @test first(dielectrics(data)).material == medium
    end

    @testset "the group of a terminal gives its conductor the outline of its container" begin
        # A core in a fill is the circle of the fill, with the resistance of the core.
        strand = Terminal(:core,
            Group(:core_fill, Circular(16.0e-3), polymer,
                [CablePart(:core, Circular(10.0e-3), copper)]))
        layer = CablePart(:insulation, offset(strand, 4.0e-3), polymer)
        filled = build(CableDesign, "filled", strand, layer,
            Terminal(:screen, CablePart(:screen, offset(layer, 1.0e-3), copper)))
        core, insulation, screen = CableData(filled).regions
        @test core.tag == :core
        @test core.shape == Circular(16.0e-3)
        @test core.material.rho / 16.0e-3^2 ≈ copper.rho / 10.0e-3^2 rtol = 1e-12
        @test screen.shape == Tubular(20.0e-3, 21.0e-3)
        # A fill around a rod and the wires of a terminal gives a tube from the axis.
        courses = [helical.(
                       repeat(CablePart(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        hollow = Terminal(:core,
            Group(:core_fill, Circular(7.5e-3), air,
                [CablePart(:rod, Circular(1.5e-3), polymer); courses...]))
        rod = build(CableDesign, "rod", hollow,
            CablePart(:insulation, offset(hollow, 3.0e-3), polymer))
        tube, insulation = CableData(rod).regions
        @test tube.tag == :core
        @test [r_in(tube.shape), r_ex(tube.shape)] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.rho * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test tube.material.rho / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    @testset "foreach visits the regions of a part from the inside out" begin
        core = Terminal(:core, CablePart(:core, Circular(24.5e-3), copper))
        design = build(CableDesign, "armoured", core,
            Terminal(:armour,
                Group(:armour_fill, offset(core, 4.0e-3), air,
                    repeat(CablePart(:armour_wires, Circular(2.0e-3), steel),
                        CircularPattern(40; r = 26.5e-3)))))
        tags, areas = Symbol[], Float64[]
        foreach(design.tree) do placed
            push!(tags, placed.tag)
            push!(areas, area(placed.shape))
        end
        @test tags == [placed.tag for placed in design.regions]
        @test sum(areas) ≈ area(design.outer)
    end

    # The pipe-type cable places each of its cores in its filler. The laid cores are the
    # copies of one core, each on its helix, and the duct bank the copies of one duct. The
    # packed strand lies in the fill of its conductor.
    @testset "foreach visits the regions of a design in the order of its regions" begin
        pipe = first(Dict(REFERENCES)["three_cores_steel_pipe"].system.designs)
        wire = Terminal(:core, CablePart(:wire, Circular(1.0e-3), copper))
        insulated = Stack(wire, CablePart(:wire_insulation, offset(wire, 0.5e-3), polymer))
        laid = build(CableDesign, "laid_cores",
            Enclosure(:cores_fill, Circular(7.5e-3), air,
                helical.(repeat(insulated, CircularPattern(3; r = 6.0e-3)), LayRatio(12), 6.0e-3)))
        hole = Enclosure(:hole, Circular(0.05), air,
            [Terminal(:core, CablePart(:core, Circular(0.01), copper))])
        bank = build(CableDesign, "bank",
            Enclosure(:bank, Rectangular(0.3, 0.2), polymer, repeat(hole, LinearPattern(2, 0.12))))
        centre = CablePart(:centre, Circular(0.95e-3), copper)
        strand = CablePart(:wires, Circular(0.85e-3), copper)
        course = helical.(
            repeat(strand, CircularPattern(6, centre.shape, strand.shape)), LayRatio(12),
            centre.shape.r + strand.shape.r)
        container = Rectangular(6.0e-3, 4.6e-3)
        packed = build(CableDesign, "packed",
            Terminal(:core,
                Group(:core_fill, container, air, pack(
                    Circular, container, [centre;
                                          course]))))
        for design in (pipe, laid, bank, packed)
            tags = Symbol[]
            foreach(placed -> push!(tags, placed.tag), design.tree)
            @test tags == [placed.tag for placed in design.regions]
        end
    end

    # Two half layers side by side on a tube are no pile, in which each part lies around
    # the part before it. In a fill of their annulus they are one layer, and `CableData`
    # forms no tube from a dielectric group in another container.
    @testset "a layer that is no annulus is refused" begin
        bore = CablePart(:bore, Circular(1e-3), polymer)
        tube = Terminal(:core, CablePart(:tube, Tubular(1e-3, 2e-3), copper))
        half = Rectangular(2.5π * 1e-3, 1e-3)
        halves = repeat(CablePart(:insulation, half, polymer),
            CircularPattern(2, boundary(tube), half))
        @test_throws DomainError build(CableDesign, "tube_split_dielectric", bore, tube,
            halves...)
        layer = Group(:insulation_fill, offset(tube, 1e-3), air, halves)
        split = CableData(build(CableDesign, "tube_split_dielectric", bore, tube, layer))
        @test [(placed.tag, placed.shape) for placed in split.regions] ==
              [(:bore, Circular(1e-3)), (:core, Tubular(1e-3, 2e-3)),
            (:insulation_fill, Tubular(2e-3, 3e-3))]
        pad = Group(:pad, Rectangular(4e-3, 4e-3), polymer,
            [CablePart(:rod, Circular(1e-3), air)])
        @test_throws "CableData forms a dielectric tube from a region or from a group in a circle or an annulus" CableData(
            build(CableDesign, "pad", pad))
    end

    @testset "a group about a center lies about that center in the data" begin
        at = Placement(30e-3, 0)
        strand = Terminal(:core,
            Group(:core_fill, Circular(16.0e-3, at), polymer,
                [CablePart(:core, Circular(10.0e-3, at), copper)]))
        design = build(CableDesign, "aside", strand,
            CablePart(:jacket, offset(strand, 2.0e-3), polymer))
        core, jacket = CableData(design).regions
        @test core.shape == Circular(16.0e-3, at)
        @test jacket == CablePart(:jacket, Tubular(16.0e-3, 16.0e-3 + 2.0e-3, at), polymer)
    end

    @testset "the wires of a strand that cross their container take pressed outlines" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        strand = Terminal(:core,
            stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                boundary = sector, fill = air, packing = PowerDiagram()))
        design = build(CableDesign, "sector", strand,
            CablePart(:insulation, offset(strand, 1.1e-3), polymer))
        wires = [placed.shape for placed in design.regions if placed.material === aluminum]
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
        region = first(CableData(design).regions)
        @test region.shape == sector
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
        @test gmr(region.shape, region.material.mu_r) ≈ g rtol = 1e-9

        # The round strand lies in the circle around it. In a smaller circle its wires
        # find no round places, and a group refuses the wires that cross it as they are
        # declared. Pressed, the strand lies in that circle about its center.
        function seven(R; kw...)
            core = Terminal(:core,
                stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                    boundary = Circular(R), fill = air, kw...))
            return build(CableDesign, "seven", core,
                CablePart(:insulation, offset(core, 1.0e-3), polymer))
        end
        @test seven(3a) isa CableDesign
        @test_throws "the wires [:stranded] take no places in their container" seven(2.8a)
        wire = CablePart(:stranded, Circular(a), copper)
        @test_throws "a region inside :stranded_fill must lie within its container" Group(
            :stranded_fill, Circular(2.8a), air,
            [wire; repeat(wire, CircularPattern(6, wire.shape, wire.shape))])
        pressed = [placed.shape
                   for placed in seven(2.8a; packing = PowerDiagram()).regions[1:7]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), pressed)
        @test abs(centroid(pressed[1])) <= 1e-9
        @test all(abs(centroid(pressed[k])) ≈ abs(centroid(pressed[2]))
        for k in 3:7)
        # Wires of more area than their container do not fit in it. Wires of the area of
        # their container leave their fill no area, and do not fit either.
        @test_throws DomainError seven(2.5a; packing = PowerDiagram())
        @test_throws DomainError seven(sqrt(7) * a; packing = PowerDiagram())
        # A container of 0.1 % more area than the wires presses them.
        tight = [placed.shape
                 for placed in
                     seven(sqrt(7 / 0.999) * a; packing = PowerDiagram()).regions[1:7]]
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
        μ = [first(CableData(design).regions).material.mu_r for design in (round, pressed)]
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
        # the wires.
        L = LineCableModels.DataModel.Polygonal([
            (0.0, 0.0), (12.0e-3, 0.0), (12.0e-3, 3.0e-3),
            (3.0e-3, 3.0e-3), (3.0e-3, 12.0e-3), (0.0, 12.0e-3)])
        @test_throws "the wires [:stranded] take no pressed outlines in their container" build(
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
        centre = CablePart(:centre, Circular(0.8e-3), copper)
        wire = CablePart(:wires, Circular(0.6e-3), copper)
        # Each course lies on the part inside it.
        inner = helical.(
            repeat(wire, CircularPattern(6, centre.shape, wire.shape)), LayRatio(12),
            centre.shape.r + wire.shape.r)
        outer = helical.(
            repeat(wire, CircularPattern(12, Circular(2.0e-3), wire.shape)), LayRatio(12),
            2.0e-3 + wire.shape.r)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(:core_fill, container, air,
                    pack(PowerDiagram(), container, [centre; inner; outer]))))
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

    @testset "a central wire that is a region of its own is pressed with its course" begin
        a = 1.0e-3
        centre = CablePart(:centre, Circular(a), copper)
        course = helical.(
            repeat(CablePart(:wires, Circular(a), copper),
                CircularPattern(6, centre.shape, Circular(a))), LayRatio(12), 2a)
        circle = Circular(2.9a)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Group(:core_fill, circle, air,
                    pack(PowerDiagram(), circle, [centre; course]))))
        @test all(placed -> isapprox(area(placed.shape), π * a^2; rtol = 1e-7),
            design.regions[1:7])
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(CableData(design).regions)
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(circle) ≈
              copper.rho / (π * a^2 * (1 + 6 / ℓ)) rtol = 1e-7
        # A course of one copy with no part inside it is the wire on the center.
        @test repeat(centre, CircularPattern(1, centre.shape)) == [centre]
        # A sector does not contain the central wire where its declaration places it. The
        # wire is pressed with the course. The strand that the builder declares, whose
        # central wire is a course of one copy, has the same pressed wires.
        sector = LineCableModels.SectorShaped(0, 8.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        own,
        built = map((
            Group(:core_fill, sector, air, pack(PowerDiagram(), sector, [centre; course])),
            stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                boundary = sector, fill = air, packing = PowerDiagram()))) do strand
            pressed = build(CableDesign, "pressed", Terminal(:core, strand))
            [placed.shape for placed in pressed.regions[1:7]]
        end
        @test all(isapprox(area(wire), π * a^2; rtol = 1e-7) for wire in own)
        @test all(abs(centroid(u) - centroid(v)) <= 1e-9
        for (u, v) in zip(own, built))
    end

    @testset "a group refuses parts that cross its container" begin
        @test_throws "a region inside :pipe_fill must lie within its container" Group(
            :pipe_fill, Circular(10.5e-3), air,
            repeat(CablePart(:wires, Circular(5.0e-3), copper), CircularPattern(3; r = 6.0e-3)))
    end

    @testset "a compaction presses round wires alone" begin
        bars = repeat(CablePart(:bars, Rectangular(2.0e-3, 1.0e-3), copper),
            CircularPattern(3; r = 3.0e-3))
        @test_throws "a compaction presses round wires" pack(
            PowerDiagram(), Circular(3.2e-3), bars)
    end

    @testset "the round wires of a strand that cross their container take places in it" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        strand = Terminal(:core,
            stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                boundary = sector, fill = air))
        design = build(CableDesign, "sector", strand,
            CablePart(:insulation, offset(strand, 1.1e-3), polymer))
        wires = [placed.shape for placed in design.regions if placed.material === aluminum]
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
        region = first(CableData(design).regions)
        @test region.shape == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.rho / area(sector) ≈ aluminum.rho / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-9
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Disks apart lie at the distance of their centers.
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * log(abs(wires[j].at(0) - wires[i].at(0)))
        for i in 1:19 for j in (i + 1):19))
        @test gmr(region.shape, region.material.mu_r) ≈ g rtol = 1e-9
        # A group refuses the same wires as the round strand declares them.
        wire = CablePart(:stranded, Circular(a), aluminum)
        @test_throws "a region inside :stranded_fill must lie within its container" Group(
            :stranded_fill, sector, air,
            [wire; repeat(wire, CircularPattern(6; r = 2a));
             repeat(wire, CircularPattern(12; r = 4a))])
    end

    @testset "wires that lie within their container keep their places in a packing" begin
        container = Circular(10.5e-3)
        wire = CablePart(:stranded, Circular(1.5e-3), copper)
        courses = [helical.(repeat(wire, CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        round = [wire; courses...]
        @test pack(Circular, container, round) == round
        # The strand that the builder packs and the group of the wires as they are declared
        # are one cable.
        packed,
        declared = map((
            stranded(copper; shape = Circular(1.5e-3), n = (1, 6, 12, 18),
                lay = LayRatio(12), boundary = container, fill = air),
            Group(:stranded_fill, container, air, round))) do strand
            core = Terminal(:core, strand)
            return build(CableDesign, "strand", core,
                CablePart(:insulation, offset(core, 1.0e-3), polymer))
        end
        @test [centroid(placed.shape) for placed in packed.regions] ≈
              [centroid(placed.shape) for placed in declared.regions]
        for (a, b) in zip(CableData(packed).tubes, CableData(declared).tubes)
            @test all(a[k] ≈ b[k] for k in (:r_in, :r_ex, :turns, :flux, :linkage))
            @test a.material.rho ≈ b.material.rho && a.material.mu_r ≈ b.material.mu_r
        end
    end

    # A copy is placed by a pattern or at its coordinates, and a conductor is named before or
    # after it is moved or laid. The data are those of the cable, whatever the order.
    @testset "a conductor has one result, however it is declared" begin
        a = 1.5e-3
        tube(design) = only(conductors(CableData(design)))
        numbers(x) = [x.r_in, x.r_ex, x.turns, x.flux, x.linkage, x.material.rho,
            x.material.mu_r]
        same(x, y) = all(isapprox.(numbers(x), numbers(y); rtol = 1e-12))
        strand = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a), fill = air)
        pattern = CircularPattern(6, boundary(strand), boundary(strand))
        places = LineCableModels.placements(pattern, boundary(strand))
        function rope(course)
            core = Terminal(:core, Group(:rope_fill, Circular(9a), air, [strand; course]))
            return build(CableDesign, "rope", core,
                CablePart(:insulation, offset(core, 4.0e-3), polymer))
        end
        lay(course) = helical.(course, LayRatio(14), pattern.r)
        repeated = repeat(strand, pattern)
        placed = [LineCableModels.resolve(at, strand) for at in places]
        # The lay of a member off the axis of the rope gives the rope no turns: the center
        # strand alone turns the current of a rope whose members lie straight.
        @test same(tube(rope(repeated)), tube(rope(placed)))
        @test same(tube(rope(lay(repeated))), tube(rope(lay(placed))))
        alone = tube(build(CableDesign, "strand", Terminal(:core, strand),
            CablePart(:insulation, offset(strand, 4.0e-3), polymer)))
        @test tube(rope(repeated)).turns ≈ alone.turns / 7 rtol = 1e-12
        # A core moved off the axis of its cable, and laid about it, has its own turns.
        at = Placement(6a, 0.0, 0.3)
        for core in (LineCableModels.resolve(at, Terminal(:core, strand)),
            Terminal(:core, LineCableModels.resolve(at, strand)),
            Terminal(:core, only(repeat(strand, CircularPattern(1; r = 6a)))))
            for part in (core, helical(core, 1.0, 3.0))
                duct = build(CableDesign, "duct",
                    Enclosure(:duct, Circular(12a), polymer, [part]))
                @test tube(duct).turns ≈ alone.turns rtol = 1e-12
                @test tube(duct).linkage ≈ alone.linkage rtol = 1e-12
            end
        end
        # A screen of wires is laid and then named, or named and then laid.
        wires = Group(:screen_fill, Tubular(10.0e-3, 12.0e-3), air,
            repeat(CablePart(:wire, Circular(1.0e-3), copper), CircularPattern(20; r = 11.0e-3)))
        screened(screen) = build(CableDesign, "screened",
            CablePart(:insulation, Circular(10.0e-3), polymer), screen,
            CablePart(:jacket, offset(screen, 2.0e-3), polymer))
        laid = tube(screened(Terminal(:screen, helical(wires, LayRatio(12), 11.0e-3))))
        @test same(laid, tube(screened(helical(Terminal(:screen, wires), LayRatio(12), 11.0e-3))))
        @test laid.turns ≈ inv(2 * 12 * 11.0e-3) rtol = 1e-12
        # A strand turns about the centroid of its container, where that is not the origin.
        beside = Circular(3.6a, Placement(0.4a, 0.0))
        wire = CablePart(:wire, Circular(a), copper)
        course = helical.(repeat(wire, CircularPattern(6; r = 2a)), LayRatio(12), 2a)
        inside = pack(Circular, beside, [wire; course])
        @test all(wire -> all(helix -> first(helix) == 0.4a, wire.helices), inside)
        @test tube(build(CableDesign, "beside", Terminal(:core,
            Group(:fill, beside, air, inside)))).turns ≈ alone.turns rtol = 1e-12
    end

    @testset "a packing places wires of two radii, and regions beside their courses" begin
        container = Rectangular(6.0e-3, 4.6e-3)
        centre = CablePart(:centre, Circular(0.95e-3), copper)
        strand = CablePart(:wires, Circular(0.85e-3), copper)
        course = helical.(
            repeat(strand, CircularPattern(6, centre.shape, strand.shape)), LayRatio(12),
            centre.shape.r + strand.shape.r)
        design = build(CableDesign, "packed",
            Terminal(:core,
                Group(:core_fill, container, air, pack(
                    Circular, container, [centre;
                                          course]))))
        wires = [placed.shape for placed in design.regions[1:7]]
        @test [wire.r for wire in wires] == [0.95e-3; fill(0.85e-3, 6)]
        @test all(wire -> wire ⊆ container, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >=
                  wires[i].r + wires[j].r
        for i in 1:7 for j in (i + 1):7)
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(CableData(design).regions)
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
        # The refusal of a strand gives that reason with the tag of its wires.
        ring = LineCableModels.SectorShaped(10.0e-3, 12.0e-3, π / 2, 0, 0, Placement(0, 0))
        @test_throws "the centroid of the container lies outside it" LineCableModels.DataModel.pack(
            Contour(ring), wires[1:7])
        @test_throws "the wires [:stranded] take no places in their container: the centroid" build(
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
        bars = repeat(CablePart(:bars, Rectangular(2.0e-3, 1.0e-3), copper),
            CircularPattern(3; r = 3.0e-3))
        @test pack(Circular, Circular(3.2e-3), bars) == bars
        @test_throws "a region inside :core_fill must lie within its container" Group(
            :core_fill, Circular(3.2e-3), air, pack(Circular, Circular(3.2e-3), bars))
        @test build(CableDesign, "bars",
            Terminal(:core,
                Group(:core_fill, Circular(4.2e-3), air,
                    pack(Circular, Circular(4.2e-3), bars)))) isa CableDesign
    end

    @testset "a round wire is laid at its distance from the axis of its helix" begin
        # A strand of seven wires in a circle about 5 mm. Its lay about the origin once gave a
        # conductor without turns.
        wire = CablePart(:core, Circular(1.0e-3, Placement(5.0e-3, 0.0)), copper)
        course = [LineCableModels.resolve(Placement(2.0e-3 * cos(θ), 2.0e-3 * sin(θ)), wire)
                  for θ in range(0, 2π; length = 7)[1:6]]
        circle = Circular(3.0e-3, Placement(5.0e-3, 0.0))
        strand(axis) = Group(:fill, circle, air,
            [wire; helical.(course, LayRatio(12), 2.0e-3; axis)])
        turns(group) = only(conductors(CableData(build(
            CableDesign, "strand", Terminal(:core, group))))).turns
        # Six of the seven wires turn, and each is longer than the straight one by ℓ.
        N, ℓ = inv(pitch(LayRatio(12), 2.0e-3)), overlength(LayRatio(12), 2.0e-3)
        @test_throws "must be laid at the radius of its course" strand(0)
        @test turns(strand(5.0e-3)) ≈ 6N / (ℓ + 6)
        # The group laid with others about the origin keeps the turns about its own axis.
        @test turns(helical(strand(5.0e-3), LayRatio(20), 5.0e-3)) ≈ turns(strand(5.0e-3))
        # The members of a rope have a lay about their own axes, and one about that of the rope.
        member = LineCableModels.resolve(Placement(-5.0e-3, 0.0), strand(5.0e-3))
        members(axis) = helical.(
            repeat(member, CircularPattern(6; r = 6.0e-3)), LayRatio(15), 6.0e-3; axis)
        rope(axis) = Group(:rope, Circular(9.0e-3), air, [member; members(axis)])
        @test turns(rope(0)) > 0
        @test_throws "must be laid at the radius of its course" rope(1.0e-3)
    end

    @testset "a strand keeps its turns under a layer of its conductor" begin
        # The centroid of a sector is not that of the sector with a layer around it. The strand
        # once lost its turns there.
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 0.0, 1.5e-3, Placement(0, 0))
        for container in (sector, Circular(6.0e-3))
            strand = stranded(copper; shape = Circular(1.05e-3), n = (1, 6, 12),
                lay = LayRatio(12), boundary = container, fill = air)
            tape = CablePart(:tape, offset(strand, 0.2e-3), copper)
            alone,
            layered = map((strand, Stack(strand, tape))) do part
                return only(conductors(CableData(build(
                    CableDesign, "strand", Terminal(:core, part)))))
            end
            # The strand carries its part of the current, by the conductances.
            share = area(tape.shape) * alone.material.rho /
                    (copper.rho * area(boundary(strand)))
            @test layered.turns ≈ alone.turns / (1 + share) rtol = 1e-12
        end
    end

    @testset "a cable of single regions that are not round keeps its cross-sections" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        core = Terminal(:core, CablePart(:sector, sector, aluminum))
        layer = CablePart(:insulation, offset(core, 1.1e-3), polymer)
        tube = CablePart(:screen_tube, offset(layer, 0.2e-3), copper)
        # The centroid of a layer around a sector lies beside the center of the sector. The
        # axis of its lay is given. It is that centroid for tapes around the sector, and the
        # origin for a layer laid with its core, which has no turns of its own.
        for part in (tube, Terminal(:screen, tube))
            @test_throws "the axis of the lay of the layer :screen_tube must be given" helical(
                part, LayRatio(12), 8.0e-3)
        end
        together = helical(Stack(core, layer, Terminal(:screen, tube)), LayRatio(12), 6.0e-3)
        apart = helical(Terminal(:screen, tube), LayRatio(12), 6.0e-3; axis = 0)
        @test last(together.items) == apart
        straight,
        laid = map((tube, helical(tube, 1.0, 5.0; axis = centroid(tube)))) do part
            screen = Terminal(:screen, part)
            return build(CableDesign, "screened_sector", core, layer, screen,
                CablePart(:jacket, offset(screen, 2.0e-3), polymer))
        end
        data = CableData(straight)
        # The regions of the data are those of the design, each conductor under the
        # name of its terminal.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in straight.regions]
        @test [placed.tag for placed in data.regions] ==
              [:core, :insulation, :screen, :jacket]
        @test [placed.material for placed in data.regions] ==
              [aluminum, polymer, copper, polymer]
        # A lay over the screen turns its current. Each other value of the data is that of
        # the straight screen.
        turned = CableData(laid)
        @test iszero(conductors(data)[2].turns)
        @test conductors(turned)[2].turns == 5
        axial = (; turns = 0.0, flux = 0.0, linkage = 0.0)
        @test [(; row..., axial...) for row in conductors(turned)] == conductors(data)
        @test dielectrics(turned) == dielectrics(data) && turned.regions == data.regions
    end

    @testset "a group keeps its fill around the regions of its members" begin
        d = 2 * 28.0e-3 / sqrt(3)
        at = Placement(d, 0.0)
        angles = (0.0, 2π / 3, 4π / 3)
        members = map((:a, :b, :c), angles) do name, θ
            conductor = Terminal(name, CablePart(name, Circular(19.5e-3, at), copper))
            return LineCableModels.resolve(Placement(0.0, 0.0, θ),
                Stack(conductor, CablePart(:insulation, offset(conductor, 8.5e-3), polymer)))
        end
        bundle = Enclosure(:filler, Circular(62.0e-3), polymer, collect(members))
        pipe = Terminal(:pipe, CablePart(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "pipe_type", bundle, pipe,
            CablePart(:jacket, offset(pipe, 5.0e-3), polymer))
        placed = regions(CableData(design))
        @test [region.tag for region in placed] ==
              [:a, :insulation, :b, :insulation, :c, :insulation, :filler, :pipe, :jacket]
        # Each core lies at its place in the cable, with its insulation about it.
        for (k, θ) in enumerate(angles)
            core, insulation = placed[2k - 1], placed[2k]
            @test core.shape isa Circular && r_ex(core.shape) == 19.5e-3
            @test centroid(core.shape) ≈ d * cis(θ) atol = 1e-15
            @test [r_in(insulation.shape), r_ex(insulation.shape)] ≈ [19.5e-3, 28.0e-3]
            @test centroid(insulation.shape) ≈ centroid(core.shape)
        end
        # The fill of the group is its container without its three members.
        @test area(placed[7].shape) ≈ π * (62.0e-3^2 - 3 * 28.0e-3^2) rtol = 1e-12
        @test (placed[7].tag, placed[7].shape.outer, placed[7].material) ==
              (:filler, Circular(62.0e-3), polymer)
        @test placed[8] == CablePart(:pipe, Tubular(62.0e-3, 62.0e-3 + 3.0e-3), steel)
        @test placed[9] ==
              CablePart(:jacket, Tubular(62.0e-3 + 3.0e-3, 62.0e-3 + 3.0e-3 + 5.0e-3), polymer)
        @test sum(region -> area(region.shape), placed) ≈ area(design.outer) rtol = 1e-12
        # A rod, a group in the layer around it and a binder around the group.
        wire = Terminal(:core, CablePart(:core, Circular(0.5e-3), copper))
        insulated = Stack(wire, CablePart(:insulation, offset(wire, 0.25e-3), polymer))
        places = [Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)) for θ in angles]
        centre = CablePart(:rod, Circular(1.0e-3), polymer)
        layer = Enclosure(:fill, offset(centre, 3.0e-3), air,
            [LineCableModels.resolve(at, insulated) for at in places])
        rod = build(CableDesign, "rod", centre, layer,
            CablePart(:binder, offset(layer, 0.2e-3), polymer))
        placed = regions(CableData(rod))
        @test [region.tag for region in placed] ==
              [:core, :insulation, :core, :insulation, :core, :insulation, :rod, :fill,
            :binder]
        @test [region.shape for region in placed[1:2:5]] ==
              [Circular(0.5e-3, at) for at in places]
        # The fill of the layer around the rod has the outline of the layer, the circle of
        # 4 mm.
        @test placed[8].tag == :fill && placed[8].material == air
        @test boundary(placed[8].shape) == Circular(1.0e-3 + 3.0e-3)
        @test placed[8].shape == rod.regions[8].shape
        @test placed[9] ==
              CablePart(:binder, Tubular(1.0e-3 + 3.0e-3, 1.0e-3 + 3.0e-3 + 0.2e-3), polymer)
    end

    @testset "each copy of a repeat is a member at its placement" begin
        wire = Terminal(:core, CablePart(:core, Circular(1.0e-3), copper))
        insulated = Stack(wire, CablePart(:core_insulation, offset(wire, 0.5e-3), polymer))
        pattern = CircularPattern(3; r = 3.5e-3)
        design = build(CableDesign, "three_cores",
            Enclosure(:pipe_fill, Circular(6.5e-3), polymer, repeat(insulated, pattern)))
        data = CableData(design)
        placed = regions(data)
        @test [region.tag for region in placed] ==
              [:core, :core_insulation, :core, :core_insulation, :core, :core_insulation,
            :pipe_fill]
        places = placements(pattern, Circular(1.5e-3))
        @test [region.shape for region in placed[1:2:5]] ==
              [Circular(1.0e-3, at) for at in places]
        @test [region.shape for region in placed[2:2:6]] ==
              [Tubular(1.0e-3, 1.0e-3 + 0.5e-3, at) for at in places]
        @test (last(placed).tag, last(placed).shape.outer, last(placed).material) ==
              (:pipe_fill, Circular(6.5e-3), polymer)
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
            @test [placed.tag
                   for placed in regions(data)
                   if placed.material isa LineCableModels.DataModel.CONDUCTOR] ==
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
            @test all(placed.material == other.material for (placed, other) in kept)
            @test all(placed.tag == other.tag
            for (placed, other) in kept
            if !(other.material isa LineCableModels.DataModel.CONDUCTOR))
        end
    end

    @testset "wires in parallel have the lumped quantities of one conductor" begin
        a, d = 1.0e-3, 5.0e-3
        wires = [Circular(a, Placement(-d / 2, 0.0)), Circular(a, Placement(d / 2, 0.0))]
        g = LineCableModels.DataModel.gmr(first(wires), copper.mu_r)
        tube = Circular(d / 2 + a)
        strands(lengths,
            turns) = LineCableModels.DataModel.Strand{Float64}[(; S, material = copper, ℓ,
                                                                   helices = [0 => N], g)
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
    end

    # A strand of a wire and a course of six in a fill, with its insulation. The course is
    # the copies of a wire on a circle, each on its helix.
    @testset "one cable declared in several ways has one equivalent" begin
        centre = CablePart(:stranded, Circular(1.0e-3), copper)
        course = helical.(repeat(centre, CircularPattern(6; r = 2.0e-3)), LayRatio(12), 2.0e-3)
        container = Circular(3.5e-3)
        strand = Terminal(:core, Group(:stranded_fill, container, air, [centre; course]))
        declared = [
            # The group of the wires, and the layer around it by its thickness.
            build(CableDesign, "cable", strand,
                CablePart(:insulation, offset(strand, 4.0e-3), polymer)),
            # The group in a stack of its own, and the layer by its radii.
            build(CableDesign, "cable", Terminal(:core, Stack(strand.part)),
                CablePart(:insulation, Tubular(3.5e-3, 3.5e-3 + 4.0e-3), polymer)),
            # The wires packed in their container, in which they lie as they are declared.
            build(CableDesign, "cable",
                Terminal(:core,
                    Group(:stranded_fill, container, air,
                        pack(Circular, container, [centre; course]))),
                CablePart(:insulation, offset(strand, 4.0e-3), polymer)),
            # The course as a region on each copy of the cross-section of the wire.
            build(CableDesign, "cable",
                Terminal(:core,
                    Group(:stranded_fill, container, air,
                        [centre;
                         helical.(
                             [CablePart(:stranded, shape, copper)
                              for shape in
                                  repeat(Circular(1.0e-3), CircularPattern(6; r = 2.0e-3))],
                             LayRatio(12), 2.0e-3)])),
                CablePart(:insulation, offset(strand, 4.0e-3), polymer)),
            # The strand and its insulation by their builders.
            let conductor = Terminal(:core,
                    stranded(copper; shape = Circular(1.0e-3), n = (1, 6),
                        lay = LayRatio(12), boundary = container, fill = air))
                build(CableDesign, "cable", conductor,
                    insulation(conductor, polymer; t = 4.0e-3))
            end]
        equivalents = CableData.(declared)
        @test first(equivalents) isa CableData
        @test all(==(first(equivalents)), equivalents)
        @test allequal(hash.(equivalents))
        # A sector core with its insulation, as a pile and by its builders.
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        pile(shape) =
            let core = Terminal(:core, CablePart(:core, shape, copper))
                CableData(build(CableDesign, "sector", core,
                    CablePart(:insulation, offset(core, 1.1e-3), polymer)))
            end
        built = CableData(@design "sector" begin
            @terminal :core begin
                solid(copper; shape = sector)
            end
            insulation(below, polymer; t = 1.1e-3)
        end)
        @test pile(sector) == built
        @test hash(pile(sector)) == hash(built)
        # The sector by its dimensions and by the curves of its contour computes as one
        # core: the tubes of the two cables are equal.
        drawn = LineCableModels.DataModel.ArcPolygon(
            only(LineCableModels.BaseGeometry.Contour(sector).paths))
        @test pile(drawn).tubes == pile(sector).tubes
        @test pile(drawn).members == pile(sector).members
        # A wire is the core of a cable in a pipe that lies in a pipe. The wire alone has
        # the data of the wire that fills a group of its own. The place of each region
        # is equal to the last bit.
        wire = CablePart(:core, Circular(1.0e-3, Placement(0.1e-3, 0.05e-3)), copper)
        nested = map((wire, Group(:core_fill, wire.shape, polymer, [wire]))) do metal
            conductor = Terminal(:core, metal)
            phase = Stack(conductor,
                CablePart(:insulation, offset(conductor, 0.5e-3), polymer))
            bundle = Enclosure(:inner_fill, Circular(7.0e-3), polymer,
                [LineCableModels.resolve(
                     Placement(4.2e-3 * cos(θ), 4.2e-3 * sin(θ), θ + 0.3), phase)
                 for θ in (0.1, 0.1 + 2π / 3, 0.1 + 4π / 3)])
            pipe = Terminal(:pipe, CablePart(:pipe, offset(bundle, 0.5e-3), steel))
            inner = Stack(bundle, pipe, CablePart(:jacket, offset(pipe, 0.5e-3), polymer))
            return CableData(build(CableDesign, "nested",
                Enclosure(:outer_fill, Circular(30.0e-3), air,
                    [LineCableModels.resolve(Placement(10.3e-3, 2.1e-3, 0.7), inner),
                        LineCableModels.resolve(Placement(-10.1e-3, -1.3e-3, -1.1), inner)])))
        end
        @test first(nested) == last(nested)
        # The tube of the core, the turns of its current and one layer.
        core = only(conductors(first(equivalents)))
        @test core.r_ex == 3.5e-3
        @test core.turns > 0
        @test length(dielectrics(first(equivalents))) == 1
    end

    @testset "laid cores are longer than the cable by the overlength of their helix" begin
        wire = Terminal(:core, CablePart(:wire, Circular(1.0e-3), copper))
        insulated = Stack(wire, CablePart(:wire_insulation, offset(wire, 0.5e-3), polymer))
        members = repeat(insulated, CircularPattern(3; r = 6.0e-3))
        straight = CableData(build(CableDesign, "cores",
            Enclosure(:cores_fill, Circular(7.5e-3), air, members)))
        for (lay, dir) in ((LayRatio(12), 1), (Pitch(0.2), -1))
            laid = CableData(build(CableDesign, "cores",
                Enclosure(:cores_fill, Circular(7.5e-3), air, helical.(members, lay, 6.0e-3; dir))))
            ℓ = overlength(lay, 6.0e-3)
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
            @test [placed.material for placed in regions(laid)[1:2:5]] ==
                  [row.material for row in conductors(laid)]
            @test [placed.material for placed in regions(laid)[2:2:6]] ==
                  [placed.material for placed in regions(straight)[2:2:6]]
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
