using LineCableModels.DataModel: equivalent_material, gmr, solenoid_correction
using LineCableModels.BaseGeometry: Contour
using QuadGK: quadgk
using LineCableModels.Commons: tolerance

@testset "DataModel CableData" begin
    copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = 36.6326, alpha = 0.0045))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    air = Material(:insulator; electric = (; rho = Inf))
    # The linkage of the axial field with the turns: strand `i` links the field of strand
    # `j` over the smaller of their two circles.
    linked(w,
        N,
        r) = sum(w[i] * w[j] * N[i] * N[j] * min(r[i], r[j])^2
    for i in eachindex(w), j in eachindex(w))

    @testset "a material stands for a conductor of a resistance and a geometric mean radius" begin
        for S in (Circular(3.0e-3), Tubular(1.0e-3, 3.0e-3), Rectangular(10.0e-3, 5.0e-3))
            medium = equivalent_material(S, 2.5e-4, 1.1e-3, 20.0, 0.004)
            @test medium.electric.ρ / area(S) ≈ 2.5e-4 rtol = 1e-12
            @test gmr(S, medium.electric.μᵣ) ≈ 1.1e-3 rtol = 1e-12
            @test (medium.electric.T₀, medium.electric.α) == (20.0, 0.004)
        end
    end

    # Two helices are linked over the area that their circles share, by quadrature: none for
    # circles apart, that of the smaller one inside the other, and a lens for two that cross.
    @testset "the axial fields of two helices share the area of their circles" begin
        r, R, N, M = 2.0e-3, 3.0e-3, 2.0, -5.0
        linkage(d) = solenoid_correction(
            [Circular(oftype(d, r), Placement(d, zero(d))) => oftype(d, N)],
            [Circular(oftype(d, R), Placement(zero(d), zero(d))) => oftype(d, M)])
        function shared(d)
            low, high = max(d - r, -R), min(d + r, R)
            low < high || return 0.0
            return first(quadgk(
                x -> 2sqrt(max(0, min(r^2 - (x - d)^2, R^2 - x^2))), low,
                clamp((d^2 + R^2 - r^2) / 2d, low, high), high; rtol = 1e-10)) / π
        end
        for d in (0.3e-3, 1.0e-3, 1.0e-3 + 1.0e-9, 2.0e-3, 3.0e-3, 4.9e-3, 5.0e-3, 7.0e-3)
            @test linkage(d)≈N*M*shared(d) rtol=1e-8 atol=1e-16
        end
        @test linkage(0.0) == N * M * r^2
        # Its derivative by the distance is the length of the common chord.
        d = 2.0e-3
        chord = 2sqrt(R^2 - ((d^2 + R^2 - r^2) / 2d)^2)
        @test ForwardDiff.derivative(linkage, d) ≈
              -N * M * chord / π rtol = 1e-12
        # The derivative of the linkage of two courses is that of its sum.
        function courses(a)
            helices = [Circular(2a, Placement(zero(a), zero(a))) => one(a) / 3,
                Circular(4a, Placement(zero(a), zero(a))) => -4one(a) / 3]
            return solenoid_correction(helices, helices)
        end
        a, Λ = 1.5e-3, 4 / 9 + 2 * (-4 / 9) * 4 + 16 / 9 * 16
        @test courses(a) ≈ Λ * a^2 rtol = 1e-12
        @test ForwardDiff.derivative(courses, a) ≈ 2Λ * a rtol = 1e-12
    end

    @testset "a terminal over one circle or annulus is its own equivalent" begin
        bore = Solid(:bore, Circular(0.03 * (1 - 1e-8)), polymer)
        tube = Terminal(:core, Solid(:tube, Tubular(0.03 * (1 - 1e-8), 0.03), steel))
        design = build(CableDesign, "thin_tube", bore, tube,
            Solid(:jacket, offset(tube, 1e-3), polymer))
        data = CableData(design)
        # The region of the conductor has the name of its terminal and its own material.
        core = data.regions[2]
        @test core == Solid(:core, Tubular(0.03 * (1 - 1e-8), 0.03), steel)
        (; r_in, r_ex, material) = only(conductors(data))
        @test (r_in, r_ex) == (0.03 * (1 - 1e-8), 0.03)
        @test material == steel
        wire = build(CableDesign, "wire",
            Terminal(:core, Solid(:wire, Circular(2e-3, Placement(5e-3, 0)), copper)))
        @test only(CableData(wire).regions).shape == Circular(2e-3, Placement(5e-3, 0))
    end

    # The conductor of two layers around a part is the outline of the outer layer without the
    # outline of the part. Between two circles about one center it is an annulus.
    @testset "metal of several regions has one cross-section around any part" begin
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        for shape in (Circular(2.0e-3, Placement(20.0e-3, -5.0e-3)), sector)
            core = Terminal(:core, Solid(:core, shape, copper))
            insulation = Solid(:insulation, offset(core, 1.1e-3), polymer)
            tape = Solid(:tape, offset(insulation, 0.2e-3), copper)
            foil = Solid(:foil, offset(tape, 0.1e-3), copper)
            data = CableData(build(CableDesign, "taped", core, insulation,
                Terminal(:screen, Group(tape, foil))))
            screen = last(data.regions)
            @test screen.tag == :screen
            @test screen.shape isa
                  (shape === sector ? LineCableModels.PerforatedShape : Tubular)
            @test boundary(screen.shape) == boundary(foil)
            @test area(screen.shape) ≈ area(tape.shape) + area(foil.shape) rtol = 1e-12
            @test length(conductors(data)) == 2
        end
    end

    @testset "a terminal over one region that is not round keeps its cross-section" begin
        bar = Terminal(:core, Solid(:bar, Rectangular(10e-3, 5e-3), copper))
        layer = Solid(:insulation, offset(bar, 1e-3), polymer)
        screen = Terminal(:screen, Solid(:screen_tube, offset(layer, 0.2e-3), copper))
        design = build(CableDesign, "bar", bar, layer, screen)
        data = CableData(design)
        core, insulation, tube = data.regions
        @test core == Solid(:core, Rectangular(10e-3, 5e-3), copper)
        # A layer around the bar has in the data the cross-section that it has in the design.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in regions(design)]
        @test [placed.tag for placed in data.regions] == [:core, :insulation, :screen]
        @test tube.material === copper
    end

    # A wire of 5 mm radius lies 5 mm inside a square fill of 20 mm. The conductor is the
    # square of the fill, and the fill is no layer.
    @testset "a conductor in a fill that is not round is the outline of the fill" begin
        square = Rectangular(20.0e-3, 20.0e-3)
        strand = Terminal(:core,
            Stranded(:fill, square, polymer, [Solid(:wire, Circular(5.0e-3), copper)]))
        design = build(CableDesign, "square", strand,
            Solid(:insulation, offset(strand, 2.0e-3), polymer))
        core, insulation = CableData(design).regions
        @test core.tag == :core
        @test core.shape == square
        # The square has the resistance and the geometric mean radius of the wire.
        medium = core.material
        @test medium.electric.ρ / area(square) ≈ copper.electric.ρ / (π * 5.0e-3^2) rtol = 1e-12
        @test gmr(square, medium.electric.μᵣ) ≈ gmr(Circular(5.0e-3), 1.0) rtol = 1e-12
        @test medium.electric.α ≈ copper.electric.α
        @test insulation.tag == :insulation
        @test insulation.shape == last(regions(design)).shape
    end

    @testset "a conductor with a tube around it merges into the outline of the tube" begin
        bar = Solid(:bar, Rectangular(10e-3, 5e-3), copper)
        plated = Terminal(:core, Group(bar, Solid(:plating, offset(bar, 0.5e-3), steel)))
        design = build(CableDesign, "plated", plated,
            Solid(:insulation, offset(plated, 1e-3), polymer))
        # The plating is magnetic and the bar is not, and `CableData` warns of the merge.
        data = @test_logs (
            :warn, r"merges metals of different relative permeability") CableData(design)
        # An uncertainty study of a steel-cored line printed the warning over 17,000 times.
        @test_logs (:warn, r"the terminal :core merges metals") foreach(_ -> CableData(design), 1:3)
        core, insulation = data.regions
        metal = regions(design)[1:2]
        outline = core.shape
        @test area(outline) ≈ sum(placed -> area(placed.shape), metal) rtol = 1e-12
        @test area(outline) / core.material.electric.ρ ≈
              sum(placed -> area(placed.shape) / placed.material.electric.ρ, metal) rtol = 1e-12
        @test insulation.shape == last(regions(design)).shape
        # The one material of the conductor has one reference temperature.
        warm = Material(:conductor;
            electric = (; rho = 1.7241e-8, T0 = 25, alpha = 0.00393))
        @test_throws "the materials of the terminal :core must share one reference temperature" CableData(
            build(CableDesign, "warm",
            Terminal(:core, Group(bar, Solid(:plating, offset(bar, 0.5e-3), warm)))))
        # The cable that declares the one region of the conductor has the same data.
        cable = build(CableDesign, "plated", Terminal(:core, core),
            Solid(:insulation, offset(core, 1e-3), polymer))
        @test CableData(cable) == data
    end

    @testset "the strands of a terminal associate in parallel" begin
        courses = [helical.(
                       repeat(Solid(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        strand = Terminal(:core,
            Stranded(:core_fill, Circular(7.5e-3), air,
                [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
        design = build(CableDesign, "stranded", strand,
            Solid(:insulation, offset(strand, 3.0e-3), polymer))
        region = first(CableData(design).regions)
        @test region.tag == :core
        @test r_in(region.shape) == 0
        @test r_ex(region.shape) ≈ 7.5e-3
        # The centre wire lies straight, and each of the 18 laid wires is longer by its
        # overlength.
        conductance = (1 + 18 / sqrt(1 + (π / 12)^2)) * π * 1.5e-3^2 / copper.electric.ρ
        @test region.material.electric.ρ / (π * 7.5e-3^2) ≈ inv(conductance) rtol = 1e-12
        @test region.material.electric.α ≈ copper.electric.α
        # Equal wires of unit permeability have the geometric mean radius of their
        # distances, with the weights of their conductances.
        wires = [placed.shape for placed in regions(design)[1:19]]
        w = [1; fill(inv(sqrt(1 + (π / 12)^2)), 18)]
        w ./= sum(w)
        log_g = sum(w[i] * w[j] *
                    log(i == j ? gmr(wires[i], 1.0) :
                        abs(centroid(wires[i]) - centroid(wires[j])))
        for i in eachindex(wires), j in eachindex(wires))
        @test log(7.5e-3) - region.material.electric.μᵣ / 4 ≈ log_g
    end

    # The core of a Milliken cable is one stranded part around seven others. One of them is
    # the round center, and six are segments. The wires of a segment lie on two arcs about
    # the center of the cable, inside a wedge. The conductor is the circle of the fill of
    # paper around the segments.
    @testset "the strands inside a stranded part associate once each, then together" begin
        paper = Material(:insulator; electric = (; rho = 1.0e12, eps_r = 3.5))
        a = 1.0e-3
        center = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a), fill = air, tag = :center)
        arcs = [helical.(
                    repeat(Solid(:segment_wires, Circular(a), copper),
                        CircularPattern(n; r, start_angle = -φ, span = 2φ)), LayRatio(14), r)
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Stranded(:segment_fill, wedge, air, [arcs[1]; arcs[2]])
        strand = Terminal(:core,
            Stranded(:core_fill, Circular(7.9e-3), paper,
                [center; repeat(segment, CircularPattern(6; r = 0))]))
        design = build(CableDesign, "milliken", strand,
            Solid(:insulation, offset(strand, 10.0e-3), polymer))
        @test length(LineCableModels.DataModel.strands(only(terminals(design)))) == 37
        data = CableData(design)
        region = first(data.regions)
        @test region.shape == Circular(7.9e-3)
        # The 7 wires of the center come first, then the 5 wires of each segment. Equal
        # wires have conductances in the inverse ratio of their overlengths.
        wires = [placed.shape for placed in regions(design) if placed.material === copper]
        members = [[1:7]; [(8 + 5k):(12 + 5k) for k in 0:5]]
        G = [1; fill(inv(hypot(1, π / 12)), 6); fill(inv(hypot(1, π / 14)), 30)]
        R = copper.electric.ρ / (π * a^2 * sum(G))
        @test region.material.electric.ρ / area(region.shape) ≈ R rtol = 1e-12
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
        @test log(gmr(region.shape, region.material.electric.μᵣ)) ≈ log_g rtol = 1e-12
        # A wire at the radius r of a course of lay ratio q makes 1 / (2 r q) turns per
        # unit length.
        turns = [0; fill(inv(2 * 2a * 12), 6);
                 repeat([fill(inv(2 * 4.7e-3 * 14), 2); fill(inv(2 * 6.7e-3 * 14), 3)], 6)]
        field = (
            w = G ./ sum(G), N = turns, r = [abs(centroid(wire)) for wire in wires])
        conductor = axial(only(conductors(data)))
        @test conductor.turns ≈ sum(field.w .* field.N) rtol = 1e-12
        @test conductor.flux ≈ sum(field.w .* field.N .* field.r .^ 2) rtol = 1e-12
        @test conductor.linkage ≈ linked(field...) rtol = 1e-12
        # The turns leave the permeability of the layer around the core as declared.
        @test only(dielectrics(data)).material.electric.μᵣ == 1
        # The core computes as the solid conductor of that resistance and that geometric
        # mean radius does, with the axial energy of its own helices.
        rod = Terminal(:core,
            Solid(:core, Circular(7.9e-3),
                equivalent_material(Circular(7.9e-3), R, exp(log_g), 20, copper.electric.α)))
        solid = build(CableDesign, "solid", rod,
            Solid(:insulation, offset(rod, 10.0e-3), polymer))
        results = map((design, solid)) do cable
            system = build(CableSystem, [cable], [Placement(0.0, -1.0)];
                connections = [[:core => 1]], id = cable.id, line_length = 1.0)
            return compute(
                LineParametersProblem(
                    system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                    frequencies = [50.0, 1.0e4]),
                CoaxialFormulation())
        end
        ΔZ = [im * 2π * f * 4π * 1e-7 * π * conductor.linkage for f in (50.0, 1.0e4)]
        @test first(results).Z[1, 1, :] ≈ last(results).Z[1, 1, :] .+ ΔZ rtol = 1e-9
        @test first(results).Y ≈ last(results).Y rtol = 1e-12
    end

    # A rope has seven members of seven wires each. One member lies on the axis of the rope
    # and six lie around it. A wire is the center of its member or one of the six around it.
    # The overlengths of the strand lay and of the rope lay multiply. Each wire of a member
    # around the axis follows both lays, the strand lay on the circle of its course in the
    # member and the rope lay on that of the members.
    @testset "the lays of a rope multiply their overlengths and add their fields" begin
        a = 1.5e-3
        member = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a))
        around = repeat(member, CircularPattern(6, boundary(member), boundary(member)))
        ℓ_s, ℓ_r = hypot(1, π / 12), hypot(1, π / 14)
        N_s, N_r = inv(2 * 2a * 12), inv(2 * 6a * 14)
        # Each case gives the members around the axis. Then come the overlengths of the wires,
        # for the member on the axis and for a member around it, and the turns of the rope lay.
        for (course, lengths, N_r) in (
            (helical.(around, LayRatio(14), 6a),
                [1; fill(ℓ_s, 6); ℓ_r; fill(ℓ_s * ℓ_r, 6)], N_r),
            (around, [1; fill(ℓ_s, 6); 1; fill(ℓ_s, 6)], 0.0))
            strand = Terminal(:core,
                Stranded(:rope_fill, Circular(9a), air, [member; course]))
            design = build(CableDesign, "rope", strand,
                Solid(:insulation, offset(strand, 4.0e-3), polymer))
            @test length(LineCableModels.DataModel.strands(only(terminals(design)))) == 49
            data = CableData(design)
            region = first(data.regions)
            @test [r_in(region.shape), r_ex(region.shape)] ≈ [0, 9a]
            # The 7 wires of the member on the axis come first, then the 7 of each member
            # around it.
            wires = [placed.shape
                     for placed in regions(design) if placed.material === copper]
            G = inv.([lengths[1:7]; repeat(lengths[8:14], 6)])
            @test region.material.electric.ρ / area(region.shape) ≈
                  copper.electric.ρ / (π * a^2 * sum(G)) rtol = 1e-12
            w = G ./ sum(G)
            log_g = sum(w[i] * w[j] *
                        log(i == j ? gmr(wires[i], 1.0) :
                            abs(centroid(wires[i]) - centroid(wires[j])))
            for i in eachindex(wires), j in eachindex(wires))
            @test log(gmr(region.shape, region.material.electric.μᵣ)) ≈ log_g rtol = 1e-12
            # The shares of the current in the course of the center member, in that of a
            # member around it, and in the six members around it. The circle of a course in
            # one of them shares a lens with that of the rope lay, on which its center lies.
            center, outer, rope = sum(w[2:7]), sum(w[9:14]), sum(w[8:49])
            r, R = 2a, 6a
            lens = (r^2 * acos(r / 2R) + R^2 * acos(1 - r^2 / 2R^2) -
                    r * sqrt(4R^2 - r^2) / 2) / π
            conductor = axial(only(conductors(data)))
            @test conductor.turns ≈ N_s * (center + 6outer) + N_r * rope rtol = 1e-12
            @test conductor.linkage ≈
                  (N_s^2 * (center^2 + 6outer^2) + 2N_s * N_r * rope * center) * r^2 +
                  2N_s * N_r * rope * 6outer * lens + (N_r * rope * R)^2 rtol = 1e-12
        end
    end

    # The segments of a Milliken core follow one lay about its axis. A segment laid at the
    # radius of the centroid of its wedge gives that helix to each of its wires.
    @testset "the wires of a segment laid up take the helix of the segment" begin
        a = 1.0e-3
        arcs = [repeat(Solid(:segment_wires, Circular(a), copper),
                    CircularPattern(n; r, start_angle = -φ, span = 2φ))
                for (n, r, φ) in ((2, 4.7e-3, 0.25), (3, 6.7e-3, 0.33))]
        wedge = LineCableModels.SectorShaped(
            3.5e-3, 7.7e-3, deg2rad(58), 0, 0.5e-3, Placement(0, 0))
        segment = Stranded(:segment_fill, wedge, air, [arcs[1]; arcs[2]])
        strand = Terminal(:core,
            Stranded(:core_fill, Circular(7.9e-3), air,
                [Solid(:center, Circular(3.0e-3), copper);
                 helical.(repeat(segment, CircularPattern(6; r = 0)), LayRatio(14),
                     abs(centroid(wedge)))]))
        design = build(CableDesign, "segments", strand,
            Solid(:insulation, offset(strand, 10.0e-3), polymer))
        data = CableData(design)
        region = first(data.regions)
        # The center is one wire of 3 mm, straight on the axis. Each of the 30 wires of the
        # segments is longer by the overlength of the lay.
        G = [9; fill(inv(hypot(1, π / 14)), 30)]
        @test region.material.electric.ρ / area(region.shape) ≈
              copper.electric.ρ / (π * a^2 * sum(G)) rtol = 1e-12
        N = sum(G[2:end]) / sum(G) * inv(2 * abs(centroid(wedge)) * 14)
        @test axial(only(conductors(data))).turns ≈ N rtol = 1e-12
    end

    @testset "a terminal is the parts of one conductor, with its layers beside it" begin
        bar = Solid(:bar, Rectangular(10e-3, 5e-3), copper)
        layer = Solid(:insulation, offset(bar, 1e-3), polymer)
        alone = build(CableDesign, "cable", Terminal(:core, bar), layer)
        @test [t.name => regions(t) for t in terminals(alone)] ==
              [:core => regions(alone)[[1]]]
        @test [nameof(typeof(item)) for item in alone.tree.parts] == [:Terminal, :Solid]
        @test alone.tree.parts[1].part === regions(alone)[1]
        # A dielectric layer stands beside the terminal. A terminal refuses a group with a
        # dielectric part, and a terminal inside it.
        @test_throws "the terminal :core contains a dielectric part of its group" Terminal(
            :core, Group(bar, layer))
        @test_throws "the terminal :core contains the terminal :bar" Terminal(
            :core, Terminal(:bar, bar))
        @test_throws "the terminal :core contains the terminal :bar" Terminal(
            :core, Group(Terminal(:bar, bar), layer))
        # A group inside a group gives its parts in their order.
        @test build(CableDesign, "cable", Group(Terminal(:core, bar)), Group(layer)).tree ==
              alone.tree
        # One region with all the metal of its terminal is the region of its conductor,
        # under the name of the terminal. A group of that one region has the same data.
        @test first(CableData(alone).regions) == Solid(:core, bar.shape, copper)
        @test CableData(build(CableDesign, "cable", Terminal(:core, Group(bar)), layer)) ==
              CableData(alone)
        # A strand of one wire that fills its container is that wire in the data. A wire
        # inside a wider container is the circle of the container, with the resistance of
        # the wire.
        wire = Solid(:wire, Circular(5e-3), copper)
        filling = build(CableDesign, "filling",
            Terminal(:core, Stranded(:fill, Circular(5e-3), polymer, [wire])))
        @test only(CableData(filling).regions) == Solid(:core, Circular(5e-3), copper)
        grouped = build(CableDesign, "grouped",
            Terminal(:core, Stranded(:fill, Circular(6e-3), polymer, [wire])))
        conductor = only(CableData(grouped).regions)
        @test conductor.shape == Circular(6e-3)
        @test conductor.material.electric.ρ / 6e-3^2 ≈ copper.electric.ρ / 5e-3^2 rtol = 1e-12
        # One region that fills a container other than a circle is that region in the
        # data too.
        for shape in
            (LineCableModels.SectorShaped(0, 10e-3, 2π / 3, 1e-3, 1.5e-3, Placement(0, 0)),
            Rectangular(10e-3, 5e-3), LineCableModels.Elliptic(6e-3, 4e-3))
            core = Solid(:core, shape, copper)
            filled = build(CableDesign, "filled",
                Terminal(:core, Stranded(:fill, shape, polymer, [core])))
            @test only(CableData(filled).regions) == core
        end
        single = build(CableDesign, "single",
            Terminal(:core,
                stranded(copper; shape = Circular(5e-3), n = (1,), lay = LayRatio(12),
                    boundary = Circular(5e-3))))
        @test only(CableData(single).regions) == Solid(:core, Circular(5e-3), copper)
        # A tube around a filler. The filler stands before the terminal of the tube, and a
        # terminal refuses it in its group.
        bore = Solid(:duct, Circular(5e-3), polymer)
        tube = Solid(:tube, offset(bore, 5e-3), copper)
        @test_throws "the terminal :core contains a dielectric part of its group" Terminal(
            :core, Group(bore, tube))
        hollow = CableData(build(CableDesign, "cable", bore, Terminal(:core, tube),
            Solid(:insulation, offset(tube, 1e-3), polymer)))
        @test [placed.tag for placed in hollow.regions] == [:duct, :core, :insulation]
        @test [(row.r_in, row.r_ex) for row in conductors(hollow)] == [(5e-3, 10e-3)]
        # A conductor that one region and its lay declare has the turns of its helix, here
        # at its outer radius.
        rod = Terminal(:core,
            helical(Solid(:core, Circular(5e-3), copper), Pitch(0.2), 5e-3))
        laid = build(CableDesign, "cable", rod,
            Solid(:insulation, offset(rod, 1e-3), polymer))
        @test collect(axial(only(conductors(CableData(laid))))) ≈
              [1 / 0.2, 5e-3^2 / 0.2, 5e-3^2 / 0.2^2] rtol = 1e-12
        # A screen around the insulation of the bar has in the data the cross-section that
        # it has in the design.
        screen = Terminal(:screen, Solid(:screen, offset(layer, 0.2e-3), copper))
        screened = build(CableDesign, "cable", Terminal(:core, bar), layer, screen,
            Solid(:jacket, offset(screen, 2e-3), polymer))
        @test CableData(screened).regions[3].shape == regions(screened)[3].shape
        # The conductive parts of a terminal that follow one another are one conductor.
        plated = Terminal(:core, Group(bar, Solid(:sheath, offset(bar, 1e-3), copper)))
        joined = build(CableDesign, "cable", plated,
            Solid(:insulation, offset(plated, 1e-3), polymer))
        @test first(joined.tree.parts).part isa Group
        @test [t.name => regions(t) for t in terminals(joined)] ==
              [:core => regions(joined)[[1, 2]]]
        # Conductors with a dielectric between them are a terminal on each side of it. Two
        # terminals of one name are two rows of the table, and the coaxial reduction
        # refuses them.
        apart = build(CableDesign, "cable", Terminal(:core, bar), layer,
            Terminal(:core, Solid(:sheath, offset(layer, 1e-3), copper)))
        @test [t.name => regions(t) for t in terminals(apart)] ==
              [:core => regions(apart)[[1]], :core => regions(apart)[[3]]]
        @test_throws "a terminal is declared in two parts of one group, whose terminals are [:core, :core]" CableData(apart)
    end

    @testset "a group declares the conductor of a terminal in one part" begin
        bore = Solid(:bore, Circular(2e-3), polymer)
        tape = Solid(:sheath_tape, Tubular(2e-3, 2.2e-3), copper)
        tube = Solid(:sheath_tube, offset(tape, 1e-3), copper)
        twice = build(CableDesign, "twice", bore, Terminal(:sheath, tape),
            Terminal(:sheath, tube))
        @test_throws ArgumentError CableData(twice)
        once = build(CableDesign, "once", bore, Terminal(:sheath, Group(tape, tube)))
        filler, sheath = CableData(once).regions
        @test sheath.tag == :sheath
        @test [r_in(sheath.shape), r_ex(sheath.shape)] ≈ [2e-3, 3.2e-3]
    end

    # Metal of two terminals in contact is one node of the circuit. Wires of radius 1 mm
    # lie at 2 mm from the center, in a container of 3 mm or of 3.5 mm. The conductor is the
    # circle of its container, and a screen on the container is in contact with it.
    @testset "two terminals of a group lie apart" begin
        contact = "the terminals :core and :screen are in contact with no dielectric between them"
        wire = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        @test_throws contact CableData(build(CableDesign, "tubes", wire,
            Terminal(:screen, Solid(:screen, offset(wire, 1.0e-3), copper))))
        gap = Solid(:film, offset(wire, 0.0), polymer)
        @test_throws contact CableData(build(CableDesign, "no_thickness", wire, gap,
            Terminal(:screen, Solid(:screen, offset(gap, 1.0e-3), copper))))
        layer = Solid(:film, offset(wire, 1.0e-6), polymer)
        film = CableData(build(CableDesign, "film", wire, layer,
            Terminal(:screen, Solid(:screen, offset(layer, 1.0e-3), copper))))
        @test [placed.tag for placed in film.regions] == [:core, :film, :screen]
        @test length(conductors(film)) == 2
        strands = [Solid(:center, Circular(1.0e-3), copper);
                   repeat(Solid(:wire, Circular(1.0e-3), copper),
                       CircularPattern(6; r = 2.0e-3))]
        reached = Terminal(:core, Stranded(:core_fill, Circular(3.0e-3), air, strands))
        @test_throws contact CableData(build(CableDesign, "reached", reached,
            Terminal(:screen, Solid(:screen, offset(reached, 1.0e-3), copper))))
        short = Terminal(:core, Stranded(:core_fill, Circular(3.5e-3), air, strands))
        @test_throws contact CableData(build(CableDesign, "short", short,
            Terminal(:screen, Solid(:screen, offset(short, 1.0e-3), copper))))
        sector = Terminal(:core,
            Solid(:core,
                LineCableModels.SectorShaped(
                    0, 10.0e-3, 2π / 3, 1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)),
                copper))
        @test_throws contact CableData(build(CableDesign, "sector", sector,
            Terminal(:screen, Solid(:screen, offset(sector, 1.0e-3), copper))))
        insulation = Solid(:insulation, offset(sector, 1.0e-3), polymer)
        @test length(CableData(build(CableDesign, "insulated_sector", sector, insulation,
            Terminal(:screen, Solid(:screen, offset(insulation, 1.0e-3), copper)))).regions) ==
              3
    end

    @testset "a group is empty when each of its parts has no width" begin
        film = Solid(:film, offset(Circular(2.0e-3), 0.0), polymer)
        @test isempty(Group(film, Solid(:tape, Tubular(2.0e-3, 2.0e-3), polymer)))
        @test !isempty(Group(film, Solid(:tape, offset(film, 1.0e-6), polymer)))
    end

    @testset "a terminal is empty when its part has no width" begin
        @test isempty(
            Terminal(:screen, Solid(:screen, offset(Circular(1.0e-3), 0.0), copper)))
        design = build(CableDesign, "wire",
            Terminal(:core, Solid(:core, Circular(1.0e-3), copper)))
        @test !isempty(only(design.tree.parts))
    end

    @testset "the data of a group have the tubes of its terminals and their layers" begin
        lay = LayRatio(12)
        courses = [helical.(
                       repeat(Solid(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), lay, 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        strands = [Solid(:core_centre, Circular(1.5e-3), copper); courses...]
        loose = Terminal(:core, Stranded(:core_fill, Circular(8.0e-3), air, strands))
        layer = Solid(:insulation, offset(loose, 3.0e-3), polymer)
        tube = Terminal(:sheath, Solid(:sheath, offset(layer, 1.0e-3), copper))
        design = build(CableDesign, "loose", loose, layer, tube,
            Solid(:jacket, offset(tube, 2.0e-3), polymer))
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
        @test collect(axial(conductors(data)[1])) ≈
              [sum(w .* turns), sum(w .* turns .* r .^ 2), linked(w, turns, r)] rtol = 1e-12
        @test insulation.material === polymer
        # A tube of one annulus has no helix.
        @test isempty(conductors(data)[2].helices)
        @test sheath.material === copper
        @test jacket.material === polymer

        tight = Terminal(:core, Stranded(:core_fill, Circular(7.5e-3), air, strands))
        reached = build(CableDesign, "reached", tight,
            Solid(:insulation, offset(tight, 3.0e-3), polymer))
        # Wires that reach their container give the same two parts.
        core, insulation = CableData(reached).regions
        @test core.shape == Circular(7.5e-3)

        wire = Terminal(:core, Solid(:wire, Circular(2e-3), copper))
        inner = Solid(:insulation, offset(wire, 1e-3), polymer)
        nested = build(CableDesign, "nested", Group(wire, inner),
            Solid(:jacket, offset(inner, 1e-3), polymer))
        @test length(CableData(nested).regions) == 3
    end

    @testset "a tape and its fill are one layer of the composite material" begin
        polyester = Material(:insulator;
            electric = (; rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3))
        compound = Material(:insulator;
            electric = (; rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4))
        wire = Terminal(:core, Solid(:core, Circular(10.0e-3), copper))
        wrap = tape(wire, polyester; w = 10.0e-3, t = 0.2e-3, lay = LayRatio(10),
            fill = compound)
        design = build(CableDesign, "open_tape", wire, wrap,
            Solid(:insulation, offset(wrap, 1.0e-3), polymer))
        data = CableData(design)
        core, layer, insulation = data.regions
        f = 10.0e-3 * 0.2e-3 / (π * (10.2e-3^2 - 10.0e-3^2))
        medium = layer.material
        @test layer.tag == :tape_fill
        @test medium isa Material{Float64, :insulator}
        @test [r_in(layer.shape), r_ex(layer.shape)] ≈ [10.0e-3, 10.2e-3] rtol = 1e-12
        @test 1 / medium.electric.ρ ≈ f / 1.0e15 + (1 - f) / 1.0e13 rtol = 1e-12
        @test medium.electric.εᵣ ≈ f * 3.3 + (1 - f) * 2.2 rtol = 1e-12
        @test medium.electric.εᵣ * medium.electric.tanδ ≈
              f * 3.3 * 2.0e-3 + (1 - f) * 2.2 * 5.0e-4 rtol = 1e-12
        @test insulation.material === polymer
        # The composite is the material of the first layer of the interval of the core.
        @test first(dielectrics(data)).material == medium
    end

    @testset "the strands of a terminal give its conductor the outline of their container" begin
        # A core in a fill is the circle of the fill, with the resistance of the core.
        strand = Terminal(:core,
            Stranded(:core_fill, Circular(16.0e-3), polymer,
                [Solid(:core, Circular(10.0e-3), copper)]))
        layer = Solid(:insulation, offset(strand, 4.0e-3), polymer)
        filled = build(CableDesign, "filled", strand, layer,
            Terminal(:screen, Solid(:screen, offset(layer, 1.0e-3), copper)))
        core, insulation, screen = CableData(filled).regions
        @test core.tag == :core
        @test core.shape == Circular(16.0e-3)
        @test core.material.electric.ρ / 16.0e-3^2 ≈ copper.electric.ρ / 10.0e-3^2 rtol = 1e-12
        @test screen.shape == Tubular(20.0e-3, 21.0e-3)
        # A fill around a rod and the wires of a terminal gives a tube from the axis.
        courses = [helical.(
                       repeat(Solid(Symbol(:wires_, k), Circular(1.5e-3), copper),
                           CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12))]
        hollow = Terminal(:core,
            Stranded(:core_fill, Circular(7.5e-3), air,
                [Solid(:rod, Circular(1.5e-3), polymer); courses...]))
        rod = build(CableDesign, "rod", hollow,
            Solid(:insulation, offset(hollow, 3.0e-3), polymer))
        tube, insulation = CableData(rod).regions
        @test tube.tag == :core
        @test [r_in(tube.shape), r_ex(tube.shape)] ≈ [0, 7.5e-3] rtol = 1e-12
        resistance = copper.electric.ρ * sqrt(1 + (π / 12)^2) / (18π * 1.5e-3^2)
        @test tube.material.electric.ρ / (π * 7.5e-3^2) ≈ resistance rtol = 1e-12
    end

    @testset "foreach visits the regions of a part from the inside out" begin
        core = Terminal(:core, Solid(:core, Circular(24.5e-3), copper))
        design = build(CableDesign, "armoured", core,
            Terminal(:armour,
                Stranded(:armour_fill, offset(core, 4.0e-3), air,
                    repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                        CircularPattern(40; r = 26.5e-3)))))
        tags, areas = Symbol[], Float64[]
        foreach(design.tree) do placed
            push!(tags, placed.tag)
            push!(areas, area(placed.shape))
        end
        @test tags == [placed.tag for placed in regions(design)]
        @test sum(areas) ≈ area(boundary(design))
    end

    # The pipe-type cable places each of its cores in its filler. The laid cores are the
    # copies of one core, each on its helix, and the duct bank the copies of one duct. The
    # packed strand lies in the fill of its conductor.
    @testset "foreach visits the regions of a design in the order of its regions" begin
        pipe = first(Dict(REFERENCES)["three_cores_steel_pipe"].system.designs)
        wire = Terminal(:core, Solid(:wire, Circular(1.0e-3), copper))
        insulated = Group(wire, Solid(:wire_insulation, offset(wire, 0.5e-3), polymer))
        laid = build(CableDesign, "laid_cores",
            Enclosure(:cores_fill, Circular(7.5e-3), air,
                helical.(repeat(insulated, CircularPattern(3; r = 6.0e-3)), LayRatio(12), 6.0e-3)))
        hole = Enclosure(:hole, Circular(0.05), air,
            [Terminal(:core, Solid(:core, Circular(0.01), copper))])
        bank = build(CableDesign, "bank",
            Enclosure(:bank, Rectangular(0.3, 0.2), polymer, repeat(hole, LinearPattern(2, 0.12))))
        centre = Solid(:centre, Circular(0.95e-3), copper)
        strand = Solid(:wires, Circular(0.85e-3), copper)
        course = helical.(
            repeat(strand, CircularPattern(6, centre.shape, strand.shape)), LayRatio(12),
            centre.shape.r + strand.shape.r)
        container = Rectangular(6.0e-3, 4.6e-3)
        packed = build(CableDesign, "packed",
            Terminal(:core,
                Stranded(:core_fill, container, air, pack(
                    Circular, container, [centre;
                                          course]))))
        for design in (pipe, laid, bank, packed)
            tags = Symbol[]
            foreach(placed -> push!(tags, placed.tag), design.tree)
            @test tags == [placed.tag for placed in regions(design)]
        end
    end

    # Two half layers side by side on a tube are no group, in which each part lies around
    # the part before it. In a fill of their annulus they are one layer. A stranded dielectric
    # is one layer in any container.
    @testset "a stranded dielectric is one layer with the cross-section of its container" begin
        bore = Solid(:bore, Circular(1e-3), polymer)
        tube = Terminal(:core, Solid(:tube, Tubular(1e-3, 2e-3), copper))
        half = Rectangular(2.5π * 1e-3, 1e-3)
        halves = repeat(Solid(:insulation, half, polymer),
            CircularPattern(2, boundary(tube), half))
        @test_throws DomainError build(CableDesign, "tube_split_dielectric", bore, tube,
            halves...)
        layer = Stranded(:insulation_fill, offset(tube, 1e-3), air, halves)
        split = CableData(build(CableDesign, "tube_split_dielectric", bore, tube, layer))
        @test [(placed.tag, placed.shape) for placed in split.regions] ==
              [(:bore, Circular(1e-3)), (:core, Tubular(1e-3, 2e-3)),
            (:insulation_fill, Tubular(2e-3, 3e-3))]
        pad = Stranded(:pad, Rectangular(4e-3, 4e-3), polymer,
            [Solid(:rod, Circular(1e-3), air)])
        filled = only(CableData(build(CableDesign, "pad", pad)).regions)
        @test (filled.tag, filled.shape) == (:pad, Rectangular(4e-3, 4e-3))
        # A rod in the band around a sector core, of the material of the band.
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        core = Terminal(:core, Solid(:sector, sector, copper))
        band = offset(core, 2.0e-3)
        rod = Solid(:rod, Circular(0.6e-3, Placement(far(sector) + 1.0e-3, 0.0)),
            polymer)
        layered(part) = CableData(build(CableDesign, "banded", core, part))
        @test layered(Stranded(:band, band, polymer, [rod])) ==
              layered(Solid(:band, band, polymer))
    end

    @testset "a strand about a center lies about that center in the data" begin
        at = Placement(30e-3, 0)
        strand = Terminal(:core,
            Stranded(:core_fill, Circular(16.0e-3, at), polymer,
                [Solid(:core, Circular(10.0e-3, at), copper)]))
        design = build(CableDesign, "aside", strand,
            Solid(:jacket, offset(strand, 2.0e-3), polymer))
        core, jacket = CableData(design).regions
        @test core.shape == Circular(16.0e-3, at)
        @test jacket == Solid(:jacket, Tubular(16.0e-3, 16.0e-3 + 2.0e-3, at), polymer)
    end

    @testset "the wires of a strand that cross their container take pressed outlines" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        strand = Terminal(:core,
            stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                boundary = sector, fill = air, packing = PowerDiagram()))
        design = build(CableDesign, "sector", strand,
            Solid(:insulation, offset(strand, 1.1e-3), polymer))
        wires = [placed.shape for placed in regions(design) if placed.material === aluminum]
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
        @test region.material.electric.ρ / area(sector) ≈
              aluminum.electric.ρ / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-7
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
        @test gmr(region.shape, region.material.electric.μᵣ) ≈ g rtol = 1e-9

        # The round strand lies in the circle around it. In a smaller circle its wires do not
        # fit as circles, and a stranded part refuses the wires that cross it as they are
        # declared. Pressed, the strand lies in that circle about its center.
        function seven(R; kw...)
            core = Terminal(:core,
                stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                    boundary = Circular(R), fill = air, kw...))
            return build(CableDesign, "seven", core,
                Solid(:insulation, offset(core, 1.0e-3), polymer))
        end
        @test seven(3a) isa CableDesign
        @test_throws "the wires [:stranded] take no places in their container" seven(2.8a)
        wire = Solid(:stranded, Circular(a), copper)
        @test_throws "a region inside :stranded_fill must lie within its container" Stranded(
            :stranded_fill, Circular(2.8a), air,
            [wire; repeat(wire, CircularPattern(6, wire.shape, wire.shape))])
        pressed = [placed.shape
                   for placed in regions(seven(2.8a; packing = PowerDiagram()))[1:7]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), pressed)
        @test abs(centroid(pressed[1])) <= 1e-9
        @test all(abs(centroid(pressed[k])) ≈ abs(centroid(pressed[2]))
        for k in 3:7)
        # Wires in a vector of any type of `Solid` are the same strand. They were refused as wires
        # that are not round.
        course = repeat(wire, CircularPattern(6, wire.shape, wire.shape))
        parts(wires) = Stranded(
            :stranded_fill, Circular(2.8a), air, PowerDiagram(), wires).parts
        @test parts(append!(Solid[wire], course)) == parts([wire; course])
        # Wires of more area than their container do not fit in it. Wires of the area of
        # their container leave their fill no area, and do not fit either.
        @test_throws DomainError seven(2.5a; packing = PowerDiagram())
        @test_throws DomainError seven(sqrt(7) * a; packing = PowerDiagram())
        # A container of 0.1 % more area than the wires presses them.
        tight = [placed.shape
                 for placed in
                     regions(seven(sqrt(7 / 0.999) * a; packing = PowerDiagram()))[1:7]]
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
        wires = [placed.shape for placed in regions(design)[1:19]]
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
        @test !all(placed -> placed.shape ⊆ container, regions(round)[1:19])
        @test all(placed -> placed.shape ⊆ container, regions(pressed)[1:19])
        # Each wire lies within a hundred thousandth of its radius of its round place.
        @test all(abs(centroid(wire.shape) - centroid(disk.shape)) <= 1e-5 * a
        for (wire, disk) in zip(regions(pressed)[1:19], regions(round)[1:19]))
        μ = [first(CableData(design).regions).material.electric.μᵣ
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
            wires = [placed.shape for placed in regions(design)[1:(end - 1)]]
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
        wires = [placed.shape for placed in regions(design)[1:37]]
        @test all(wire -> isapprox(area(wire), π * a^2; rtol = 1e-7), wires)
        @test all(wire -> wire ⊆ container, wires)
    end

    @testset "a long rectangle holds the pressed wires of two radii" begin
        container = Rectangular(30.0e-3, 2.4e-3)
        centre = Solid(:centre, Circular(0.8e-3), copper)
        wire = Solid(:wires, Circular(0.6e-3), copper)
        # Each course lies on the part inside it.
        inner = helical.(
            repeat(wire, CircularPattern(6, centre.shape, wire.shape)), LayRatio(12),
            centre.shape.r + wire.shape.r)
        outer = helical.(
            repeat(wire, CircularPattern(12, Circular(2.0e-3), wire.shape)), LayRatio(12),
            2.0e-3 + wire.shape.r)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Stranded(:core_fill, container, air,
                    pack(PowerDiagram(), container, [centre; inner; outer]))))
        wires = [placed.shape for placed in regions(design)[1:19]]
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
        centre = Solid(:centre, Circular(a), copper)
        course = helical.(
            repeat(Solid(:wires, Circular(a), copper),
                CircularPattern(6, centre.shape, Circular(a))), LayRatio(12), 2a)
        circle = Circular(2.9a)
        design = build(CableDesign, "pressed",
            Terminal(:core,
                Stranded(:core_fill, circle, air,
                    pack(PowerDiagram(), circle, [centre; course]))))
        @test all(placed -> isapprox(area(placed.shape), π * a^2; rtol = 1e-7),
            regions(design)[1:7])
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(CableData(design).regions)
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.electric.ρ / area(circle) ≈
              copper.electric.ρ / (π * a^2 * (1 + 6 / ℓ)) rtol = 1e-7
        # A course of one copy with no part inside it is the wire on the center.
        @test repeat(centre, CircularPattern(1, centre.shape)) == [centre]
        # A sector does not contain the central wire where its declaration places it. The
        # wire is pressed with the course. The strand that the builder declares, whose
        # central wire is a course of one copy, has the same pressed wires.
        sector = LineCableModels.SectorShaped(0, 8.0e-3, π / 3, 0, 0.3e-3, Placement(0, 0))
        own,
        built = map((
            Stranded(:core_fill, sector, air,
                pack(PowerDiagram(), sector, [centre; course])),
            stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                boundary = sector, fill = air, packing = PowerDiagram()))) do strand
            pressed = build(CableDesign, "pressed", Terminal(:core, strand))
            [placed.shape for placed in regions(pressed)[1:7]]
        end
        @test all(isapprox(area(wire), π * a^2; rtol = 1e-7) for wire in own)
        @test all(abs(centroid(u) - centroid(v)) <= 1e-9
        for (u, v) in zip(own, built))
    end

    @testset "a stranded part refuses parts that cross its container" begin
        @test_throws "a region inside :pipe_fill must lie within its container" Stranded(
            :pipe_fill, Circular(10.5e-3), air,
            repeat(Solid(:wires, Circular(5.0e-3), copper), CircularPattern(3; r = 6.0e-3)))
    end

    @testset "a compaction presses round wires alone" begin
        bars = repeat(Solid(:bars, Rectangular(2.0e-3, 1.0e-3), copper),
            CircularPattern(3; r = 3.0e-3))
        @test_throws "a compaction presses round wires" pack(
            PowerDiagram(), Circular(3.2e-3), bars)
    end

    @testset "the round wires of a strand that cross their container take places in it" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        a = 1.05e-3
        strand = Terminal(:core,
            stranded(aluminum; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                boundary = sector, fill = air))
        design = build(CableDesign, "sector", strand,
            Solid(:insulation, offset(strand, 1.1e-3), polymer))
        wires = [placed.shape for placed in regions(design) if placed.material === aluminum]
        @test length(wires) == 19
        # Each wire is a circle of its radius within the sector. The centers of any pair
        # of wires lie one diameter apart at least.
        @test all(wire -> wire isa Circular && wire.r == a, wires)
        @test all(wire -> wire ⊆ sector, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >= 2a
        for i in 1:19 for j in (i + 1):19)
        @test area(regions(design)[20].shape) ≈ area(sector) - 19π * a^2 rtol = 1e-9
        # The conductor of the data is the sector. Its metal is the 19 wires at their
        # places, with the lays of the round strand.
        region = first(CableData(design).regions)
        @test region.shape == sector
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.electric.ρ / area(sector) ≈
              aluminum.electric.ρ / (π * a^2 * (1 + 18 / ℓ)) rtol = 1e-9
        w = [1; fill(1 / ℓ, 18)] ./ (1 + 18 / ℓ)
        # Disks apart lie at the distance of their centers.
        g = exp(sum(w .^ 2) * log(a * exp(-1 / 4)) +
                2sum(w[i] * w[j] * log(abs(wires[j].at(0) - wires[i].at(0)))
        for i in 1:19 for j in (i + 1):19))
        @test gmr(region.shape, region.material.electric.μᵣ) ≈ g rtol = 1e-9
        # A stranded part refuses the same wires as the round strand declares them.
        wire = Solid(:stranded, Circular(a), aluminum)
        @test_throws "a region inside :stranded_fill must lie within its container" Stranded(
            :stranded_fill, sector, air,
            [wire; repeat(wire, CircularPattern(6; r = 2a));
             repeat(wire, CircularPattern(12; r = 4a))])
    end

    @testset "wires that lie within their container keep their places in a packing" begin
        container = Circular(10.5e-3)
        wire = Solid(:stranded, Circular(1.5e-3), copper)
        courses = [helical.(repeat(wire, CircularPattern(n; r = 3.0e-3k)), LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        round = [wire; courses...]
        @test pack(Circular, container, round) == round
        # The strand that the builder packs and the wires in their fill as they are declared
        # are one cable.
        packed,
        declared = map((
            stranded(copper; shape = Circular(1.5e-3), n = (1, 6, 12, 18),
                lay = LayRatio(12), boundary = container, fill = air),
            Stranded(:stranded_fill, container, air, round))) do strand
            core = Terminal(:core, strand)
            return build(CableDesign, "strand", core,
                Solid(:insulation, offset(core, 1.0e-3), polymer))
        end
        @test [centroid(placed.shape) for placed in regions(packed)] ≈
              [centroid(placed.shape) for placed in regions(declared)]
        for (a, b) in zip(annuli(CableData(packed)), annuli(CableData(declared)))
            @test all(a[k] ≈ b[k] for k in (:r_in, :r_ex))
            @test collect(axial(a)) ≈ collect(axial(b))
            @test a.material.electric.ρ ≈ b.material.electric.ρ &&
                  a.material.electric.μᵣ ≈ b.material.electric.μᵣ
        end
    end

    # A copy is placed by a pattern or at its coordinates, and a conductor is named before or
    # after it is moved or laid. The data are those of the cable, whatever the order.
    #
    # What it guards: before 55e656aa3, a wire stored its turns without the axis that they are
    # about. The turns of one and the same conductor then depended on the order of its
    # declaration, without an error.
    @testset "a conductor has one result, however it is declared" begin
        a = 1.5e-3
        tube(design) = only(conductors(CableData(design)))
        numbers(x) = [
            x.r_in, x.r_ex, axial(x)..., x.material.electric.ρ, x.material.electric.μᵣ]
        same(x, y) = all(isapprox.(numbers(x), numbers(y); rtol = 1e-12))
        strand = stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
            boundary = Circular(3a), fill = air)
        pattern = CircularPattern(6, boundary(strand), boundary(strand))
        places = LineCableModels.placements(pattern, boundary(strand))
        function rope(course)
            core = Terminal(:core,
                Stranded(:rope_fill, Circular(9a), air, [strand; course]))
            return build(CableDesign, "rope", core,
                Solid(:insulation, offset(core, 4.0e-3), polymer))
        end
        lay(course) = helical.(course, LayRatio(14), pattern.r)
        repeated = repeat(strand, pattern)
        placed = [LineCableModels.resolve(at, strand) for at in places]
        @test same(tube(rope(repeated)), tube(rope(placed)))
        @test same(tube(rope(lay(repeated))), tube(rope(lay(placed))))
        alone = tube(build(CableDesign, "strand", Terminal(:core, strand),
            Solid(:insulation, offset(strand, 4.0e-3), polymer)))
        # The members of a rope that lie straight carry a seventh of the current each. Their
        # fields lie in circles apart.
        straight = axial(tube(rope(repeated)))
        @test straight.turns ≈ axial(alone).turns rtol = 1e-12
        @test straight.linkage ≈ axial(alone).linkage / 7 rtol = 1e-12
        # A core moved off the axis of its cable has the field of its own helices. Laid about
        # that axis, it has also that of its lay.
        at = Placement(6a, 0.0, 0.3)
        for core in (LineCableModels.resolve(at, Terminal(:core, strand)),
            Terminal(:core, LineCableModels.resolve(at, strand)),
            Terminal(:core, only(repeat(strand, CircularPattern(1; r = 6a)))))
            for (part, N) in ((core, 0), (helical(core, Pitch(0.2), 6a), 5))
                duct = build(CableDesign, "duct",
                    Enclosure(:duct, Circular(12a), polymer, [part]))
                circles = [(circle.r, circle.at(0)) for (circle, _) in tube(duct).helices]
                @test issetequal(circles, N > 0 ? [(2a, 6a), (6a, 0)] : [(2a, 6a)])
                @test axial(tube(duct)).turns ≈ axial(alone).turns + N rtol = 1e-12
            end
        end
        # A screen of wires is laid and then named, or named and then laid.
        wires = Stranded(:screen_fill, Tubular(10.0e-3, 12.0e-3), air,
            repeat(Solid(:wire, Circular(1.0e-3), copper), CircularPattern(20; r = 11.0e-3)))
        screened(screen) = build(CableDesign, "screened",
            Solid(:insulation, Circular(10.0e-3), polymer), screen,
            Solid(:jacket, offset(screen, 2.0e-3), polymer))
        laid = tube(screened(Terminal(:screen, helical(wires, LayRatio(12), 11.0e-3))))
        @test same(laid, tube(screened(helical(Terminal(:screen, wires), LayRatio(12), 11.0e-3))))
        @test axial(laid).turns ≈ inv(2 * 12 * 11.0e-3) rtol = 1e-12
        # Wires that lie in a container beside their axis keep their helices, whether they
        # are packed there or declared.
        beside = Circular(3.6a, Placement(0.4a, 0.0))
        wire = Solid(:wire, Circular(a), copper)
        course = helical.(repeat(wire, CircularPattern(6; r = 2a)), LayRatio(12), 2a)
        @test pack(Circular, beside, [wire; course]) == [wire; course]
        @test collect(axial(tube(build(
            CableDesign, "beside", Terminal(:core,
                Stranded(:fill, beside, air, [wire; course])))))) ≈
              collect(axial(alone)) rtol = 1e-12
    end

    @testset "a packing places wires of two radii, and regions beside their courses" begin
        container = Rectangular(6.0e-3, 4.6e-3)
        centre = Solid(:centre, Circular(0.95e-3), copper)
        strand = Solid(:wires, Circular(0.85e-3), copper)
        course = helical.(
            repeat(strand, CircularPattern(6, centre.shape, strand.shape)), LayRatio(12),
            centre.shape.r + strand.shape.r)
        design = build(CableDesign, "packed",
            Terminal(:core,
                Stranded(:core_fill, container, air, pack(
                    Circular, container, [centre;
                                          course]))))
        wires = [placed.shape for placed in regions(design)[1:7]]
        @test [wire.r for wire in wires] == [0.95e-3; fill(0.85e-3, 6)]
        @test all(wire -> wire ⊆ container, wires)
        @test all(hypot(wires[i].at.x - wires[j].at.x, wires[i].at.y - wires[j].at.y) >=
                  wires[i].r + wires[j].r
        for i in 1:7 for j in (i + 1):7)
        # The central wire lies straight, and the six others have the overlength of their
        # lay ratio.
        region = first(CableData(design).regions)
        ℓ = sqrt(1 + (π / 12)^2)
        @test region.material.electric.ρ / area(container) ≈
              copper.electric.ρ / (π * (0.95e-3^2 + 6 * 0.85e-3^2 / ℓ)) rtol = 1e-9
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
                [(placed.shape.at.x, placed.shape.at.y) for placed in regions(design)[1:19]]
            end
        # Julia 1.12.7 on x86_64 Linux gave differences of 9e-17 m at most.
        for α in (π / 2, 0.7)
            @test all(hypot((x * cos(α) - y * sin(α) - u, x * sin(α) + y * cos(α) - v)...) <
                      1e-12
            for ((x, y), (u, v)) in zip(places(0.0), places(α)))
        end
    end

    @testset "a packing moves round wires alone" begin
        bars = repeat(Solid(:bars, Rectangular(2.0e-3, 1.0e-3), copper),
            CircularPattern(3; r = 3.0e-3))
        @test pack(Circular, Circular(3.2e-3), bars) == bars
        @test_throws "a region inside :core_fill must lie within its container" Stranded(
            :core_fill, Circular(3.2e-3), air, pack(Circular, Circular(3.2e-3), bars))
        @test build(CableDesign, "bars",
            Terminal(:core,
                Stranded(:core_fill, Circular(4.2e-3), air,
                    pack(Circular, Circular(4.2e-3), bars)))) isa CableDesign
    end

    @testset "a strand off the origin has the field of its lay and of the lays around it" begin
        # A strand of seven wires in a circle about 5 mm.
        wire = Solid(:core, Circular(1.0e-3, Placement(5.0e-3, 0.0)), copper)
        course = [LineCableModels.resolve(Placement(2.0e-3 * cos(θ), 2.0e-3 * sin(θ)), wire)
                  for θ in range(0, 2π; length = 7)[1:6]]
        circle = Circular(3.0e-3, Placement(5.0e-3, 0.0))
        strand = Stranded(:fill, circle, air,
            [wire; helical.(course, LayRatio(12), 2.0e-3; axis = 5.0e-3)])
        turns(part) = axial(only(conductors(CableData(build(
            CableDesign, "strand", Terminal(:core, part)))))).turns
        # Six of the seven wires turn, and each is longer than the straight one by ℓ.
        N, ℓ = inv(pitch(LayRatio(12), 2.0e-3)), overlength(LayRatio(12), 2.0e-3)
        @test turns(strand) ≈ 6N / (ℓ + 6)
        # The strand laid with others about the origin has the turns of that lay too.
        @test turns(helical(strand, LayRatio(20), 5.0e-3)) ≈
              turns(strand) + inv(pitch(LayRatio(20), 5.0e-3))
    end

    # The layouts map the circle around the round strand to the container. The circles of the
    # helices go with it: one center, and one part of the area. The lay of the wires is the
    # declared one on the moved circle, as a ratio or as a length.
    @testset "the circle of a helix moves with the wires that a container moves" begin
        a = 1.05e-3
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 0.0, 1.5e-3, Placement(0, 0))
        wire = Solid(:wire, Circular(a), copper)
        strand = [wire;
                  helical.(repeat(wire, CircularPattern(6; r = 2a)), LayRatio(12), 2a);
                  helical.(repeat(wire, CircularPattern(12; r = 4a)), Pitch(0.1), 4a; dir = -1)]
        for (layout, container) in
            ((Circular, sector), (LineCableModels.PowerDiagram(), sector),
            (LineCableModels.PowerDiagram(), Circular(4.8a, Placement(1.0e-3, 2.0e-3))))
            placed = pack(layout, container, strand)
            @test isempty(first(placed).helices)
            for (before, after) in zip(strand[2:end], placed[2:end])
                (own, declared), (circle, lay) = only(before.helices), only(after.helices)
                @test lay == declared && circle.at(0) ≈ centroid(container)
                @test area(circle) / area(container) ≈ (own.r / 5a)^2 rtol = 1e-12
                @test overlength(after) == overlength(lay, circle.r)
            end
        end
    end

    @testset "a strand keeps its turns under a layer of its conductor" begin
        # What it guards: before 1d9d8bca7, a strand pressed into a sector lost its turns under a
        # layer of the same conductor, without an error. The centroid of a sector is not that of
        # the sector with a layer around it, and only helices about the second one counted.
        sector = LineCableModels.SectorShaped(
            0, 10.0e-3, 2π / 3, 0.0, 1.5e-3, Placement(0, 0))
        for container in (sector, Circular(6.0e-3))
            strand = stranded(copper; shape = Circular(1.05e-3), n = (1, 6, 12),
                lay = LayRatio(12), boundary = container, fill = air)
            tape = Solid(:tape, offset(strand, 0.2e-3), copper)
            alone,
            layered = map((strand, Group(strand, tape))) do part
                return only(conductors(CableData(build(
                    CableDesign, "strand", Terminal(:core, part)))))
            end
            # The strand carries its part of the current, by the conductances.
            share = area(tape.shape) * alone.material.electric.ρ /
                    (copper.electric.ρ * area(boundary(strand)))
            @test axial(layered).turns ≈ axial(alone).turns / (1 + share) rtol = 1e-12
        end
    end

    @testset "a cable of single regions that are not round keeps its cross-sections" begin
        aluminum = Material(:conductor; electric = (; rho = 2.8264e-8, alpha = 0.00429))
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        core = Terminal(:core, Solid(:sector, sector, aluminum))
        layer = Solid(:insulation, offset(core, 1.1e-3), polymer)
        tube = Solid(:screen_tube, offset(layer, 0.2e-3), copper)
        # A layer laid with its core and one laid alone follow one helix.
        together = helical(Group(core, layer, Terminal(:screen, tube)), LayRatio(12), 6.0e-3)
        @test last(together.parts) == helical(Terminal(:screen, tube), LayRatio(12), 6.0e-3)
        circle = Circular(7.0e-3, Placement(centroid(tube)))
        straight,
        laid = map((
            tube, Solid(:screen_tube, tube.shape, copper, [circle => Pitch(0.2)]))) do part
            screen = Terminal(:screen, part)
            return build(CableDesign, "screened_sector", core, layer, screen,
                Solid(:jacket, offset(screen, 2.0e-3), polymer))
        end
        data = CableData(straight)
        # The regions of the data are those of the design, each conductor under the
        # name of its terminal.
        @test [placed.shape for placed in data.regions] ==
              [placed.shape for placed in regions(straight)]
        @test [placed.tag for placed in data.regions] ==
              [:core, :insulation, :screen, :jacket]
        @test [placed.material for placed in data.regions] ==
              [aluminum, polymer, copper, polymer]
        # A lay over the screen turns its current and lengthens its path. Each other value of
        # the data is that of the straight screen.
        turned = CableData(laid)
        (bare, screen), (alone, wound) = conductors(data), conductors(turned)
        @test isempty(screen.helices) && wound.helices == [circle => 5.0]
        @test wound.material.electric.ρ ≈
              overlength(Pitch(0.2), 7.0e-3) * screen.material.electric.ρ rtol = 1e-14
        @test all(f(wound.material.electric) ≈ f(screen.material.electric)
        for f in
            (permittivity, permeability, reference_temperature, temperature_coefficient))
        @test (wound.r_in, wound.r_ex) == (screen.r_in, screen.r_ex)
        @test alone == bare && dielectrics(turned) == dielectrics(data)
        @test [placed.shape for placed in turned.regions] ==
              [placed.shape for placed in data.regions]
        # Tapes wound around the sector in one layer or in two carry their current on one
        # helix. The centroids of the two layers and of the whole differ.
        thin = Solid(:screen_tube, offset(layer, 0.1e-3), copper)
        around = Solid(:screen_tube, offset(thin, 0.1e-3), copper)
        one,
        two = map((tube, Group(thin, around))) do part
            screen = Terminal(:screen,
                helical(part, LayRatio(12), 7.0e-3; axis = centroid(tube)))
            return axial(last(conductors(CableData(
                build(CableDesign, "taped_sector", core, layer, screen)))))
        end
        @test collect(one) ≈ collect(two) rtol = 1e-12
        @test one.linkage ≈ inv(24)^2 rtol = 1e-12
    end

    @testset "an enclosure keeps its fill around the regions of its members" begin
        d = 2 * 28.0e-3 / sqrt(3)
        at = Placement(d, 0.0)
        angles = (0.0, 2π / 3, 4π / 3)
        members = map((:a, :b, :c), angles) do name, θ
            conductor = Terminal(name, Solid(name, Circular(19.5e-3, at), copper))
            return LineCableModels.resolve(Placement(0.0, 0.0, θ),
                Group(conductor, Solid(:insulation, offset(conductor, 8.5e-3), polymer)))
        end
        bundle = Enclosure(:filler, Circular(62.0e-3), polymer, collect(members))
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "pipe_type", bundle, pipe,
            Solid(:jacket, offset(pipe, 5.0e-3), polymer))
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
        # The fill of the enclosure is its container without its three members.
        @test area(placed[7].shape) ≈ π * (62.0e-3^2 - 3 * 28.0e-3^2) rtol = 1e-12
        @test (placed[7].tag, placed[7].shape.outer, placed[7].material) ==
              (:filler, Circular(62.0e-3), polymer)
        @test placed[8] == Solid(:pipe, Tubular(62.0e-3, 62.0e-3 + 3.0e-3), steel)
        @test placed[9] ==
              Solid(:jacket, Tubular(62.0e-3 + 3.0e-3, 62.0e-3 + 3.0e-3 + 5.0e-3), polymer)
        @test sum(region -> area(region.shape), placed) ≈ area(boundary(design)) rtol = 1e-12
        # A rod, an enclosure in the layer around it and a binder around the enclosure.
        wire = Terminal(:core, Solid(:core, Circular(0.5e-3), copper))
        insulated = Group(wire, Solid(:insulation, offset(wire, 0.25e-3), polymer))
        places = [Placement(2.5e-3 * cos(θ), 2.5e-3 * sin(θ)) for θ in angles]
        centre = Solid(:rod, Circular(1.0e-3), polymer)
        layer = Enclosure(:fill, offset(centre, 3.0e-3), air,
            [LineCableModels.resolve(at, insulated) for at in places])
        rod = build(CableDesign, "rod", centre, layer,
            Solid(:binder, offset(layer, 0.2e-3), polymer))
        placed = regions(CableData(rod))
        @test [region.tag for region in placed] ==
              [:core, :insulation, :core, :insulation, :core, :insulation, :fill, :binder]
        @test [region.shape for region in placed[1:2:5]] ==
              [Circular(0.5e-3, at) for at in places]
        # The rod is a part of the filler, one region out to the outline of the layer, the circle of
        # 4 mm.
        @test placed[7].tag == :fill
        @test boundary(placed[7].shape) == Circular(1.0e-3 + 3.0e-3)
        @test area(placed[7].shape) ≈ π * (4.0e-3^2 - 3 * 0.75e-3^2) rtol = 1e-12
        @test placed[8] ==
              Solid(:binder, Tubular(1.0e-3 + 3.0e-3, 1.0e-3 + 3.0e-3 + 0.2e-3), polymer)
    end

    @testset "each copy of a repeat is a member at its placement" begin
        wire = Terminal(:core, Solid(:core, Circular(1.0e-3), copper))
        insulated = Group(wire, Solid(:core_insulation, offset(wire, 0.5e-3), polymer))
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
        @test isempty(conductors(data) ∩ annuli(data))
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
            @test sum(placed -> area(placed.shape), regions(data)) ≈ area(boundary(design)) rtol = 1e-9
            @test [placed.tag
                   for placed in regions(data)
                   if placed.material isa LineCableModels.DataModel.CONDUCTOR] ==
                  [t.name for t in terminals(design)]
            @test length(conductors(data)) == length(terminals(design))
            # A region that the data keep has the cross-section of one region of the
            # design, with the material of that region. A dielectric region also has its
            # tag, and a conductor the name of its terminal.
            kept = [(placed, other)
                    for placed in regions(data)
                    for other in regions(design)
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
        g = LineCableModels.DataModel.gmr(first(wires), copper.electric.μᵣ)
        tube = Circular(d / 2 + a)
        strands(lengths,
            turns) = LineCableModels.DataModel.Strand{Float64}[(; S, material = copper, ℓ,
                                                                   helices = [Circular(d /
                                                                                       2) => N])
                                                               for (S, ℓ, N) in
                                                                   zip(wires, lengths, turns)]
        lumped = LineCableModels.DataModel.equivalent_circuit(
            tube, strands((1.0, 1.0), (0.0, 2.0)))
        # Equal wires share the current. Their resistance is half that of one wire. Their
        # radius is the geometric mean of the radius of one wire and of their distance.
        @test lumped.R ≈ copper.electric.ρ / (2π * a^2) rtol = 1e-14
        @test lumped.g ≈ sqrt(g * d) rtol = 1e-13
        @test lumped.alpha ≈ copper.electric.α rtol = 1e-14
        @test sum(last, lumped.helices) ≈ 1.0 rtol = 1e-14
        # A wire of twice the length takes a third of the current.
        longer = LineCableModels.DataModel.equivalent_circuit(
            tube, strands((1.0, 2.0), (0.0, 3.0)))
        @test longer.R ≈ copper.electric.ρ / (1.5π * a^2) rtol = 1e-14
        @test sum(last, longer.helices) ≈ 1.0 rtol = 1e-14
        # The material gives the tube that resistance and that radius.
        medium = equivalent_material(
            tube, lumped.R, lumped.g, copper.electric.T₀, lumped.alpha)
        @test medium.electric.ρ ≈ lumped.R * area(tube) rtol = 1e-14
        @test LineCableModels.DataModel.gmr(tube, medium.electric.μᵣ) ≈ lumped.g rtol = 1e-12
        @test medium.electric.α == lumped.alpha
    end

    # A strand of a wire and a course of six in a fill, with its insulation. The course is
    # the copies of a wire on a circle, each on its helix.
    @testset "one cable declared in several ways has one equivalent" begin
        centre = Solid(:stranded, Circular(1.0e-3), copper)
        course = helical.(repeat(centre, CircularPattern(6; r = 2.0e-3)), LayRatio(12), 2.0e-3)
        container = Circular(3.5e-3)
        strand = Terminal(:core, Stranded(:stranded_fill, container, air, [centre; course]))
        declared = [
            # The wires in their fill, and the layer around it by its thickness.
            build(CableDesign, "cable", strand,
                Solid(:insulation, offset(strand, 4.0e-3), polymer)),
            # The wires in a group of their own, and the layer by its radii.
            build(CableDesign, "cable", Terminal(:core, Group(strand.part)),
                Solid(:insulation, Tubular(3.5e-3, 3.5e-3 + 4.0e-3), polymer)),
            # The wires packed in their container, in which they lie as they are declared.
            build(CableDesign, "cable",
                Terminal(:core,
                    Stranded(:stranded_fill, container, air,
                        pack(Circular, container, [centre; course]))),
                Solid(:insulation, offset(strand, 4.0e-3), polymer)),
            # The course as a region on each copy of the cross-section of the wire.
            build(CableDesign, "cable",
                Terminal(:core,
                    Stranded(:stranded_fill, container, air,
                        [centre;
                         helical.(
                             [Solid(:stranded, shape, copper)
                              for shape in
                                  repeat(Circular(1.0e-3), CircularPattern(6; r = 2.0e-3))],
                             LayRatio(12), 2.0e-3)])),
                Solid(:insulation, offset(strand, 4.0e-3), polymer)),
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
        # A sector core with its insulation, as a group and by its builders.
        sector = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        cable(shape) =
            let core = Terminal(:core, Solid(:core, shape, copper))
                CableData(build(CableDesign, "sector", core,
                    Solid(:insulation, offset(core, 1.1e-3), polymer)))
            end
        built = CableData(@design "sector" begin
            @terminal :core begin
                core(copper, sector)
            end
            insulation(below, polymer; t = 1.1e-3)
        end)
        @test cable(sector) == built
        @test hash(cable(sector)) == hash(built)
        # The sector by its dimensions and by the curves of its contour computes as one
        # core: the tubes of the two cables are equal.
        drawn = LineCableModels.DataModel.ArcPolygon(
            only(LineCableModels.BaseGeometry.Contour(sector).paths))
        @test annuli(cable(drawn)) == annuli(cable(sector))
        @test cable(drawn).members == cable(sector).members
        # The sector under a screen and a jacket. The screen is one region or a group of
        # layers of one thickness in all. The sector is given by its dimensions or by its
        # curves, and the cable lies about the origin or moved and turned.
        function screened(shape, thicknesses, at)
            core = Terminal(:core, Solid(:core, shape, copper))
            under = Solid(:insulation, offset(core, 1.1e-3), polymer)
            layers = accumulate(thicknesses; init = under) do inner, t
                return Solid(:screen, offset(inner, t), copper)
            end
            screen = Terminal(:screen, Group(layers...))
            jacket = Solid(:jacket, offset(screen, 1.0e-3), polymer)
            return CableData(build(CableDesign, "screened",
                (LineCableModels.resolve(at, part)
                for part in (core, under, screen, jacket))...))
        end
        origin = Placement(0.0, 0.0)
        whole = screened(sector, (0.3e-3,), origin)
        @test whole == CableData(@design "screened" begin
            @terminal :core begin
                core(copper, sector)
            end
            insulation(below, polymer; t = 1.1e-3)
            @terminal :screen begin
                sheath(below, copper; t = 0.3e-3)
            end
            jacket(below, polymer; t = 1.0e-3)
        end)
        for shape in (sector, drawn), at in (origin, Placement(0.3, -1.0, 0.7)),
            thicknesses in ((0.3e-3,), (0.15e-3, 0.15e-3), (0.05e-3, 0.1e-3, 0.15e-3))
            data = screened(shape, thicknesses, at)
            @test length(annuli(data)) == length(annuli(whole)) == 4
            for (a, b) in zip(annuli(data), annuli(whole))
                @test a.r_in ≈ b.r_in rtol = 1e-13
                @test a.r_ex ≈ b.r_ex rtol = 1e-13
                @test a.material.electric.ρ ≈ b.material.electric.ρ rtol = 1e-13
                @test a.material.electric.εᵣ == b.material.electric.εᵣ
                # The geometric mean distances are integrals to a relative 1e-9.
                @test a.material.electric.μᵣ ≈ b.material.electric.μᵣ rtol = 1e-9
            end
        end
        # A wire is the core of a cable in a pipe that lies in a pipe. The wire alone has
        # the data of the wire that fills a container of its own. The place of each region
        # is equal to the last bit.
        wire = Solid(:core, Circular(1.0e-3, Placement(0.1e-3, 0.05e-3)), copper)
        nested = map((wire, Stranded(:core_fill, wire.shape, polymer, [wire]))) do metal
            conductor = Terminal(:core, metal)
            phase = Group(conductor,
                Solid(:insulation, offset(conductor, 0.5e-3), polymer))
            bundle = Enclosure(:inner_fill, Circular(7.0e-3), polymer,
                [LineCableModels.resolve(
                     Placement(4.2e-3 * cos(θ), 4.2e-3 * sin(θ), θ + 0.3), phase)
                 for θ in (0.1, 0.1 + 2π / 3, 0.1 + 4π / 3)])
            pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 0.5e-3), steel))
            inner = Group(bundle, pipe, Solid(:jacket, offset(pipe, 0.5e-3), polymer))
            return CableData(build(CableDesign, "nested",
                Enclosure(:outer_fill, Circular(30.0e-3), air,
                    [LineCableModels.resolve(Placement(10.3e-3, 2.1e-3, 0.7), inner),
                        LineCableModels.resolve(Placement(-10.1e-3, -1.3e-3, -1.1), inner)])))
        end
        @test first(nested) == last(nested)
        # The tube of the core, the turns of its current and one layer.
        tube = only(conductors(first(equivalents)))
        @test tube.r_ex == 3.5e-3
        @test axial(tube).turns > 0
        @test length(dielectrics(first(equivalents))) == 1
    end

    @testset "laid cores are longer than the cable by the overlength of their helix" begin
        wire = Terminal(:core, Solid(:wire, Circular(1.0e-3), copper))
        insulated = Group(wire, Solid(:wire_insulation, offset(wire, 0.5e-3), polymer))
        members = repeat(insulated, CircularPattern(3; r = 6.0e-3))
        straight = CableData(build(CableDesign, "cores",
            Enclosure(:cores_fill, Circular(7.5e-3), air, members)))
        for (lay, dir) in ((LayRatio(12), 1), (Pitch(0.2), -1))
            laid = CableData(build(CableDesign, "cores",
                Enclosure(:cores_fill, Circular(7.5e-3), air, helical.(members, lay, 6.0e-3; dir))))
            ℓ = overlength(lay, 6.0e-3)
            @test ℓ > 1
            @test [row.material.electric.ρ for row in conductors(laid)] ≈
                  ℓ .* [row.material.electric.ρ for row in conductors(straight)] rtol = 1e-14
            # The cores have the helix in common. Every other value of the data is that of
            # the straight cores.
            helix = Circular(6.0e-3) => inv(dir * pitch(lay, 6.0e-3))
            @test all(row.helices == [helix] for row in conductors(laid))
            @test [row.material.electric.μᵣ for row in conductors(laid)] ==
                  [row.material.electric.μᵣ for row in conductors(straight)]
            @test [(row.r_in, row.r_ex) for row in conductors(laid)] ==
                  [(row.r_in, row.r_ex) for row in conductors(straight)]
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

    # The overlength multiplies the electrical resistivity alone.
    @testset "a laid wire keeps the other properties of its material" begin
        metal = Material(:conductor;
            electric = (; rho = 1.7241e-8, eps_r = 2, mu_r = 36, T0 = 25, alpha = 0.0045,
                tan_delta = 1.0e-3),
            thermal = (; rho = 2.5e-3))
        core = Terminal(:core, helical(Solid(:core, Circular(5.0e-3), metal), Pitch(0.2), 5.0e-3))
        laid = only(conductors(CableData(build(CableDesign, "laid", core)))).material
        @test laid.electric.ρ ≈ overlength(Pitch(0.2), 5.0e-3) * metal.electric.ρ
        @test all(getfield(laid.electric, k) === getfield(metal.electric, k) for k in 2:6)
        @test laid.thermal === metal.thermal
    end

    @testset "dielectrics side by side combine by their fractions of the area" begin
        polyester = Material(:insulator;
            electric = (; rho = 1.0e15, eps_r = 3.3, tan_delta = 2.0e-3))
        compound = Material(:insulator;
            electric = (; rho = 1.0e13, eps_r = 2.2, tan_delta = 5.0e-4))
        semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
        composite = equivalent_material([polyester, compound], [0.25, 0.75])
        # The mixture has the thermal properties of none of its materials.
        filled = Material(:insulator; electric = (; rho = 1.0e13, eps_r = 2.2), thermal = (;
            rho = 3.5))
        @test equivalent_material([polyester, filled], [0.25, 0.75]).thermal ==
              LineCableModels.Thermal()
        @test composite isa Material{Float64, :insulator}
        @test 1 / composite.electric.ρ ≈ 0.25 / 1.0e15 + 0.75 / 1.0e13
        @test composite.electric.εᵣ ≈ 0.25 * 3.3 + 0.75 * 2.2
        @test composite.electric.εᵣ * composite.electric.tanδ ≈
              0.25 * 3.3 * 2.0e-3 + 0.75 * 2.2 * 5.0e-4
        @test equivalent_material([polyester, semicon], [0.5, 0.5]) isa
              Material{Float64, :semicon}
        @test equivalent_material([compound], [1.0]) === compound
        # The weighted sums of these fractions give a loss tangent of 0.0004999999999999999.
        @test equivalent_material([compound, compound], [0.3, 0.7]) === compound
    end
end
