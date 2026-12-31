function cases(; r_wire = 0.0425, t_ins = 1.0e-3, eps_ins = 2.3, rho_cu = 1.7241e-8,
        rho_earth_w = 0.1, x2 = 1.0, r_strand = 1.5e-3, w_strand = 3.0e-3,
        t_xlpe = 8.0e-3, mu_steel = 36.6326, rho_earth_c = 100.0, eps_earth_c = 10.0,
        temperature = 20.0, frequencies = last(first(REFERENCES)).frequencies[1:10:end],
        connections = [[:core => 1], [:core => 2]], split_wire = false)
    copper = Material(:conductor; electric = (; rho = rho_cu, alpha = 0.00393))
    library_copper = Material(:conductor;
        electric = (; rho = rho_cu, mu_r = 0.999994, alpha = 0.00393))
    insulation = Material(:insulator; electric = (; rho = 1.97e14, eps_r = eps_ins))
    polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
    semicon = Material(:semicon; electric = (; rho = 1000.0, eps_r = 1000.0))
    steel = Material(:conductor;
        electric = (; rho = 1.7475e-7, mu_r = mu_steel, alpha = 0.0045))
    air = Material(:insulator; electric = (; rho = Inf))
    metal = Terminal(:core, Solid(:core_metal, Circular(r_wire), library_copper))
    metal2 = split_wire ?
             Terminal(:core,
        Solid(:core_metal,
            Circular(measurement(nominal(r_wire), Measurements.uncertainty(r_wire))),
            library_copper)) : metal
    wires = [
        "two_bare_wires" => (build(CableDesign, "bare_wire", metal),
            build(CableDesign, "bare_wire", metal2)),
        "two_insulated_wires" => (
            build(CableDesign, "insulated_wire", metal,
                Solid(:core_insulation, offset(metal, t_ins), insulation)),
            build(CableDesign, "insulated_wire", metal2,
                Solid(:core_insulation, offset(metal2, t_ins), insulation)))]
    result = Pair{String, LineParametersProblem}[case => LineParametersProblem(
                                                     build(CableSystem, [a, b],
                                                         [Placement(0.0, -1.0),
                                                             Placement(x2, -1.0)];
                                                         connections, id = case, line_length = 1.0),
                                                     homogeneous(electric = (;
                                                         rho = rho_earth_w)); frequencies, temperature)
                                                 for (case, (a, b)) in wires]
    for (case, strand) in (("coaxial_circular_strands", Circular(r_strand)),
        ("coaxial_rectangular_strands", Rectangular(w_strand, w_strand)))
        courses = [helical.(
                       repeat(Solid(Symbol(:core_strands_, k), strand, copper),
                           CircularPattern(n; r = 3.0e-3k)),
                       LayRatio(12), 3.0e-3k)
                   for (k, n) in enumerate((6, 12, 18))]
        conductor = Terminal(:core,
            Stranded(:core_fill, Circular(10.5e-3), air,
                [Solid(:core_centre, Circular(1.5e-3), copper); courses...]))
        semicon_inner = Solid(:core_semicon_inner, offset(conductor, 1.0e-3), semicon)
        main = Solid(:core_insulation, offset(semicon_inner, t_xlpe), polymer)
        semicon_outer = Solid(:core_semicon_outer, offset(main, 1.0e-3), semicon)
        shield = Terminal(:sheath,
            Solid(:sheath_copper, Tubular(20.5e-3, 21.5e-3), copper))
        layer = Solid(:sheath_bedding, offset(shield, 3.0e-3), polymer)
        armour = Terminal(:armour,
            Stranded(:armour_fill, offset(layer, 4.0e-3), air,
                helical.(
                    repeat(Solid(:armour_wires, Circular(2.0e-3), steel),
                        CircularPattern(40; r = 26.5e-3)),
                    LayRatio(10), 26.5e-3)))
        design = build(CableDesign, "coaxial", conductor, semicon_inner, main,
            semicon_outer, shield, layer, armour,
            Solid(:armour_jacket, offset(armour, 4.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:core => 1, :sheath => 2, :armour => 3]], id = case,
            line_length = 1000.0)
        push!(result,
            case => LineParametersProblem(system,
                homogeneous(electric = (; rho = rho_earth_c, eps_r = eps_earth_c)); frequencies, temperature))
    end
    return result
end

@testset "Measurement propagation" begin
    inputs = (
        r_wire = (0.0425, 1.0e-4, (1, 2), (1, -1), (1 / 2, -1 / 2)),
        t_ins = (1.0e-3, 2.0e-5, (2,), (1, -1), (1 / 2, -1 / 2)),
        eps_ins = (2.3, 0.05, (2,), (1, -1), (1 / 2, -1 / 2)),
        rho_cu = (1.7241e-8, 1.7e-10, (1, 2, 3, 4), (1, -1), (1 / 2, -1 / 2)),
        rho_earth_w = (0.1, 0.01, (1, 2), (1, -1), (1 / 2, -1 / 2)),
        x2 = (1.0, 1.0e-3, (1, 2), (1, -1), (1 / 2, -1 / 2)),
        r_strand = (1.5e-3, 1.0e-5, (3,), (0, -1, -2), (3 / 2, -2, 1 / 2)),
        w_strand = (3.0e-3, 2.0e-5, (4,), (0, -1, -2), (3 / 2, -2, 1 / 2)),
        mu_steel = (36.6326, 0.5, (3, 4), (1, -1), (1 / 2, -1 / 2)),
        rho_earth_c = (100.0, 10.0, (3, 4), (1, -1), (1 / 2, -1 / 2)),
        eps_earth_c = (10.0, 0.5, (3, 4), (1, -1), (1 / 2, -1 / 2)),
        temperature = (20.0, 2.0, (1, 3), (1, -1), (1 / 2, -1 / 2)))
    nominal_inputs = (t_xlpe = (8.0e-3, 1.0e-4, (3, 4)),)
    without_sensitivity = Set((
        ("two_bare_wires", :rho_cu, :Y),
        ("two_bare_wires", :temperature, :Y),
        ("two_insulated_wires", :rho_cu, :Y),
        ("two_insulated_wires", :x2, :Y),
        ("two_insulated_wires", :eps_ins, :Z),
        ("coaxial_circular_strands", :rho_cu, :Y),
        ("coaxial_circular_strands", :mu_steel, :Y),
        ("coaxial_circular_strands", :temperature, :Y),
        ("coaxial_circular_strands", :r_strand, :Y),
        ("coaxial_rectangular_strands", :w_strand, :Y),
        ("coaxial_rectangular_strands", :rho_cu, :Y),
        ("coaxial_rectangular_strands", :mu_steel, :Y)))
    formulation = CoaxialFormulation()
    references = Dict(REFERENCES)
    for (index, (case, _)) in enumerate(cases())
        reference = references[case]
        @testset "$case" begin
            frequencies = reference.frequencies[1:10:end]
            deterministic = compute(
                LineParametersProblem(reference.system, reference.earth;
                    frequencies, temperature = reference.temperature),
                formulation)
            sources = (;
                (name => measurement(v, σ)
            for (name, (v, σ, which)) in pairs(merge(inputs, nominal_inputs))
            if index in which)...)
            singles = (;
                (name => compute(
                     last(cases(; frequencies, (; name => source)...)[index]),
                     formulation) for (name, source) in pairs(sources))...)
            for (name, (v, σ, which, offsets, weights)) in pairs(inputs)
                index in which || continue
                @testset "$name" begin
                    source = sources[name]
                    result = singles[name]
                    δ = 1e-5 * v
                    perturbed = [compute(
                                     last(cases(; frequencies,
                                         (; name => v + o * δ)...)[index]),
                                     formulation)
                                 for o in offsets]
                    differences = (
                        sum(w * p.Z for (p, w) in zip(perturbed, weights)) / δ,
                        sum(w * p.Y for (p, w) in zip(perturbed, weights)) / δ)
                    for (quantity, Q, Q0, D) in zip((:Z, :Y), (result.Z, result.Y),
                        (deterministic.Z, deterministic.Y), differences)
                        scale = maximum(abs(Q0[i, i, k])
                        for i in axes(Q0, 1) for k in axes(Q0, 3))
                        if (case, name, quantity) in without_sensitivity
                            @test count(abs(part(D[i])) * σ > 1e-9 * scale
                            for i in eachindex(Q) for part in (real, imag)) == 0
                        else
                            @test maximum(
                                abs(Measurements.derivative(part(Q[i]), source) -
                                    part(D[i])) /
                                abs(part(D[i]))
                            for i in eachindex(Q)
                            for part in (real, imag)
                            if abs(part(D[i])) * σ > 1e-9 * scale) <= 1e-5
                        end
                    end
                end
            end
            problem = last(cases(; frequencies, sources...)[index])
            together = @inferred compute(problem, CoaxialFormulation())
            for (Q, Q0) in ((together.Z, deterministic.Z), (together.Y, deterministic.Y))
                @test maximum(maximum(abs, nominal.(Q[:, :, k]) - Q0[:, :, k]) /
                              maximum(abs(Q0[i, i, k]) for i in axes(Q0, 1))
                for k in eachindex(frequencies)) <= 1e-14
            end
            for (Q, quantities) in ((together.Z, [single.Z for single in singles]),
                (together.Y, [single.Y for single in singles]))
                rss = [sqrt(sum(Measurements.uncertainty(part(single[i]))^2
                       for single in quantities))
                       for i in eachindex(Q), part in (real, imag)]
                @test maximum(
                    (abs(Measurements.uncertainty(part(Q[i])) - rss[i, j]) / rss[i, j]
                    for i in eachindex(Q)
                    for (j, part) in enumerate((real, imag))
                    if rss[i, j] > 0); init = 0.0) <= 1e-12
            end
            @test length(Measurements.uncertainty_components(real(together.Z[1, 1, 1]))) ==
                  count(single -> Measurements.uncertainty(real(single.Z[1, 1, 1])) > 0,
                singles)
        end
    end

    # The backward difference follows the feasible wire sizes below the flush radius, with
    # the stencil and bound of the measurement propagation test.
    @testset "a wire flush with its fill has the derivatives of its radius" begin
        v, σ = 1.5e-3, 1.0e-5
        δ = 1e-5 * v
        formulation = CoaxialFormulation()
        result = compute(
            Dict(cases(; r_strand = ForwardDiff.Dual(v, 1.0)))[
            "coaxial_circular_strands"], formulation)
        perturbed = [compute(
                         Dict(cases(; r_strand = v + o * δ))[
                         "coaxial_circular_strands"], formulation) for o in (0, -1, -2)]
        differences = (
            sum(w * p.Z for (p, w) in zip(perturbed, (3 / 2, -2, 1 / 2))) / δ,
            sum(w * p.Y for (p, w) in zip(perturbed, (3 / 2, -2, 1 / 2))) / δ)
        # The conductor keeps the outline of its fill, so the admittance does not follow
        # the radius of a wire.
        Y0 = first(perturbed).Y
        @test count(abs(part(d)) * σ >
                    1e-9 *
                    maximum(abs(Y0[i, i, k]) for i in axes(Y0, 1) for k in axes(Y0, 3))
        for d in last(differences) for part in (real, imag)) == 0
        Q, Q0, D = result.Z, first(perturbed).Z, first(differences)
        scale = maximum(abs(Q0[i, i, k]) for i in axes(Q0, 1) for k in axes(Q0, 3))
        relative = maximum(
            abs(ForwardDiff.partials(part(Q[i]))[1] - part(D[i])) / abs(part(D[i]))
        for i in eachindex(Q)
        for part in (real, imag)
        if abs(part(D[i])) * σ > 1e-9 * scale)
        @test relative <= 1e-5
    end

    @testset "a bare screen has finite values and the derivative of its wire radius" begin
        v, σ = 1.0e-3, 1.0e-5
        δ = 1e-5 * v
        source = measurement(v, σ)
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        air = Material(:insulator; electric = (; rho = Inf))
        designs = map((ForwardDiff.Dual(v, 1.0), source,
            (v + o * δ for o in (0, -1, -2))...)) do rw
            metal = Terminal(:core, Solid(:core, Circular(5.0e-3), copper))
            ins = Solid(:ins, offset(metal, 2.0e-3), polymer)
            build(CableDesign, "bare", metal, ins,
                Terminal(:sheath,
                    Stranded(:sheath_fill, offset(ins, 2.0e-3), air,
                        helical.(
                            repeat(Solid(:w, Circular(rw), copper),
                                CircularPattern(20; r = 8.0e-3)),
                            LayRatio(10), 8.0e-3))))
        end
        results = map(designs) do design
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1, :sheath => 2]], id = "bare", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                frequencies = [50.0, 1.0e5])
            compute(problem, CoaxialFormulation())
        end
        # No layer lies around the screen, which is the last part of the cable.
        @test all(last(annuli(data)) == last(conductors(data))
        for data in CableData.(designs[1:3]))
        @test all(isfinite(ForwardDiff.value(part(q))) &&
                  isfinite(ForwardDiff.partials(part(q))[1])
        for Q in (results[1].Z, results[1].Y) for q in Q for part in (real, imag))
        @test all(isfinite(nominal(part(q))) &&
                  isfinite(Measurements.uncertainty(part(q)))
        for Q in (results[2].Z, results[2].Y) for q in Q for part in (real, imag))
        perturbed = results[3:5]
        D = sum(w * p.Z for (p, w) in zip(perturbed, (3 / 2, -2, 1 / 2))) / δ
        Q0 = first(perturbed).Z
        scale = maximum(abs(Q0[i, i, k]) for i in axes(Q0, 1) for k in axes(Q0, 3))
        for Q in (
            map(
                q -> complex(ForwardDiff.partials(real(q))[1],
                    ForwardDiff.partials(imag(q))[1]),
                results[1].Z),
            map(
                q -> complex(Measurements.derivative(real(q), source),
                    Measurements.derivative(imag(q), source)),
                results[2].Z))
            relative = maximum(abs(part(Q[i]) - part(D[i])) / abs(part(D[i]))
            for i in eachindex(Q)
            for part in (real, imag)
            if abs(part(D[i])) * σ > 1e-9 * scale)
            @test relative <= 1e-5
        end
    end

    @testset "a bare stranded core has the derivatives of its wire radius" begin
        v, σ = 1.5e-3, 1.0e-5
        δ = 1e-5 * v
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        results = map((ForwardDiff.Dual(v, 1.0),
            (v + o * δ for o in (0, -1, -2))...)) do rw
            design = build(CableDesign, "bare_stranded",
                Terminal(:core,
                    Stranded(:fill, Circular(4.5e-3), air,
                        [Solid(:centre, Circular(1.5e-3), copper);
                         helical.(
                             repeat(Solid(:w, Circular(rw), copper),
                                 CircularPattern(6; r = 3.0e-3)),
                             LayRatio(12), 3.0e-3)])))
            system = build(CableSystem, [design], [Placement(0.0, 10.0)];
                connections = [[:core => 1]], id = "bare_stranded", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                frequencies = [50.0, 1.0e5])
            compute(problem, CoaxialFormulation())
        end
        result, perturbed = first(results), results[2:4]
        differences = (
            sum(w * p.Z for (p, w) in zip(perturbed, (3 / 2, -2, 1 / 2))) / δ,
            sum(w * p.Y for (p, w) in zip(perturbed, (3 / 2, -2, 1 / 2))) / δ)
        # The conductor keeps the outline of its fill, so the admittance does not follow
        # the radius of a wire.
        Y0 = first(perturbed).Y
        @test count(abs(part(d)) * σ >
                    1e-9 *
                    maximum(abs(Y0[i, i, k]) for i in axes(Y0, 1) for k in axes(Y0, 3))
        for d in last(differences) for part in (real, imag)) == 0
        Q, Q0, D = result.Z, first(perturbed).Z, first(differences)
        scale = maximum(abs(Q0[i, i, k]) for i in axes(Q0, 1) for k in axes(Q0, 3))
        relative = maximum(
            abs(ForwardDiff.partials(part(Q[i]))[1] - part(D[i])) / abs(part(D[i]))
        for i in eachindex(Q)
        for part in (real, imag)
        if abs(part(D[i])) * σ > 1e-9 * scale)
        @test relative <= 1e-5
    end

    @testset "a wire flush with its fill has finite values and uncertainties" begin
        problem = Dict(cases(; r_strand = measurement(1.5e-3, 1.0e-5),
            frequencies = [50.0, 1.0e3, 1.0e5]))["coaxial_circular_strands"]
        result = compute(problem, formulation)
        for Q in (result.Z, result.Y)
            @test all(isfinite(nominal(part(q))) &&
                      isfinite(Measurements.uncertainty(part(q)))
            for q in Q for part in (real, imag))
        end
    end

    @testset "Repeated source" begin
        connections = [[:core => 1], [:core => 1]]
        one_source = compute(
            last(first(cases(; connections,
                r_wire = measurement(0.0425, 1e-4)))), formulation)
        two_sources = compute(
            last(first(cases(; connections, split_wire = true,
                r_wire = measurement(0.0425, 1e-4)))),
            formulation)
        @test maximum(abs(Measurements.uncertainty(part(one_source.Z[1, 1, k])) /
                          Measurements.uncertainty(part(two_sources.Z[1, 1, k])) -
                          sqrt(2)) /
                      sqrt(2) for k in axes(one_source.Z, 3) for part in (real, imag)) <=
              1e-12
        @test all(length(Measurements.uncertainty_components(part(one_source.Z[1, 1, k]))) ==
                  1 &&
                  length(Measurements.uncertainty_components(
                      part(two_sources.Z[1, 1, k]))) == 2
        for k in axes(one_source.Z, 3) for part in (real, imag))
    end

    # The cores of a pipe-type cable at a measured radius, 120° apart in a steel pipe. Each member
    # lies on the centroid of its core, so its radii and its matrices take the spread of that
    # radius alone.
    @testset "the members of a pipe at a measured core radius" begin
        r = measurement(19.5e-3, 1.0e-4)
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
        steel = Material(:conductor;
            electric = (; rho = 7.0e-8, mu_r = 10.0, alpha = 0.0045))
        d = 2 * 28.0e-3 / sqrt(3)
        members = map(zip((:a, :b, :c), (0.0, 2π / 3, 4π / 3))) do (n, θ)
            conductor = Terminal(n, Solid(n, Circular(r), copper))
            return LineCableModels.resolve(Placement(d * cos(θ), d * sin(θ)),
                Group(conductor,
                    Solid(Symbol(n, :_insulation), offset(conductor, 28.0e-3 - r),
                        polymer)))
        end
        bundle = Enclosure(:fill, Circular(62.0e-3), polymer, members)
        pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "pipe", bundle, pipe,
            Solid(:coating, offset(pipe, 5.0e-3), polymer))
        input = CableData(design)
        @test all(isfinite(Measurements.uncertainty(radius))
        for radii in
            (
            getproperty.(conductors(input), :r_in), getproperty.(conductors(input), :r_ex),
            getproperty.(dielectrics(input), :r_in), getproperty.(dielectrics(input), :r_ex))
        for radius in radii)
        @test all(Measurements.value(r_e) == Measurements.value(r) &&
                  Measurements.uncertainty(r_e) == Measurements.uncertainty(r)
        for r_e in getproperty.(conductors(input)[1:3], :r_ex))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:a => 1, :b => 2, :c => 3, :pipe => 4]], id = "pipe", line_length = 1.0)
        problem = LineParametersProblem(
            system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
            frequencies = [50.0, 1.0e3, 1.0e5])
        for order in (0, 20)
            result = compute(problem,
                CoaxialFormulation(internal_impedance = :schelkunoff1934 => (; order),
                    shunt = :series => (; order)))
            @test all(isfinite(Measurements.uncertainty(part(q)))
            for Q in (result.Z, result.Y) for q in Q for part in (real, imag))
        end
    end

    # A core of seven wires in a steel pipe at a measured wire radius, at the three positions of
    # a three-core cable.
    @testset "a member of seven wires at a measured wire radius" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.5))
        steel = Material(:conductor;
            electric = (; rho = 7.0e-8, mu_r = 10.0, alpha = 0.0045))
        function stranded(r, θ; order)
            strand = Terminal(:a,
                Stranded(:a_fill, Circular(3r), polymer,
                    [Solid(:a_centre, Circular(r), copper);
                     repeat(Solid(:a_wires, Circular(r), copper),
                         CircularPattern(6; r = 2r))]))
            member = Group(strand, Solid(:a_insulation, offset(strand, 3.0e-3), polymer))
            bundle = Enclosure(:fill, Circular(45.0e-3), polymer,
                [LineCableModels.resolve(
                    Placement(22.0e-3 * cos(θ), 22.0e-3 * sin(θ)), member)])
            pipe = Terminal(:pipe, Solid(:pipe, offset(bundle, 3.0e-3), steel))
            design = build(CableDesign, "stranded", bundle, pipe,
                Solid(:coating, offset(pipe, 5.0e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:a => 1, :pipe => 2]], id = "stranded", line_length = 1.0)
            problem = LineParametersProblem(
                system, homogeneous(electric = (; rho = 100.0, eps_r = 10.0));
                frequencies = [50.0])
            return compute(problem,
                CoaxialFormulation(internal_impedance = :schelkunoff1934 => (; order),
                    shunt = :series => (; order)))
        end
        for θ in (0.0, 2π / 3, 4π / 3), order in (0, 20)

            result = stranded(measurement(3.0e-3, 1.0e-5), θ; order)
            @test all(isfinite(nominal(part(q))) &&
                      isfinite(Measurements.uncertainty(part(q)))
            for Q in (result.Z, result.Y) for q in Q for part in (real, imag))
        end
    end

    @testset "a pressed strand at a measured wire radius and a measured container" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        function μ(a, R)
            design = build(CableDesign, "pressed",
                Terminal(:core,
                    stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                        boundary = Circular(R), fill = air,
                        packing = PowerDiagram())))
            return first(conductors(LineCableModels.CableData(design))).material.electric.μᵣ
        end
        a, R = 1.05e-3, 2.8 * 1.05e-3
        # The uncertainty is the derivative times the uncertainty of the radius. Julia
        # 1.12.7 on x86_64 Linux gave relative differences of 1.8e-8 at most against
        # central differences at h = 1e-5 of the radius.
        for (f, x) in ((x -> μ(x, R), a), (x -> μ(a, x), R))
            h = 1e-5 * x
            @test Measurements.uncertainty(f(measurement(x, 1e-3 * x))) ≈
                  abs(f(x + h) - f(x - h)) / 2h * 1e-3 * x rtol = 1e-6
        end
    end

    @testset "a packed strand at a measured wire radius and a measured container" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        function μ(a, R)
            sector = LineCableModels.SectorShaped(
                0, R, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
            design = build(CableDesign, "packed",
                Terminal(:core,
                    stranded(
                        copper; shape = Circular(a), n = (1, 6, 12), lay = LayRatio(12),
                        boundary = sector, fill = air)))
            return first(conductors(LineCableModels.CableData(design))).material.electric.μᵣ
        end
        a, R = 1.0e-3, 10.24e-3
        # The uncertainty is the derivative times the uncertainty of the radius. Julia
        # 1.12.7 on x86_64 Linux gave relative differences of 1.2e-8 at most against
        # central differences at h = 1e-7 of the radius.
        for (f, x) in ((x -> μ(x, R), a), (x -> μ(a, x), R))
            h = 1e-7 * x
            @test Measurements.uncertainty(f(measurement(x, 1e-3 * x))) ≈
                  abs(f(x + h) - f(x - h)) / 2h * 1e-3 * x rtol = 1e-6
        end
    end

    @testset "the circuits of a line of measured length" begin
        line = compute(
            flat_problem(; frequencies = [50.0, 1.0e3], grounded = false), CoaxialFormulation())
        # One of three minor sections has a measured length.
        sequences(M, ℓ) = fortescue(M(crossbonded(line, [ℓ, 500.0, 500.0], :sheath)))
        for model in (ExactPi, NominalPi)
            circuit = @inferred sequences(model, measurement(600.0, 10.0))
            at, up, down = (sequences(model, 600.0 + h) for h in (0, 1, -1))
            for quantity in (first ∘ resistance, last ∘ reactance, last ∘ susceptance),
                i in 1:3

                value = quantity(circuit)[i, i, :]
                @test nominal.(value) ≈ quantity(at)[i, i, :]
                @test Measurements.uncertainty.(value) ≈
                      10 .* abs.(quantity(up) - quantity(down))[i, i, :] ./ 2 rtol = 1e-6
            end
        end
    end

    @testset "JET" begin
        Engine = LineCableModels.Engine
        sources = (;
            (name => measurement(v, σ)
        for (name, (v, σ, which)) in pairs(inputs) if 2 in which)...)
        problem = last(cases(; sources...)[2])
        input = coaxial_input(problem)
        options = LineCableModels.ComputationOptions(Engine.LCMBackend, typeof(formulation); trace = true)
        state = Engine.init(problem, formulation, options)
        JET.@test_opt target_modules=(LineCableModels,) Engine.solve!(state)
        # The check reads the nominal values of an uncertain problem.
        given = @inferred Engine.domain(problem, formulation.options)
        tubes = @inferred Engine.domain(input, problem)
        presented = merge(given, tubes)
        @test all(eltype(presented[key]) === Float64 for key in keys(presented))
        @test (@inferred LineCableModels.validate(presented, formulation)) === presented
        JET.@test_opt target_modules=(LineCableModels,) Engine.domain(problem, formulation.options)
        JET.@test_opt target_modules=(LineCableModels,) Engine.domain(input, problem)
        JET.@test_opt target_modules=(LineCableModels,) LineCableModels.validate(presented, formulation)
    end
end
