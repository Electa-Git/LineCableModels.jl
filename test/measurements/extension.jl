using LineCableModels: nominal
using SpecialFunctions: besselix, besselkx, besseljx, besselk

@testset "Measurements extension" begin
    @test nominal(measurement(1.0, 0.1)) === 1.0
    @test nominal(complex(1.0 ± 0.1, 2.0 ± 0.2)) === complex(1.0, 2.0)

    @testset "the distance of a point measured about the origin is zero, with no spread" begin
        d = distance(Placement(0.0 ± 1.0e-4, 0.0))
        @test Measurements.value(d) == 0 && Measurements.uncertainty(d) == 0
    end

    # The wires had two number types, that of the lay and that of the bare wire. The strand was
    # refused with the message that its wires are not round.
    @testset "a pressed strand takes a lay ratio with an uncertainty" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        q, a = 12.0 ± 0.5, 1.5e-3
        core = Terminal(:core,
            stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(q),
                boundary = Circular(2.8a), packing = PowerDiagram()))
        region = first(LineCableModels.CableData(build(CableDesign, "pressed", core)).regions)
        resistance = resistivity(region.material.electric) / area(region.shape)
        expected = 1.7241e-8 / (π * a^2 * (1 + 6 / sqrt(1 + (π / q)^2)))
        @test Measurements.value(resistance) ≈ Measurements.value(expected) rtol = 1e-7
        @test Measurements.uncertainty(resistance) ≈ Measurements.uncertainty(expected) rtol = 1e-6
    end

    @testset "two dielectrics of equal and independent permittivities stay two" begin
        layer() = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3 ± 0.1))
        medium = layer()
        spread(media) = Measurements.uncertainty(
            LineCableModels.DataModel.equivalent_material(media, [0.5, 0.5]).electric.εᵣ)
        @test layer() == layer()
        @test spread([medium, medium]) ≈ 0.1
        @test spread([layer(), layer()]) ≈ 0.1 / sqrt(2)
    end

    @testset "two strips of equal and independent widths have independent radii" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        strip(x, w) = Solid(:strip, Rectangular(w, 1.0e-3, Placement(x, 0.0)), copper)
        function spread(a, b)
            pair = Stranded(:fill, Circular(5.0e-3), air, [
                strip(-2.0e-3, a), strip(2.0e-3, b)])
            return Measurements.uncertainty(LineCableModels.DataModel.equivalent_circuit(
                LineCableModels.boundary(pair), LineCableModels.DataModel.strands(pair)).g)
        end
        # The radius of the pair depends on the two widths alike.
        w = 2.0e-3 ± 1.0e-5
        @test spread(w, 2.0e-3 ± 1.0e-5) ≈ spread(w, w) / sqrt(2)
    end

    exact_outlines = (
        "sector" => SectorShaped(
            0, 10.0e-3, 2π / 3, 2.0e-3 / sqrt(3), 1.5e-3, Placement(0, 0)),
        "ellipse" => Elliptic(6.0e-3, 4.0e-3),
        "rectangle" => Rectangular(8.0e-3, 4.0e-3))
    @testset "a layer of measured thickness lies around an exact $name" for (name, shape) in
                                                                            exact_outlines

        layer = offset(shape, 0.5e-3 ± 1.0e-6)
        exact = offset(shape, 0.5e-3)
        @test eltype(layer) == Measurement{Float64}
        @test Measurements.value(area(layer)) ≈ area(exact)
        @test Measurements.uncertainty(area(layer)) > 0
    end

    let copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393)),
        air = Material(:insulator; electric = (; rho = 1.0e14)), δ = 0.0 ± 1.0e-6

        function wired(fill, wire)
            return Terminal(:core,
                Stranded(:fill, Circular(fill), air,
                    repeat(Solid(:wire, Circular(wire), copper),
                        CircularPattern(6; r = 2.0e-3))))
        end
        rod(tag, r) = Terminal(tag, Solid(tag, Circular(r), copper))
        r, w, x = 3.0e-3, 0.9e-3, 10.0e-3
        a, b = Placement(x, 0.0), Placement(-x, 0.0)
        cases = (
            "a core with an exact fill around measured wires" => (a => wired(r, w + δ),),
            "a core with a measured fill around exact wires" => (a => wired(r + δ, w),),
            "an exact core and a measured core" => (a => rod(:a, r), b => rod(:b, r + δ)),
            "a core at a measured placement" => (Placement(x + δ, 0.0) => wired(r, w),),
            "an exact core and a core at a measured placement" => (
                a => rod(:a, r), Placement(-x + δ, 0.0) => rod(:b, r)))
        @testset "a filler around $name has the measured type in each of its regions" for (
            name,
            components) in cases

            design = build(CableDesign, name,
                Enclosure(:filler, Circular(30.0e-3), air,
                    [LineCableModels.resolve(at, part) for (at, part) in components]))
            @test eltype(design) == typeof(δ)
            @test all(placed -> eltype(placed.shape) == typeof(δ), regions(design))
            @test LineCableModels.CableData(design) isa LineCableModels.CableData
        end
    end

    z = 0.8 + 0.6im
    σ = 0.01
    h = 1e-6
    for ν in (0, 1)
        I = besselix(ν, z)
        K = besselkx(ν, z)
        J = besseljx(ν, z)
        dI = ν == 0 ? besselix(1, z) : besselix(0, z) - besselix(1, z) / z
        dK = ν == 0 ? -besselkx(1, z) : -besselkx(0, z) - besselkx(1, z) / z
        dJ = ν == 0 ? -besseljx(1, z) : besseljx(0, z) - besseljx(1, z) / z
        dK_plain = ν == 0 ? -besselk(1, z) : -besselk(0, z) - besselk(1, z) / z
        for (f, dx, dy) in ((besselix, dI - sign(real(z)) * I, im * dI),
            (besselkx, K + dK, im * (K + dK)),
            (besseljx, dJ, im * dJ - sign(imag(z)) * J),
            (besselk, dK_plain, im * dK_plain))
            for (argument, direction, derivative) in
                ((complex(measurement(0.8, σ), 0.6), 1.0, dx),
                (complex(0.8, measurement(0.6, σ)), im, dy))
                result = f(ν, argument)
                @test nominal(result) === f(ν, z)
                difference = (f(ν, z + h * direction) - f(ν, z - h * direction)) / (2h)
                for (part, expected, finite) in
                    ((real(result), abs(real(derivative)) * σ, abs(real(difference)) * σ),
                    (imag(result), abs(imag(derivative)) * σ, abs(imag(difference)) * σ))
                    actual = Measurements.uncertainty(part)
                    @test actual ≈ expected rtol=1e-12
                    @test actual ≈ finite rtol=1e-7
                end
            end
        end
    end

    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8 ± 1.7241e-10, alpha = 0.00393))
    design = build(CableDesign, "bare_wire",
        Terminal(:core, Solid(:core_metal, Circular(0.0425), copper)))
    @test eltype(design) === Measurement{Float64}

    reference = last(first(REFERENCES))
    copper = Material(:conductor;
        electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393))
    wire = build(CableDesign, "bare_wire",
        Terminal(:core, Solid(:core_metal, Circular(0.0425 ± 1e-4), copper)))
    system = build(CableSystem, [wire, wire],
        [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
    frequencies = reference.frequencies[1:2]
    problem = LineParametersProblem(system, homogeneous(electric = (; rho = 0.1 ± 0.01)); frequencies)
    deterministic = LineParametersProblem(reference.system, reference.earth; frequencies)
    mapped = map(x -> Float64(nominal(x)), problem)
    @test mapped isa LineParametersProblem{Float64}
    @test mapped.temperature == deterministic.temperature
    @test mapped.frequencies == deterministic.frequencies
    @test mapped.earth.layers == deterministic.earth.layers
    @test mapped.system == deterministic.system

    reference = last(REFERENCES[2])
    problem = LineParametersProblem(
        reference.system, homogeneous(electric = (; rho = 0.1 ± 0.01));
        frequencies = reference.frequencies[1:50:end])
    result = @inferred compute(problem, CoaxialFormulation())
    @test result isa LineParameters{Measurement{Float64}}

    layered = LineParametersProblem(reference.system,
        EarthModel((
            EarthLayer(electric = (; rho = measurement(Inf))), EarthLayer(
                electric = (; rho = 50.0 ± 1.0, eps_r = 4.0), thickness = 1.0),
            EarthLayer(electric = (; rho = 2000.0 ± 0.0, eps_r = 30.0), thickness = 20.0), EarthLayer(
                electric = (; rho = 10.0 ± 0.0, eps_r = 60.0), thickness = 3.0),
            EarthLayer(electric = (; rho = 300.0 ± 0.0, eps_r = 8.0)))); frequencies = [1.0e6])
    result = @test_logs (:warn, r"the equivalent earth of :xue2021") compute(
        layered, CoaxialFormulation(equivalent_earth = :xue2021))
    @test result isa LineParameters{Measurement{Float64}}

    ro, apex = measurement(10.0e-3, 1.0e-5), measurement(0.0, 1.0e-4)
    A = area(LineCableModels.SectorShaped(0, ro, 2π / 3, apex, 0, Placement(0, 0)))
    @test Measurements.value(A) ≈ π * 1.0e-4 / 3 rtol = 1e-12
    @test Measurements.uncertainty_components(A)[(apex.val, apex.err, apex.tag)] ≈
          sqrt(3) * 10.0e-3 * 1.0e-4 rtol = 1e-9
    sharp = LineCableModels.SectorShaped(0, 10.0e-3, 2π / 3, 0, measurement(0.0, 1.0e-5),
        Placement(0, 0))
    @test Measurements.value(area(sharp)) ≈ π * 1.0e-4 / 3 rtol = 1e-12
    @test Measurements.uncertainty(area(sharp)) == 0
    @test length(first(LineCableModels.BaseGeometry.Contour(sharp).paths)) ==
          length(first(LineCableModels.BaseGeometry.Contour(
        LineCableModels.SectorShaped(0, 10.0e-3, 2π / 3, 0, 0, Placement(0, 0))).paths))

    @testset "the surfaces of a conductor at a harmonic order carry the uncertainty of its data" begin
        # Measured: the nominal record within 9.4e-16 of the record of the nominal data.
        # A steel pipe, a solid of aluminum and a copper sheath: radii in m, resistivity in Ω·m and
        # relative permeability.
        formula = LineCableModels.Engine.InternalImpedance.Formula(Val(:schelkunoff1934))
        cases = ((62.0e-3, 65.0e-3, 7.0e-8, 10.0), (0.0, 19.5e-3, 3.365e-8, 1.0),
            (20.5e-3, 21.5e-3, 1.7241e-8, 1.0))
        for (r_in, r_ex, ρ, μ_r) in cases, n in (1, 3, 20), f in (50.0, 1.0e5)
            s = complex(measurement(0.0, 0.0), measurement(2π * f, 0.0))
            surface = formula(n, ring(measurement(r_in, 0.0), measurement(r_ex, 1.0e-5)),
                complex(inv(measurement(ρ, 1.0e-9))),
                s * (LineCableModels.μ₀ * measurement(μ_r, 0.0)))
            reference = formula(n, ring(r_in, r_ex), complex(inv(ρ)),
                im * (2π * f) * (LineCableModels.μ₀ * μ_r))
            @test isapprox(nominal(surface.outer), reference.outer; rtol = 1.0e-14)
            @test Measurements.uncertainty(real(surface.outer)) > 0
        end
    end
end
