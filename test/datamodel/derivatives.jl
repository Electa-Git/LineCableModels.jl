using LineCableModels.BaseGeometry: Contour, Arc, parameter, power_diagram
using LineCableModels.DataModel: SectorShaped

@testset "DataModel derivatives" begin
    # The angle of a placement turns the start of each arc. About its center, every point of
    # an arc lies at the radius, and the far point of a sector at its outer radius.
    @testset "a centered shape carries the derivatives of its radii at any angle" begin
        turns = [Placement(0.0, 0.0, 2π * k / 96) for k in 0:95]
        @test all(at -> far(Circular(0.0425, at)) === 0.0425, turns)
        @test all(at -> ForwardDiff.derivative(r -> far(Circular(r, at)), 0.01) == 1, turns)
        @test all(at -> ForwardDiff.derivative(r -> far(Tubular(5e-3, r, at)), 0.01) == 1,
            turns)
        @test all(at -> ForwardDiff.derivative(r -> distance(Circular(r, at)), 0.01) == 0,
            turns)
        @test all(
            at -> ForwardDiff.derivative(r -> distance(Tubular(r, 2e-2, at)), 0.01) == 1,
            turns)
        @test all(
            at -> isapprox(
                ForwardDiff.derivative(
                    r -> far(SectorShaped(5e-3, r, 2π / 3, 0, 0, at)), 0.01),
                1;
                rtol = 4eps()),
            turns)
    end

    @testset "a shape off the origin carries the derivative of its radius" begin
        at = Placement(0.05, 0.0)
        @test ForwardDiff.derivative(r -> far(Circular(r, at)), 0.01) == 1
        @test ForwardDiff.derivative(r -> distance(Circular(r, at)), 0.01) == -1
    end

    @testset "the distance of a placement is the hypot of its position" begin
        for (x, y) in ((0.0, 0.0), (-0.0, 0.0), (0.0, -0.0), (3e-3, -4e-3), (1e-300, 0.0))
            @test distance(Placement(x, y)) === hypot(x, y)
        end
    end

    @testset "a contour about the origin carries the derivatives of its radii" begin
        @test ForwardDiff.derivative(r -> far(Contour(Circular(r))), 0.01) == 1
        @test ForwardDiff.derivative(r -> distance(Contour(Tubular(1e-3, r))), 2e-3) == 0
        @test ForwardDiff.derivative(
            r -> distance(Contour(SectorShaped(0, r, π / 3, 0, 0, Placement(0, 0)))), 10e-3) ==
              0
    end

    @testset "a sector with its apex on the origin has a finite derivative of its distance" begin
        @test isfinite(ForwardDiff.derivative(
            r -> distance(SectorShaped(0, r, 2π / 3, 0, 0, Placement(0, 0))), 10e-3))
    end

    @testset "a center on the origin has a zero derivative of its distance" begin
        @test ForwardDiff.derivative(s -> distance(Placement(s, 0.0)), 0.0) == 0
    end

    # Julia 1.12.7 with ForwardDiff 1.4.7 on x86_64 Linux gave relative differences of
    # 1.2e-15 at 50 Hz. Base divides a ComplexF64 by its own algorithm and a complex of dual
    # numbers by the generic one. Their quotients differ by up to 2.2e-16.
    @testset "a tube at zero inner radius has the solid value and zero derivative" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        solid,
        tube = map((Circular(10e-3), Tubular(ForwardDiff.Dual(0.0, 1.0), 10e-3))) do shape
            design = build(CableDesign, "solid_tube",
                Terminal(:core, Solid(:core_metal, shape, copper)),
                Solid(:ins, offset(shape, 8e-3), polymer))
            system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                connections = [[:core => 1]], id = "solid_tube", line_length = 1000.0)
            return compute(
                LineParametersProblem(system, homogeneous(electric = (; rho = 100.0));
                    frequencies = [50.0]), CoaxialFormulation())
        end
        for (Q, Q0) in ((tube.Z, solid.Z), (tube.Y, solid.Y)), part in (real, imag)

            @test ForwardDiff.value(part(Q[1, 1, 1])) ≈ part(Q0[1, 1, 1]) rtol=2e-15
            @test ForwardDiff.partials(part(Q[1, 1, 1]))[1] == 0
        end
    end

    # On Julia 1.12.7, x86_64 Linux, indices 2, 3, 37, 204 and 399 gave negative
    # residues in the 400-radius scan. ForwardDiff 1.4.7 at 50 Hz and h = 1e-5r
    # gave a maximum relative error of 8.90e-10 against central differences.
    @testset "a solid core off the origin carries its radius derivative" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        polymer = Material(:insulator; electric = (; rho = 1.0e14, eps_r = 2.3))
        for r in range(1e-3, 60e-3; length = 400)[[1, 2, 3, 37, 204, 399, 400]]
            h = 1e-5 * r
            zr, zx,
            zp,
            zm = map(((ForwardDiff.Dual(r, 1.0),
                    ForwardDiff.Dual(20e-3 + r, 1.0)),
                (r, ForwardDiff.Dual(20e-3 + r, 1.0)),
                (r + h, 20e-3 + r + h), (r - h, 20e-3 + r - h))) do (radius, x)
                metal = Circular(radius, Placement(x, 0.0))
                design = build(CableDesign, "solid_core",
                    Terminal(:core, Solid(:core_metal, metal, copper)),
                    Solid(:ins, offset(metal, 8e-3), polymer))
                system = build(CableSystem, [design], [Placement(0.0, -1.0)];
                    connections = [[:core => 1]], id = "solid_core", line_length = 1000.0)
                return compute(
                    LineParametersProblem(system, homogeneous(electric = (; rho = 100.0));
                        frequencies = [50.0]),
                    CoaxialFormulation()).Z[1, 1, 1]
            end
            difference = (zp - zm) / (2h)
            for part in (real, imag)
                @test abs(ForwardDiff.partials(part(zr))[1] / part(difference) - 1) <= 1e-9
                @test ForwardDiff.partials(part(zx))[1] == 0
            end
        end
    end

    let copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393)),
        air = Material(:insulator; electric = (; rho = 1.0e14)),
        δ = ForwardDiff.Dual(0.0, 1.0)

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
            "a core with an exact fill around dual wires" => (a => wired(r, w + δ),),
            "a core with a dual fill around exact wires" => (a => wired(r + δ, w),),
            "an exact core and a dual core" => (a => rod(:a, r), b => rod(:b, r + δ)),
            "a core at a dual placement" => (Placement(x + δ, 0.0) => wired(r, w),),
            "an exact core and a core at a dual placement" => (
                a => rod(:a, r), Placement(-x + δ, 0.0) => rod(:b, r)))
        @testset "a filler around $name has the dual type in each of its regions" for (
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

    @testset "the parameter of an arc at its start has the derivative of the angle" begin
        arc = Arc(Placement(0.0, 0.0, 3π / 2), 5.0e-3, π / 4)
        @test ForwardDiff.derivative(θ -> parameter(arc, θ), 3π / 2) ≈ 4 / π rtol = 1e-15
    end

    @testset "a cell with a face through the origin has finite derivatives" begin
        cells = power_diagram(Contour(Circular(ForwardDiff.Dual(3.0e-3, 1.0))),
            [complex(ForwardDiff.Dual(x, 0.0), ForwardDiff.Dual(0.0, 0.0))
             for x in (-1.0e-3, 1.0e-3)],
            fill(ForwardDiff.Dual(0.0, 0.0), 2))
        @test all(ForwardDiff.partials(area(cell))[1] ≈ π * 3.0e-3 for cell in cells)
    end

    # Julia 1.12.7 with ForwardDiff 1.4.7 on x86_64 Linux gave relative differences of at
    # most 5.0e-9 against central differences at h = 1e-5 of the radius.
    @testset "a pressed strand carries the derivatives of its wires and its container" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        # The relative permeability in the data of the strand reads the places of the
        # pressed wires.
        function μ(a, R)
            design = build(CableDesign, "pressed",
                Terminal(:core,
                    stranded(copper; shape = Circular(a), n = (1, 6), lay = LayRatio(12),
                        boundary = Circular(R), fill = air,
                        packing = PowerDiagram())))
            return first(conductors(LineCableModels.CableData(design))).material.electric.μᵣ
        end
        a, R = 1.05e-3, 2.8 * 1.05e-3
        for (f, x) in ((x -> μ(x, R), a), (x -> μ(a, x), R))
            h = 1e-5 * x
            @test ForwardDiff.derivative(f, x) ≈ (f(x + h) - f(x - h)) / 2h rtol = 1e-6
        end
    end

    # Julia 1.12.7 with ForwardDiff 1.4.7 on x86_64 Linux gave relative differences of at
    # most 1.2e-8 against central differences at h = 1e-7 of the radius. At h = 1e-5 they
    # were 5.1e-4. The central difference converges to the derivative as h falls.
    @testset "a packed strand carries the derivatives of its wires and its container" begin
        copper = Material(:conductor; electric = (; rho = 1.7241e-8, alpha = 0.00393))
        air = Material(:insulator; electric = (; rho = Inf))
        # The relative permeability in the data of the strand reads the places of the
        # packed wires.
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
        for (f, x) in ((x -> μ(x, R), a), (x -> μ(a, x), R))
            h = 1e-7 * x
            @test ForwardDiff.derivative(f, x) ≈ (f(x + h) - f(x - h)) / 2h rtol = 1e-6
        end
    end
end
