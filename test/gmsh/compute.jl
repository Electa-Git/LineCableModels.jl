using Gmsh: gmsh
using GetDP_jll: GetDP_jll
using LinearAlgebra: norm
using LineCableModels.BaseGeometry: Contour
using LineCableModels.Commons: ComputationOptions
using LineCableModels.Engine: GmshBackend

@testset "Gmsh computation" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    @testset "MUMPS backward-error diagnostics" begin
        reference = last(first(REFERENCES))
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = reference.frequencies[1:1])
        mktempdir() do folder
            cd(folder) do
                result = @test_logs (:warn, r"MUMPS backward error above") match_mode = :any compute(
                    problem, FEM(); overrides = (MumpsBackwardErrorTolerance = 1e-30,),
                    getdp_verbosity = 4, keep_run_directory = true)
                @test result isa LineParameters{Float64}
                retained = only(readdir(
                    joinpath(folder, ".linecablemodels", "fem", problem.system.id); join = true))
                @test isfile(joinpath(retained, "logs", "sample-0001-petsc.log"))
            end
        end
    end
    @testset "earth sizing ceiling" begin
        reference = last(first(REFERENCES))
        problem = LineParametersProblem(reference.system, homogeneous(rho = 1e6);
            temperature = reference.temperature, frequencies = reference.frequencies[1:1])
        mktempdir() do folder
            cd(folder) do
                result = @test_logs (:warn, r"earth too resistive for FEM domain sizing") match_mode = :any compute(
                    problem, FEM())
                @test result isa LineParameters{Float64}
            end
        end
    end
    # Each conductor takes the conductor mesh controls on its arcs and its straight sides.
    # At 0.1 Hz, the real part of Z is the direct-current resistance plus ωμ₀/8, the earth
    # return resistance. Each of these outlines has straight sides or several arcs. The mesh
    # gives each piece of its contour one transfinite patch at every frequency. The measurement
    # line enters the outline at its lowest point and divides a straight side there into two
    # straight curves.
    @testset "a $id meshes as a conductor" for (id, shape, straight, h) in (
        ("rounded-wedge",
            LineCableModels.SectorShaped(0, 10.0e-3, 2π / 3,
                1.0e-3 / sin(π / 3), 1.5e-3, Placement(0, 0)), 2, 10.0e-3 / 2),
        ("straight-bar", Rectangular(30.0e-3, 12.0e-3), 5, 12.0e-3 / 2),
        ("bent-strand",
            LineCableModels.SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, Placement(0, 0)),
            3, 3.0e-3 / 2),
        ("bent-tape",
            LineCableModels.SectorShaped(14.95e-3, 15.05e-3, 5π / 3, 0, 0, Placement(0, 0)), 2,
            0.1e-3 / 2),
        ("milliken-segment",
            LineCableModels.SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), 3,
            π / 3 * 31.15e-3 / 2 / 2),
        # The two sides of a half-round conductor lie on one line.
        ("half-round",
            LineCableModels.SectorShaped(0, 10.0e-3, π, 0, 1.0e-3, Placement(0, 0)),
            2, 10.0e-3 / 2),
        ("sharp-quarter",
            LineCableModels.SectorShaped(0, 10.0e-3, π / 2, 0, 0, Placement(0, 0)),
            3, π / 2 * 10.0e-3 / 2 / 2),
        ("sharp-third",
            LineCableModels.SectorShaped(0, 10.0e-3, 2π / 3, 0, 0, Placement(0, 0)),
            2, 10.0e-3 / 2))
        copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
        design = build(CableDesign, id, Terminal(:core, Solid(:core, shape, copper)))
        system = build(CableSystem, [design], [Placement(0.0, 10.0)];
            connections = [[:core => 1]], id = id, line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1, 50.0])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM(); keep_run_directory = true)
                @test result isa LineParameters{Float64}
                @test size(result.Z) == (1, 1, 2)
                retained = only(readdir(
                    joinpath(folder, ".linecablemodels", "fem", id); join = true))
                entry = joinpath(folder, "entry.geo")
                write(entry,
                    "Include \"$(joinpath(retained, "input", "model_data.pro"))\";\n" *
                    "Include \"$(joinpath(retained, "input", "getdp", "parameters.pro"))\";\n")
                gmsh.initialize(String[], false, false)
                try
                    mkpath(joinpath(folder, "input"))
                    region = only(extension.make_geometry(folder,
                        extension.FieldModel(problem, FEM()),
                        ComputationOptions(GmshBackend, FEM)).FEM)
                    @test region.Conductor
                    @test count(iszero, region.ConductorArcFractions) == straight
                    @test region.ConductorPatches == length(first(Contour(shape).paths))
                    # The native files size the region from the model data of the run.
                    for (name, number) in (("FrequencyHz", 0.1), ("GammaRe", 0.0),
                        ("GammaIm", 0.0), ("EarthSigma", 0.01), ("EarthEpsR", 10.0),
                        ("EarthMuR", 1.0))
                        gmsh.parser.setNumber(name, [number])
                    end
                    gmsh.parser.parse(entry)
                    @test isapprox(only(gmsh.parser.getNumber("RegionSize_0")), h;
                        rtol = 1e-12)
                finally
                    gmsh.finalize()
                end
                resistance = 1.7241e-8 / area(shape) + 2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
            end
        end
    end
    # Above max_elements, the native files refuse the mesh of a sample before meshing, and a
    # computation without modes throws.
    @testset "a mesh above max_elements is refused" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        design = build(CableDesign, "refused",
            Terminal(:core, Solid(:core, Circular(1.0e-2), copper)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "refused", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [50.0])
        mktempdir() do folder
            cd(folder) do
                @test_throws DomainError compute(problem, FEM(); max_elements = 1)
            end
        end
    end
    # A factorization that MUMPS does not complete stops GetDP, and the computation throws
    # its error. A working memory of 1 MB is too small for any factorization.
    @testset "a failed factorization throws" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        design = build(CableDesign, "unfactorized",
            Terminal(:core, Solid(:core, Circular(1.0e-2), copper)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "unfactorized", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [50.0])
        mktempdir() do folder
            cd(folder) do
                withenv("PETSC_OPTIONS" => "-mat_mumps_icntl_23 1") do
                    @test_throws "MUMPS error in numerical factorization" compute(
                        problem, FEM())
                end
            end
        end
    end
    @testset "a conducting ellipse meshes and solves" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        design = build(CableDesign, "conducting-ellipse",
            Terminal(:core, Solid(:core, LineCableModels.Elliptic(9.0e-3, 3.0e-3), copper)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "conducting-ellipse", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                @test size(result.Z) == (1, 1, 1)
                resistance = 1.7241e-8 / (π * 9.0e-3 * 3.0e-3) +
                             2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
            end
        end
    end
    # An L-shaped polygon has a corner whose interior angle is 3π/2. The inward parallel
    # of its outline gains a curve there, so the outline has no graded layer.
    @testset "a reflex corner has no graded layer" begin
        copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
        shape = LineCableModels.Polygonal([(0.0, 0.0), (0.01, 0.0), (0.01, 0.004),
            (0.004, 0.004), (0.004, 0.01), (0.0, 0.01)])
        design = build(CableDesign, "reflex", Terminal(:core, Solid(:core, shape, copper)))
        system = build(CableSystem, [design], [Placement(0.0, 10.0)];
            connections = [[:core => 1]], id = "reflex", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        mktempdir() do folder
            cd(folder) do
                @test_throws r"reflex corner" compute(problem, FEM())
            end
        end
    end
    @testset "a $id meshes and solves" for (id, part, connections, n) in (
        ("duct-bank",
            Enclosure(:bank, Rectangular(0.3, 0.2), Material(:insulator, Inf, 9),
                repeat(
                    Enclosure(:hole, Circular(0.05), Material(:insulator, Inf),
                        [Terminal(:core,
                            Solid(:core, Circular(0.01),
                                Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)))]),
                    LinearPattern(2, 0.12))),
            [[:core => 1]], 2),
        ("elliptical-duct",
            Enclosure(
                :duct, LineCableModels.Elliptic(30e-3, 20e-3), Material(:insulator, Inf),
                [Terminal(:core,
                    Solid(:core, Circular(0.01),
                        Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)))]),
            [[:core => 1]], 1),
        ("elliptical-duct-wall",
            let bore = Enclosure(:duct, LineCableModels.Elliptic(30e-3, 20e-3),
                    Material(:insulator, Inf),
                    [Terminal(:core,
                        Solid(:core, Circular(0.01),
                            Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)))])
                Group(bore, Solid(:wall, offset(bore, 3e-3), Material(:insulator, Inf, 3)))
            end,
            [[:core => 1]], 1))
        design = build(CableDesign, id, part)
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = connections, id = id, line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                @test result isa LineParameters{Float64}
                @test size(result.Z) == (1, 1, 1)
                resistance = 1.7241e-8 / (n * π * 0.01^2) +
                             2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
            end
        end
    end
    # A layer of insulation on the parallel of its contour surrounds each sector conductor.
    @testset "a $id with a layer meshes and solves" for (id, shape, t) in (
        ("bent-strand-layer",
            LineCableModels.SectorShaped(8.5e-3, 11.5e-3, 0.3, 0, 0, Placement(0, 0)), 0.5e-3),
        ("milliken-segment-layer",
            LineCableModels.SectorShaped(0, 31.15e-3, π / 3, 0, 1.25e-3, Placement(0, 0)), 0.1e-3),
        ("bent-tape-layer",
            LineCableModels.SectorShaped(10.0e-3, 10.2e-3, π, 0, 0, Placement(0, 0)), 0.5e-3))
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        metal = Terminal(:core, Solid(:core, shape, copper))
        design = build(CableDesign, id, metal,
            Solid(:layer, offset(metal, t), Material(:insulator, Inf, 3)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = id, line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                @test size(result.Z) == (1, 1, 1)
                resistance = 1.7241e-8 / area(shape) + 2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
            end
        end
    end
    @testset "three coaxials in a pipe mesh and solve" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3)
        metal = Terminal(:core, Solid(:core, Circular(0.01), copper))
        main = Solid(:insulation, offset(metal, 8.0e-3), polymer)
        shield = Terminal(:screen, Solid(:screen, offset(main, 1.0e-3), copper))
        coax = Group(metal, main, shield,
            Solid(:jacket, offset(shield, 3.0e-3), polymer))
        d = 2 * 22.0e-3 / sqrt(3)
        bundle = Enclosure(:fill, Circular(22.0e-3 * (1 + 2 / sqrt(3))),
            Material(:insulator, Inf),
            [LineCableModels.resolve(Placement(d * cos(θ), d * sin(θ)), coax)
             for θ in (π / 2, 7π / 6, 11π / 6)])
        pipe = Terminal(:pipe,
            Solid(:pipe, offset(bundle, 8.0e-3),
                Material(:conductor, 1.7475e-7, 1.0, 36.6326, 20.0, 0.0045)))
        design = build(CableDesign, "pipe", bundle, pipe,
            Solid(:coating, offset(pipe, 3.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1, :screen => 2, :pipe => 3]], id = "pipe", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                @test size(result.Z) == (3, 3, 1)
                resistance = 1.7241e-8 / (3 * π * 0.01^2) +
                             2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
            end
        end
    end
    # One build computed the frozen fem rows: GetDP_jll 3.5.2, GetDP's release candidate
    # `getdp_4_0_0_rc2` at its commit `c6c73876` with its commit `cba70083`, and Gmsh 4.15.2
    # on x86_64 Linux.
    # Gmsh's meshing decisions depend on floating point, so a build is the platform and the
    # versions of Gmsh and GetDP together. A second run of this build with one BLAS thread reproduces
    # every entry exactly when its run directory's path has the same length. The references' testset
    # compares them at 1e-6.
    #
    # Another build meshes the same geometry slightly differently. Pull request 67 measured
    # deviations up to 6e-4 of the diagonal on Apple silicon, Intel macOS and Windows. With
    # Gmsh 4.13.1 on x86_64 Linux, they reach 2.7e-4.
    #
    # On such a build, the references' testset skips the comparison with the fem rows. The
    # build check below warns once and names both builds. The comparison with the analytical
    # rows and the known status runs on every build and is the physics check. The bent
    # tape's testset below shares this build check and skips its impedance comparison on
    # another build too.
    record = "x86_64 Linux, Gmsh 4.15.2, GetDP 3.5.2"
    version = pkgversion(GetDP_jll)
    found = "$(Sys.ARCH) $(Sys.KERNEL), Gmsh $(gmsh.GMSH_API_VERSION), " *
            "GetDP $(version.major).$(version.minor).$(version.patch)"
    recorded = found == record
    recorded ||
        @warn "The build $record computed the fem rows of the references. This build is " *
              "$found, and the suite skips their comparison."
    @testset "a bent tape meshes and solves at high frequencies" begin
        copper = Material(:conductor, 1.7241e-8, 1.0, 0.999994, 20.0, 0.00393)
        shape = LineCableModels.SectorShaped(
            14.95e-3, 15.05e-3, 5π / 3, 0, 0, Placement(0, 0))
        design = build(CableDesign, "bent-tape", Terminal(:core, Solid(:core, shape, copper)))
        system = build(CableSystem, [design], [Placement(0.0, 10.0)];
            connections = [[:core => 1]], id = "bent-tape", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [10.0^6.2, 1.0e7])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                # The bound is the references' 1e-6 of the entry's modulus.
                # On the build of record, the run folders under `.linecablemodels/fem` had
                # paths of 134 to 179 characters.
                # Across those runs, Z moved by at most 1.3e-11 of its modulus.
                expected = [0.88508359111020452 + 15.01983809682225im,
                    24.386208631787682 + 72.160934293557148im]
                for k in 1:2
                    @test abs(result.Z[1, 1, k] - expected[k]) <= 1e-6 * abs(expected[k]) skip = !recorded
                end
            end
        end
    end
    # The sector presses the 19 wires of a round strand, and each wire keeps its area. At
    # 0.1 Hz, the real part of Z is the direct-current resistance of the 19 wires plus
    # ωμ₀/8. At 100 kHz the skin depth, 0.27 mm, is below the wire radius. The mesh of the
    # wires then grows from the skin of the strand.
    @testset "a pressed strand meshes and solves" begin
        aluminum = Material(:conductor, 2.8264e-8, 1, 1, 20, 0.00429)
        wedge = LineCableModels.SectorShaped(
            0, 10.24e-3, deg2rad(119.0), 1.1e-3 / sind(60), 1.02e-3, Placement(0, 0))
        strand = Terminal(:core,
            stranded(aluminum; shape = Circular(1.14e-3), n = (1, 6, 12),
                lay = LayRatio(12), boundary = wedge, packing = PowerDiagram(),
                fill = Material(:insulator, Inf), start_angle = π / 6, tag = :wires))
        design = build(CableDesign, "pressed-strand", strand,
            Solid(:insulation, offset(strand, 1.1e-3), Material(:insulator, Inf, 8.0)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "pressed-strand", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [0.1, 1.0e5])
        mktempdir() do folder
            cd(folder) do
                result = compute(problem, FEM())
                @test size(result.Z) == (1, 1, 2)
                resistance = 2.8264e-8 / (19 * π * 1.14e-3^2) +
                             2π * 0.1 * LineCableModels.μ₀ / 8
                @test abs(real(result.Z[1, 1, 1]) / resistance - 1) <= 2e-3
                # The bound is the references' 1e-6 of the entry's modulus, on the build
                # of record. That build gave the same digits in a second run.
                expected = 0.11107129473032816 + 1.0273456264052625im
                @test abs(result.Z[1, 1, 2] - expected) <= 1e-6 * abs(expected) skip = !recorded
            end
        end
    end
    # Three insulated wires laid together in air, which the model keeps 1e-3 of their diameter
    # apart. The potential around each wire is a series of cylindrical harmonics, and the
    # conditions on the three metals give the charges. With 50 to 400 harmonics and the image of
    # each charge in the ground, 20 m away, the capacitances agree to six digits. The computed
    # entries were within 1.2e-4 of them.
    # The measurement lines of two of the cores run along the arcs of the insulations. At
    # 1 kHz the matrix is symmetric, and the three mutual entries are equal by the symmetry of
    # the bundle. With the normal of the chords along the curved edges they were 0.2 % apart.
    @testset "the voltage along the curved edges of a line" begin
        reference = Dict(REFERENCES)["three_cores_steel_pipe"]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = [1.0e3])
        formulation = FEM(; bundle = false, kron = false, transposition = false)
        result = mktempdir(folder -> cd(() -> compute(problem, formulation), folder))
        Y = result.Y[:, :, 1]
        @test Y ≈ transpose(Y) rtol = 1e-9
        @test Y[1, 2] ≈ Y[1, 3] rtol = 1e-4
        @test Y[1, 2] ≈ Y[2, 3] rtol = 1e-4
    end
    @testset "a touching trefoil has the capacitances of the harmonic series" begin
        design = first(Dict(REFERENCES)["two_insulated_wires"].system.designs)
        diameter = 2LineCableModels.BaseGeometry.far(boundary(design))
        system = build(CableSystem, fill(design, 3),
            trefoil(design; spacing = diameter, at = Placement(0.0, 10.0));
            connections = [[:core => k] for k in 1:3], id = "trefoil", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [1.0e4])
        result = mktempdir(folder -> cd(() -> compute(problem, FEM()), folder))
        for i in 1:3, j in 1:3

            @test imag(result.Y[i, j, 1]) ≈ (i == j ? 2.16013e-5 : -1.06949e-5) rtol = 1e-3
        end
    end
    # Without a film between them, Gmsh leaves a wire 0.04 µm under the ground surface without
    # elements and only warns, and its Y was 1e-18 S/m. The admittance is that of the insulation
    # in series with the earth, as in the coaxial computation.
    @testset "an insulated wire 0.04 µm under the ground surface" begin
        design = first(Dict(REFERENCES)["two_insulated_wires"].system.designs)
        depth = LineCableModels.BaseGeometry.far(boundary(design)) + 0.04e-6
        system = build(CableSystem, [design], [Placement(0.0, -depth)];
            connections = [[:core => 1]], id = "shallow_wire", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 0.1); frequencies = [1.0e4])
        result = mktempdir(folder -> cd(() -> compute(problem, FEM()), folder))
        @test result.Y ≈ compute(problem, CoaxialFormulation()).Y rtol = 1e-4
    end
    @testset "$case" for (case, reference) in REFERENCES
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = reference.frequencies[1:10:end])
        formulation = FEM(; bundle = false, kron = false, transposition = false)
        n = length(problem.system.terminals)
        matrices = Dict((source, quantity) => zeros(ComplexF64, n, n, 11)
        for source in ("fem", "analytical"), quantity in ("Z", "Y"))
        for line in eachline(joinpath(@__DIR__, "..", "references", case, "matrices.csv"))
            fields = split(line, ',')
            haskey(matrices, (fields[1], get(fields, 3, ""))) || continue
            f = parse(Float64, fields[2])
            k = findfirst(==(f), problem.frequencies)
            k === nothing && continue
            row = parse(Int, fields[4])
            column = parse(Int, fields[5])
            value = complex(parse(Float64, fields[6]), parse(Float64, fields[7]))
            matrices[(fields[1], fields[3])][row, column, k] = value
        end
        mktempdir() do folder
            cd(folder) do
                path = extension.directory(problem)
                @test dirname(path) == joinpath(pwd(), ".linecablemodels", "fem", case)
                @test occursin(r"^\d{8}-\d{6}-[a-z0-9]{4}$", basename(path))
                @test !ispath(path)
                result = compute(
                    problem, formulation; trace = true, keep_run_directory = true)
                root = dirname(path)
                retained = only(readdir(root; join = true))
                @test result.frequencies == problem.frequencies
                @test result.terminals ==
                      ["cable:$k:$(terminal.name)"
                       for (k, design) in enumerate(problem.system.designs)
                       for terminal in terminals(design)]
                @test result.line_length == problem.system.line_length
                for (quantity, computed) in (("Z", result.Z), ("Y", result.Y))
                    fem = matrices[("fem", quantity)]
                    @testset "$quantity k=$k f=$(problem.frequencies[k]) Hz" for k in
                                                                                 eachindex(problem.frequencies)
                        bound = 1e-6 * maximum(abs(fem[i, i, k]) for i in 1:n)
                        @test maximum(abs, real.(computed[:, :, k] - fem[:, :, k])) <=
                              bound skip = !recorded
                        @test maximum(abs, imag.(computed[:, :, k] - fem[:, :, k])) <=
                              bound skip = !recorded
                        @test maximum(abs, computed[:, :, k] - fem[:, :, k]) <=
                              bound skip = !recorded
                    end
                    analytical = matrices[("analytical", quantity)]
                    errors = [maximum(abs, computed[:, :, k] - analytical[:, :, k]) /
                              maximum(abs(analytical[i, i, k]) for i in 1:n)
                              for k in eachindex(problem.frequencies)]
                    stored = [maximum(abs, fem[:, :, k] - analytical[:, :, k]) /
                              maximum(abs(analytical[i, i, k]) for i in 1:n)
                              for k in eachindex(problem.frequencies)]
                    @test abs(maximum(errors) - maximum(stored)) <= 0.002
                end
                @test size(result.trace.Z) == (n, n, 11)
                @test size(result.trace.P) == (n, n, 11)
                # Without reductions, the trace has the series impedances of the result and
                # the potential coefficients in m/F, with Y = s P⁻¹.
                @test result.trace.Z == result.Z
                for (k, f) in enumerate(problem.frequencies)
                    s = ComplexF64(im * (2 * π * f))
                    @test norm(result.Y[:, :, k] - s * inv(result.trace.P[:, :, k])) <=
                          1e-12 * norm(result.Y[:, :, k])
                end
                # The backend does not split the finite-element solution into the matrices
                # inside the cables and those of the earth return.
                @test all(isempty,
                    (result.trace.Zin, result.trace.Pin, result.trace.Zg, result.trace.Pg))
                for name in
                    (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
                    "logs", "work")
                    @test isdir(joinpath(retained, name))
                end
                sources = readdir(joinpath(@__DIR__, "..", "..", "ext",
                    "LineCableModelsGmshExt", "getdp"))
                @test readdir(joinpath(retained, "input", "getdp")) == sources
                for name in ("model_data.pro", "physical.geo")
                    @test isfile(joinpath(retained, "input", name))
                end
                # The run of samples without transverse wavenumbers does not write a derivative.
                @test readdir(joinpath(retained, "results")) == ["P.tsv", "Z.tsv", "jobs"]
                @test !any(endswith(r"-d[ZP]\.tsv"),
                    readdir(joinpath(retained, "results", "jobs")))
                for k in eachindex(problem.frequencies)
                    index = lpad(k, 4, '0')
                    @test isfile(joinpath(retained, "mesh", "sample-$index.msh"))
                    @test isfile(joinpath(retained, "logs", "sample-$index-gmsh.log"))
                    @test isfile(joinpath(retained, "logs", "sample-$index-getdp.log"))
                    for b in 1:n, suffix in ("-Z.tsv", "-P.tsv")

                        basis = lpad(b, 4, '0')
                        @test isfile(joinpath(retained, "results", "jobs",
                            "getdp-s$index-b$basis$suffix"))
                    end
                end
                @test isempty(readdir(joinpath(retained, "work")))
            end
        end
        mktempdir() do folder
            cd(folder) do
                single = LineParametersProblem(reference.system, reference.earth;
                    temperature = reference.temperature,
                    frequencies = problem.frequencies[1:1])
                result = compute(
                    single, formulation; trace = false, keep_run_directory = false)
                @test size(result.trace.Z) == (0, 0, 0)
                @test size(result.trace.P) == (0, 0, 0)
                @test isempty(readdir(joinpath(folder, ".linecablemodels", "fem")))
            end
        end
    end
    # A sample with transverse wavenumbers fixes the layers and the mesh of its run. The run
    # returns the derivatives of Z and P with respect to Γ² at those wavenumbers. Two more runs
    # keep the wavenumbers of the point and solve at Γ² ± h. Each run then meshes the design of
    # the point. The truncation error of the central difference falls as h².
    #
    # For this pair of buried wires at 10 kHz, the build of record gives 2.6e-5 of ∂Z and 3.2e-5
    # of ∂P at h = 0.01 |Γ²|. It gives 2.6e-7 and 3.3e-7 at a tenth of that step. The bound of
    # 1e-4 is three times the truncation error. The rest allows Z and P to move by 5e-8 between
    # two meshes of the design, where two runs of one design moved by 4.0e-11.
    @testset "the derivatives with respect to Γ² are the central differences" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Solid(:core_metal, Circular(0.01), copper)))
        system = build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "buried_pair", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100.0, eps_r = 10.0);
            frequencies = [1.0e4])
        options = ComputationOptions(GmshBackend, FEM; workers = 1)
        Γ² = (0.014 + 0.014im)^2
        h = 0.01 * abs(Γ²)
        formulation = FEM(; Γ = sqrt(Γ²))
        model = extension.FieldModel(problem, formulation)
        f = only(problem.frequencies)
        s = im * (2 * π * f)
        media = formulation.equivalent_earth(
            problem.earth, formulation.earth_properties, f)
        κ = map(medium -> sqrt(medium.γ² - Γ²), media)
        n = length(system.terminals)
        primitives = mktempdir() do folder
            cd(folder) do
                extension.directory(model, options) do path
                    return map((Γ², Γ² + h, Γ² - h)) do w
                        meshes = extension.run_gmsh(
                            path, [(; f, media, Γ = sqrt(w), κ)], options)
                        extension.run_getdp(path, meshes, options)
                        return extension.post_process!(
                            NamedTuple{(:Z, :P, :∂Z, :∂P)}(ntuple(
                                _ -> Array{ComplexF64, 3}(undef, n, n, 1), 4)),
                            path, model, meshes, options)
                    end
                end
            end
        end
        for (derivative, quantity) in ((:∂Z, :Z), (:∂P, :P))
            _, forward, backward = getfield.(primitives, quantity)
            difference = (forward - backward) / 2h
            @test norm(getfield(first(primitives), derivative) - difference) <=
                  1e-4 * norm(difference)
        end
    end
    # The runs of a layered earth take its equivalent earth, with the relations of its
    # layers. The runs of a homogeneous earth with the properties of that equivalent give
    # the same matrices. On macOS and Windows, Gmsh numbers the nodes of one mesh
    # differently on each run. The round-off of the solve changes with that order, and there
    # the two runs differed by up to 1.1e-8 of the norm. An equivalent resistivity 1 % off
    # moves Z by 1.6e-3 of its norm and Y by 6.9e-3. The bound is the 1e-6 of the
    # references, which lies between the two.
    @testset "the runs of a layered earth take its equivalent earth" begin
        reference = Dict(REFERENCES)["two_insulated_wires"]
        air = first(reference.earth.layers)
        layered = LineParametersProblem(reference.system,
            EarthModel((air, EarthLayer(100.0, 10.0, 1.0, 5.0),
                EarthLayer(500.0, 20.0, 1.0, 10.0), EarthLayer(50.0, 5.0, 1.0)));
            frequencies = [1.0e6])
        formulation = FEM(earth_properties = :alipio2014, equivalent_earth = :xue2021)
        equivalent = last(formulation.equivalent_earth(
            layered.earth, formulation.earth_properties, 1.0e6))
        homogeneous = LineParametersProblem(reference.system,
            EarthModel((
                air, EarthLayer(equivalent.rho, equivalent.eps_r, equivalent.mu_r)));
            frequencies = [1.0e6])
        mktempdir() do folder
            cd(folder) do
                result = compute(layered, formulation; workers = 1)
                expected = compute(homogeneous, FEM(); workers = 1)
                @test norm(result.Z - expected.Z) <= 1e-6 * norm(expected.Z)
                @test norm(result.Y - expected.Y) <= 1e-6 * norm(expected.Y)
            end
        end
    end
    # Both computations of the extension warn of an equivalent earth whose resistivity is not
    # positive. They then refuse its sample before any native process, since the native files
    # have no perfectly matched layer for a negative conductivity.
    @testset "a negative equivalent resistivity warns and is refused" begin
        reference = Dict(REFERENCES)["two_insulated_wires"]
        earth = EarthModel((first(reference.earth.layers), EarthLayer(50.0, 4.0, 1.0, 1.0),
            EarthLayer(2000.0, 30.0, 1.0, 20.0), EarthLayer(10.0, 60.0, 1.0, 3.0),
            EarthLayer(300.0, 8.0, 1.0)))
        problem = LineParametersProblem(reference.system, earth; frequencies = [1.0e6])
        mktempdir() do folder
            cd(folder) do
                for formulation in (FEM(equivalent_earth = :xue2021),
                    FEM(equivalent_earth = :xue2021, modes = :fan2009))
                    @test_logs (:warn,
                        r"the equivalent earth of :xue2021 has a resistivity that is not positive") match_mode=:any @test_throws "earth conductivity must be finite and at least zero at frequency 1.0e6 Hz" compute(
                        problem, formulation; workers = 1)
                end
            end
        end
    end
    @testset "Caller-owned Gmsh session" begin
        reference = last(first(REFERENCES))
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature, frequencies = reference.frequencies[1:1])
        mktempdir() do folder
            cd(folder) do
                gmsh.initialize()
                try
                    gmsh.model.add("caller")
                    gmsh.option.setNumber("General.Terminal", 0)
                    gmsh.option.setNumber("General.Verbosity", 4)
                    models = gmsh.model.list()
                    current = gmsh.model.getCurrent()
                    terminal = gmsh.option.getNumber("General.Terminal")
                    verbosity = gmsh.option.getNumber("General.Verbosity")
                    compute(problem, FEM())
                    @test Bool(gmsh.isInitialized())
                    @test gmsh.model.list() == models
                    @test gmsh.model.getCurrent() == current
                    @test gmsh.option.getNumber("General.Terminal") == terminal
                    @test gmsh.option.getNumber("General.Verbosity") == verbosity
                finally
                    gmsh.finalize()
                end
            end
        end
    end
    @testset "Measurement inputs" begin
        reference = last(first(REFERENCES))
        copper = Material(:conductor, 1.7241e-8, 1, 0.999994, 20, 0.00393)
        wire = build(CableDesign, "bare_wire",
            Terminal(:core, Solid(:core_metal, Circular(0.0425 ± 1e-4), copper)))
        system = build(CableSystem, [wire, wire],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
        frequencies = reference.frequencies[1:1]
        problem = LineParametersProblem(system, reference.earth; frequencies)
        deterministic = LineParametersProblem(reference.system, reference.earth; frequencies)
        mktempdir() do folder
            cd(folder) do
                result = compute(problem,
                    FEM(; bundle = false, kron = false, transposition = false))
                expected = compute(deterministic,
                    FEM(; bundle = false, kron = false, transposition = false))
                @test result isa LineParameters{Float64}
                for quantity in (:Z, :Y)
                    actual = getfield(result, quantity)
                    ref = getfield(expected, quantity)
                    scaled = maximum(abs, actual - ref) /
                             maximum(abs(ref[i, i, 1]) for i in axes(ref, 1))
                    @test scaled <= 1e-6
                end
            end
        end
    end
    @testset "Conductor reductions" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3)
        metal = Terminal(:core, Solid(:core_metal, Circular(10e-3), copper))
        shield = Terminal(:sheath, Solid(:sheath_copper, Tubular(20e-3, 21e-3), copper))
        design = build(CableDesign, "coaxial", metal,
            Solid(:core_insulation, offset(metal, 10e-3), polymer), shield,
            Solid(:sheath_jacket, offset(shield, 3e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1, :sheath => 0], [:core => 1, :sheath => 2]],
            id = "two cables/grounded", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        mktempdir() do folder
            cd(folder) do
                path = extension.directory(problem)
                @test basename(dirname(path)) == "two_cables_grounded"
                result = compute(problem, FEM(); trace = true)
                coaxial = compute(problem, CoaxialFormulation())
                @test result.terminals == coaxial.terminals
                @test result.terminals == ["cable:1:core+cable:2:core", "cable:2:sheath"]
                @test size(result.Z) == (2, 2, 1)
                @test size(result.Y) == (2, 2, 1)
                C = [1.0 0.0; 0.0 0.0; 1.0 0.0; 0.0 1.0]
                expected_Z = inv(transpose(C) * inv(result.trace.Z[:, :, 1]) * C)
                s = im * (2 * π * only(problem.frequencies))
                expected_Y = s * transpose(C) * inv(result.trace.P[:, :, 1]) * C
                @test norm(result.Z[:, :, 1] - expected_Z) <=
                      1e-12 * norm(result.Z[:, :, 1])
                @test norm(result.Y[:, :, 1] - expected_Y) <=
                      1e-12 * norm(result.Y[:, :, 1])
                @test isempty(readdir(joinpath(folder, ".linecablemodels", "fem")))
            end
        end
    end
    @testset "FEM transposition" begin
        copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
        polymer = Material(:insulator, 1.0e14, 2.3)
        metal = Terminal(:core, Solid(:core_metal, Circular(10e-3), copper))
        shield = Terminal(:sheath, Solid(:sheath_copper, Tubular(20e-3, 21e-3), copper))
        design = build(CableDesign, "coaxial", metal,
            Solid(:core_insulation, offset(metal, 10e-3), polymer), shield,
            Solid(:sheath_jacket, offset(shield, 3e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1, :sheath => 0], [:core => 1, :sheath => 2]],
            id = "two cables/grounded", line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100); frequencies = [50.0])
        mktempdir() do folder
            cd(folder) do
                untransposed = compute(problem,
                    FEM(; bundle = false, kron = false, transposition = false))
                transposed = compute(problem,
                    FEM(; bundle = false, kron = false, transposition = true))
                # The transposition writes one value on each wrapped diagonal. A cyclic shift
                # then leaves the transposed matrix unchanged and changes the matrix without it.
                # The test of `transposition!` in `test/engine/reductions.jl` holds that this
                # value is the mean of the diagonal.
                #
                # The transposed matrix of the second computation is also the mean Ū of the
                # shifts of the matrix of the first. Both computations solve one problem, so a
                # run that differs from the other fails here. On macOS and Windows, Gmsh
                # numbers the nodes of one mesh differently on each run, and the round-off of
                # the solve changes with that order. On macOS Intel the two runs differed by
                # 4.6e-12 of the norm. A shift moves the matrix without the transposition by
                # 0.3 of its norm, so the bound is 1e-10.
                shift = circshift(1:4, 1)
                for (quantity, original, computed) in
                    ((:Z, untransposed.Z, transposed.Z),
                    (:Y, untransposed.Y, transposed.Y))
                    @testset "$quantity transposition k=$k" for k in
                                                                eachindex(problem.frequencies)
                        T, U = computed[:, :, k], original[:, :, k]
                        @test T[shift, shift] == T
                        @test norm(U[shift, shift] - U) > 1e-3 * norm(U)
                        Ū = sum(U[circshift(1:4, j), circshift(1:4, j)] for j in 0:3) / 4
                        @test norm(T - Ū) <= 1e-10 * norm(U)
                    end
                end
            end
        end
    end
end
