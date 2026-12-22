using Gmsh: gmsh
using LineCableModels.Engine: admittivity, μ₀

@testset "Gmsh field model" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    FieldModel, Strand = extension.FieldModel, extension.Strand
    formulation = FEM()
    facts = Dict(
        "two_bare_wires" => (2, 1, 0, Symbol[], [false, false]),
        "two_insulated_wires" => (4, 2, 2,
            [:core_insulation, :core_insulation], [false, false]),
        "coaxial_circular_strands" => (85, 5, 5,
            [:core_semicon_inner, :core_insulation, :core_semicon_outer,
                :sheath_bedding, :armour_jacket], [false]),
        "coaxial_rectangular_strands" => (85, 5, 5,
            [:core_semicon_inner, :core_insulation, :core_semicon_outer,
                :sheath_bedding, :armour_jacket], [false]),
        "overhead_bare_wires" => (2, 1, 0, Symbol[], [true, true]),
        "mixed_bare_wires" => (2, 1, 0, Symbol[], [true, false]),
        "one_bare_wire" => (1, 1, 0, Symbol[], [true]),
        "one_insulated_sector" => (3, 2, 0, Symbol[], [false]),
        "milliken_solid_segments" => (106, 5, 7,
            [:binder, :semicon_inner, :xlpe, :semicon_outer, :bedding_inner,
                :bedding_outer, :jacket], [false]),
        "three_insulated_sectors" => (39, 3, 1, [:jacket], [false]),
        "three_cores_steel_pipe" => (9, 4, 4,
            [:a_insulation, :b_insulation, :c_insulation, :jacket], [false]))
    # Per case, the regions whose construction is a `Strand`, by tag and count: the conductive
    # regions of a conductor that has several.
    coaxial = [:core_centre => 1, :core_strands_1 => 6, :core_strands_2 => 12,
        :core_strands_3 => 18, :armour_wires => 40]
    strands = Dict("coaxial_circular_strands" => coaxial,
        "coaxial_rectangular_strands" => coaxial,
        "milliken_solid_segments" => [:segment => 6, :screen => 65, :tape => 24],
        "three_insulated_sectors" => [:neutral_wires => 30])
    @testset "$case" for (case, reference) in REFERENCES
        regions, groups, layers, expected_layers, air = facts[case]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        model = FieldModel(problem, formulation)
        @test length(model.material) == length(problem.system.regions) == regions
        @test model.air == air
        @test length(model.materials) == groups
        @test count(model.layer) == layers
        @test [region.tag for region in problem.system.regions[findall(model.layer)]] ==
              expected_layers
        copies = findall(==(Strand()), model.construction)
        tags = [region.tag for region in problem.system.regions[copies]]
        @test [tag => count(==(tag), tags) for tag in unique(tags)] ==
              get(strands, case, Pair{Symbol, Int}[])
    end

    # Three solid cores in one pipe are three conductors of one region each. Each core is
    # laid alone, whether the three have one tag or three.
    @testset "the solid cores of a pipe under $(length(unique(tags))) tags" for tags in
                                                                                (
        (:core, :core, :core), (:a, :b, :c))
        aluminium = Material(:conductor, 3.365e-8, 1, 1, 20, 0.00429)
        steel = Material(:conductor, 7.0e-8, 1, 10, 20, 0.0045)
        xlpe = Material(:insulator, 1.97e14, 2.3)
        cores = map((:a, :b, :c), tags, (0, 2π / 3, 4π / 3)) do name, tag, θ
            core = Terminal(name,
                CablePart(tag, Circular(5.0e-3, Placement(18.0e-3 / sqrt(3), 0.0)), aluminium))
            return LineCableModels.resolve(Placement(0.0, 0.0, θ),
                Stack(core,
                    CablePart(Symbol(name, :_insulation), offset(core, 2.0e-3), xlpe)))
        end
        bundle = Enclosure(:filler, Circular(20.0e-3), xlpe, collect(cores))
        pipe = Terminal(:pipe, CablePart(:pipe, offset(bundle, 3.0e-3), steel))
        design = build(CableDesign, "pipe", bundle, pipe)
        system = build(CableSystem, [design], [Placement(0.0, -1.0)];
            connections = [[:a => 1, :b => 2, :c => 3, :pipe => 4]], id = "pipe",
            line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 100, eps_r = 10);
            frequencies = [50.0])
        @test !any(==(Strand()), FieldModel(problem, formulation).construction)
    end

    copper = Material(:conductor, Inf)
    design = build(CableDesign, "wire",
        Terminal(:core, CablePart(:core_metal, Circular(0.0425), copper)))
    system = build(CableSystem, [design, design],
        [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(rho = 0.1);
        frequencies = last(first(REFERENCES)).frequencies[1:10:end])
    @test_throws DomainError FieldModel(problem, formulation)

    reference = last(first(REFERENCES))
    system = build(CableSystem, reference.system.designs,
        [Placement(0.0, -far(reference.system.designs[1].outer)),
            reference.system.placements[2]];
        connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, reference.earth;
        frequencies = reference.frequencies[1:10:end])
    # The wire that touches the ground surface lies 1e-3 of its radius under it in the model.
    @test first(FieldModel(problem, formulation).problem.system.placements).y ≈
          -1.001far(reference.system.designs[1].outer) rtol = 1e-12
    # The frequency, the wavenumbers and the equivalent earth of a sample are on the command
    # line of its processes, not in the model data. One model serves every sample of a
    # computation, with or without transverse wavenumbers.
    @testset "the model data have no sample" begin
        problem = LineParametersProblem(reference.system, reference.earth;
            frequencies = reference.frequencies[1:50:end])
        mktempdir() do directory
            options = ComputationOptions(GmshBackend, FEM)
            model = FieldModel(problem, FEM(Γ = 1.0e-3 + 2.0e-3im))
            mkpath(joinpath(directory, "input"))
            extension.make_getdp(directory, model, options)
            lines = readlines(joinpath(directory, "input", "model_data.pro"))
            @test !any(contains(r"Frequenc|Gamma|Kappa|Continued|Earth"), lines)
        end
    end
    # The native file of a constitutive law and the formula of the package are one law. Gmsh's
    # parser evaluates the file from the model data, at a temperature away from the reference.
    # It evaluates the admittivity and the permeability of the air and of the earth from the
    # numbers of a process.
    @testset "the native files evaluate the laws of the formulation: $case" for (
        case, reference) in REFERENCES

        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = 65.0, frequencies = reference.frequencies[1:25:end])
        library = joinpath(pkgdir(LineCableModels), "ext", "LineCableModelsGmshExt", "getdp")
        @testset "$law" for law in (:lossless, :lossy)
            formulation = FEM(insulation_admittance = law, semicon_admittance = law)
            model = FieldModel(problem, formulation)
            mktempdir() do directory
                mkpath(joinpath(directory, "input"))
                extension.make_getdp(directory, model, ComputationOptions(GmshBackend, FEM))
                data = joinpath(directory, "input", "model_data.pro")
                entry = joinpath(directory, "entry.geo")
                write(entry,
                    "Include \"$data\";\nInclude \"$(joinpath(library, "parameters.pro"))\";\n")
                gmsh.initialize(String[], false, false)
                try
                    for f in problem.frequencies
                        gmsh.parser.clear()
                        media = formulation.equivalent_earth(
                            problem.earth, formulation.earth_properties, f)
                        earth = last(media)
                        for (name, number) in (("FrequencyHz", f), ("GammaRe", 0.0),
                            ("GammaIm", 0.0), ("EarthSigma", inv(earth.rho)),
                            ("EarthEpsR", earth.eps_r), ("EarthMuR", earth.mu_r))
                            gmsh.parser.setNumber(name, [number])
                        end
                        gmsh.parser.parse(entry)
                        @test complex.(gmsh.parser.getNumber("FEMMediumYRe"),
                            gmsh.parser.getNumber("FEMMediumYIm")) ==
                              [medium.ŷ for medium in media]
                        @test gmsh.parser.getNumber("FEMMediumMu") ==
                              [μ₀ * medium.mu_r for medium in media]
                        for (r, region) in enumerate(problem.system.regions)
                            g = model.material[r]
                            ŷ = complex(only(gmsh.parser.getNumber("MaterialYRe_$g")),
                                only(gmsh.parser.getNumber("MaterialYIm_$g")))
                            @test ŷ ≈
                                  admittivity(formulation, region.material, f, 65.0) rtol=4eps()
                            @test only(gmsh.parser.getNumber("MaterialMu_$g")) ==
                                  μ₀ * region.material.mu_r
                        end
                    end
                finally
                    gmsh.finalize()
                end
            end
        end
    end
    @testset "a magnetic earth and a scan outside a law warn" begin
        polymer = Material(:insulator, 1.0e14, 2.3; tan_delta = 1.0e-3)
        metal = CablePart(:core_metal, Circular(0.0425), Material(:conductor, 1.7241e-8))
        design = build(CableDesign, "insulated_wire", Terminal(:core, metal),
            CablePart(:core_insulation, offset(metal, 1.0e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_insulated_wires",
            line_length = 1.0)
        earth = EarthModel((EarthLayer(Inf, 1.0, 1.0), EarthLayer(100.0, 10.0, 2.0, 5.0),
            EarthLayer(50.0, 5.0, 1.0)))
        problem = LineParametersProblem(system, earth; frequencies = [1.0, 1.0e3])
        formulation = FEM(earth_properties = :alipio2014, equivalent_earth = :xue2021)
        @test_logs (:warn,
            "the formula :alipio2014 holds for frequencies in 100.0 .. 4.0e6; " *
            "the computation has frequencies in 1.0 .. 1000.0") (:warn,
            "the formula :xue2021 holds for mu_r_earth in 1.0 .. 1.0; " *
            "the computation has mu_r_earth in 1.0 .. 2.0") LineCableModels.validate(
            LineCableModels.domain(problem, formulation.options), formulation)
    end
end
