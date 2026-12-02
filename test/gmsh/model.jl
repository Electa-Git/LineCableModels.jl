using Gmsh: gmsh
using LineCableModels.Engine: admittivity, reductions, μ₀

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
        "milliken_solid_segments" => (81, 5, 7,
            [:binder, :semicon_inner, :xlpe, :semicon_outer, :bedding_inner,
                :bedding_outer, :jacket], [false]),
        "three_insulated_sectors" => (39, 3, 1, [:jacket], [false]),
        "three_cores_steel_pipe" => (9, 4, 4,
            [:a_insulation, :b_insulation, :c_insulation, :jacket], [false]))
    # Per case, the copies of a repeat by tag and count: the regions whose construction is a
    # `Strand`.
    coaxial = [:core_strands_1 => 6, :core_strands_2 => 12, :core_strands_3 => 18,
        :armour_wires => 40]
    strands = Dict("coaxial_circular_strands" => coaxial,
        "coaxial_rectangular_strands" => coaxial,
        "milliken_solid_segments" => [:segment => 6, :screen => 65],
        "three_insulated_sectors" => [:neutral_wires => 30])
    @testset "$case" for (case, reference) in REFERENCES
        regions, groups, layers, expected_layers, air = facts[case]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        model = FieldModel(problem, formulation)
        @test length(model.material) == length(problem.system.regions) == regions
        @test model.label == reductions(problem.system, FEM().options).label
        @test length(model.label) == length(problem.system.terminals)
        @test model.air == air
        @test length(model.materials) == groups
        @test count(model.layer) == layers
        @test [region.source.tag for region in problem.system.regions[findall(model.layer)]] ==
              expected_layers
        for (r, region) in enumerate(problem.system.regions)
            material = region.source.material
            group = model.materials[model.material[r]]
            @test group.conductor == (material isa Material{Float64, :conductor})
            @test group.constitutive == (group.conductor ? :linear : :lossless)
            @test group.σ == inv(material.rho)
            @test (group.εr, group.μr, group.T0, group.α, group.tanδ) ==
                  (material.eps_r, material.mu_r, material.T0, material.alpha,
                material.tan_delta)
        end
        copies = findall(==(Strand()), model.construction)
        tags = [region.source.tag for region in problem.system.regions[copies]]
        @test [tag => count(==(tag), tags) for tag in unique(tags)] ==
              get(strands, case, Pair{Symbol, Int}[])
    end

    copper = Material(:conductor, Inf)
    design = build(CableDesign, "wire",
        Terminal(:core, Region(:core_metal, Circular(0.0425), copper)))
    system = build(CableSystem, [design, design],
        [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [(core = 1,), (core = 2,)], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(rho = 0.1);
        frequencies = last(first(REFERENCES)).frequencies[1:10:end])
    @test_throws DomainError FieldModel(problem, formulation)

    reference = last(first(REFERENCES))
    system = build(CableSystem, reference.system.designs,
        [Placement(0.0, -support(reference.system.designs[1].outer)),
            reference.system.placements[2]];
        connections = [(core = 1,), (core = 2,)], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, reference.earth;
        frequencies = reference.frequencies[1:10:end])
    @test_throws DomainError FieldModel(problem, formulation)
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
    @testset "a lossy insulation reaches the model with the name of its law" begin
        polymer = Material(:insulator, 1.0e14, 2.3; tan_delta = 1.0e-3)
        metal = Region(:core_metal, Circular(0.0425), Material(:conductor, 1.7241e-8))
        design = build(CableDesign, "insulated_wire", Terminal(:core, metal),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [(core = 1,), (core = 2,)], id = "two_insulated_wires",
            line_length = 1.0)
        problem = LineParametersProblem(system, homogeneous(rho = 0.1);
            frequencies = reference.frequencies[1:10:end])
        lossy = FEM(insulation_admittance = :lossy)
        model = FieldModel(problem, lossy)
        r = findfirst(region -> region.source.tag == :core_insulation, problem.system.regions)
        @test model.materials[model.material[r]].constitutive == :lossy
        model.materials[1] = (; model.materials[1]..., constitutive = :absent)
        @test_throws ArgumentError LineCableModels.validate(model)
    end
    # The native file of a constitutive law and the formula of the package are one law. Gmsh's
    # parser evaluates the file from the model data, at a temperature away from the reference.
    # It evaluates the admittivity and the permeability of the air and of the earth from the
    # numbers of a process.
    @testset "the native files evaluate the laws of the formulation: $case" for case in (
        "coaxial_circular_strands", "three_cores_steel_pipe")
        reference = Dict(REFERENCES)[case]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = 65.0, frequencies = reference.frequencies[1:25:end])
        library = joinpath(pkgdir(LineCableModels), "ext", "LineCableModelsGmshExt", "getdp")
        @testset "$law" for law in (:lossless, :lossy)
            formulation = FEM(insulation_admittance = law, semicon_admittance = law)
            model = FieldModel(problem, formulation)
            equivalent = formulation.equivalent_earth(problem, formulation.earth_properties)
            mktempdir() do directory
                mkpath(joinpath(directory, "input"))
                extension.make_getdp(directory, model, ComputationOptions(GmshBackend, FEM))
                data = joinpath(directory, "input", "model_data.pro")
                entry = joinpath(directory, "entry.geo")
                write(entry,
                    "Include \"$data\";\nInclude \"$(joinpath(library, "parameters.pro"))\";\n")
                gmsh.initialize(String[], false, false)
                try
                    for (k, f) in enumerate(problem.frequencies)
                        gmsh.parser.clear()
                        earth = equivalent[k]
                        for (name, number) in (("FrequencyHz", f), ("GammaRe", 0.0),
                            ("GammaIm", 0.0), ("EarthSigma", inv(earth.rho)),
                            ("EarthEpsR", earth.eps_r), ("EarthMuR", earth.mu_r))
                            gmsh.parser.setNumber(name, [number])
                        end
                        gmsh.parser.parse(entry)
                        s = im * (2 * π * f)
                        media = (first(problem.earth.layers), earth)
                        @test complex.(gmsh.parser.getNumber("FEMMediumYRe"),
                            gmsh.parser.getNumber("FEMMediumYIm")) ==
                              [admittivity(medium, s) for medium in media]
                        @test gmsh.parser.getNumber("FEMMediumMu") ==
                              [μ₀ * medium.mu_r for medium in media]
                        for (r, region) in enumerate(problem.system.regions)
                            g = model.material[r]
                            ŷ = complex(only(gmsh.parser.getNumber("MaterialYRe_$g")),
                                only(gmsh.parser.getNumber("MaterialYIm_$g")))
                            @test ŷ ≈
                                  admittivity(formulation, region.source.material, f, 65.0) rtol=4eps()
                            @test only(gmsh.parser.getNumber("MaterialMu_$g")) ==
                                  μ₀ * region.source.material.mu_r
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
        metal = Region(:core_metal, Circular(0.0425), Material(:conductor, 1.7241e-8))
        design = build(CableDesign, "insulated_wire", Terminal(:core, metal),
            Region(:core_insulation, Offset(1.0e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [(core = 1,), (core = 2,)], id = "two_insulated_wires",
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
