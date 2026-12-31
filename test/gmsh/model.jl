using Gmsh: gmsh
using LineCableModels.Engine: admittivity, μ₀

@testset "Gmsh field model" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    FieldModel = extension.FieldModel
    formulation = FEM()
    facts = Dict(
        "two_bare_wires" => (2, 1, [false, false]),
        "two_insulated_wires" => (4, 2, [false, false]),
        "coaxial_circular_strands" => (85, 5, [false]),
        "coaxial_rectangular_strands" => (85, 5, [false]),
        "overhead_bare_wires" => (2, 1, [true, true]),
        "mixed_bare_wires" => (2, 1, [true, false]),
        "one_bare_wire" => (1, 1, [true]),
        "one_insulated_sector" => (3, 2, [false]),
        "milliken_solid_segments" => (106, 5, [false]),
        "three_insulated_sectors" => (39, 3, [false]),
        "three_cores_steel_pipe" => (9, 4, [false]))
    @testset "$case" for (case, reference) in REFERENCES
        placed, groups, air = facts[case]
        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = reference.temperature,
            frequencies = reference.frequencies[1:10:end])
        model = FieldModel(problem, formulation)
        @test length(model.material) == length(model.regions) == placed
        @test model.air == air
        @test length(model.materials) == groups
    end

    copper = Material(:conductor; electric = (; rho = Inf))
    design = build(CableDesign, "wire",
        Terminal(:core, Solid(:core_metal, Circular(0.0425), copper)))
    system = build(CableSystem, [design, design],
        [Placement(0.0, -1.0), Placement(1.0, -1.0)];
        connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, homogeneous(electric = (; rho = 0.1));
        frequencies = last(first(REFERENCES)).frequencies[1:10:end])
    @test_throws DomainError FieldModel(problem, formulation)

    reference = last(first(REFERENCES))
    system = build(CableSystem, reference.system.designs,
        [Placement(0.0, -far(boundary(reference.system.designs[1]))),
            reference.system.placements[2]];
        connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
    problem = LineParametersProblem(system, reference.earth;
        frequencies = reference.frequencies[1:10:end])
    # The wire that touches the ground surface lies 1e-3 of its radius under it in the model.
    @test first(FieldModel(problem, formulation).problem.system.placements).y ≈
          -1.001far(boundary(reference.system.designs[1])) rtol = 1e-12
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
    # The native file of a constitutive relation and the formula of the package are one
    # relation. Gmsh's parser evaluates the file from the model data, at a temperature away
    # from the reference. It evaluates the admittivity and the permeability of the air and
    # of the earth from the numbers of a process.
    @testset "the native files evaluate the relations of the formulation: $case" for (
        case, reference) in REFERENCES

        problem = LineParametersProblem(reference.system, reference.earth;
            temperature = 65.0, frequencies = reference.frequencies[1:25:end])
        library = joinpath(pkgdir(LineCableModels), "ext", "LineCableModelsGmshExt", "getdp")
        @testset "$relation" for relation in (:lossless, :lossy)
            formulation = FEM(
                insulation_admittance = relation, semicon_admittance = relation)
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
                            ("GammaIm", 0.0), ("EarthSigma", inv(earth.ρ)),
                            ("EarthEpsR", earth.εᵣ), ("EarthMuR", earth.μᵣ))
                            gmsh.parser.setNumber(name, [number])
                        end
                        gmsh.parser.parse(entry)
                        @test complex.(gmsh.parser.getNumber("FEMMediumYRe"),
                            gmsh.parser.getNumber("FEMMediumYIm")) ==
                              [medium.ŷ for medium in media]
                        @test gmsh.parser.getNumber("FEMMediumMu") ==
                              [μ₀ * medium.μᵣ for medium in media]
                        for (r, region) in enumerate(regions(problem.system))
                            g = model.material[r]
                            ŷ = complex(only(gmsh.parser.getNumber("MaterialYRe_$g")),
                                only(gmsh.parser.getNumber("MaterialYIm_$g")))
                            @test ŷ ≈
                                  admittivity(formulation, region.material, f, 65.0) rtol=4eps()
                            @test only(gmsh.parser.getNumber("MaterialMu_$g")) ==
                                  μ₀ * region.material.electric.μᵣ
                        end
                    end
                finally
                    gmsh.finalize()
                end
            end
        end
    end
    @testset "a magnetic earth and a scan outside a relation warn" begin
        polymer = Material(:insulator;
            electric = (; rho = 1.0e14, eps_r = 2.3, tan_delta = 1.0e-3))
        metal = Solid(:core_metal, Circular(0.0425), Material(:conductor;
            electric = (; rho = 1.7241e-8)))
        design = build(CableDesign, "insulated_wire", Terminal(:core, metal),
            Solid(:core_insulation, offset(metal, 1.0e-3), polymer))
        system = build(CableSystem, [design, design],
            [Placement(0.0, -1.0), Placement(1.0, -1.0)];
            connections = [[:core => 1], [:core => 2]], id = "two_insulated_wires",
            line_length = 1.0)
        earth = EarthModel((EarthLayer(electric = (; rho = Inf)),
            EarthLayer(electric = (; rho = 100.0, eps_r = 10.0, mu_r = 2.0), thickness = 5.0),
            EarthLayer(electric = (; rho = 50.0, eps_r = 5.0))))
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
