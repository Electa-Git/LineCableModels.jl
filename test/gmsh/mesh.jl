using Gmsh: gmsh
using GetDP_jll: GetDP_jll
using LineCableModels: meshreport
using LineCableModels.Commons: ComputationOptions
using LineCableModels.Engine: GmshBackend

@testset "Native processes" begin
    mktempdir() do directory
        commands = [`sh -c 'exit 3'`, `sleep 60`, `true`]
        logs = [joinpath(directory, "$k.log") for k in 1:3]
        labels = ["one", "two", "three"]
        failures = Exception[]
        elapsed = @elapsed try
            run(commands, logs, labels, ComputationOptions(GmshBackend, FEM; workers = 2))
        catch exception
            push!(failures, exception)
        end
        @test only(failures) isa ErrorException
        @test startswith(only(failures).msg, "one, log ")
        @test occursin("exit code 3, signal 0", only(failures).msg)
        @test elapsed < 10
        @test all(isfile, logs)
    end
end

# The mesh of the first frequency of each reference, of three insulated wires touching in
# trefoil, and of an elliptical duct with a wall of 3 mm. Gmsh's
# homology does not find a hole, and no element is inverted. Each material covers the area of the shapes of its
# regions within `ConductorGeometryTolerance`, the relative error of area that the drawing
# of a curve through points allows. The references were within 2.9e-5 and the wall within
# 2.4e-4. A wall meshed too coarse was 6.5 % short.
@testset "Gmsh mesh" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    options = ComputationOptions(GmshBackend, FEM; workers = 4)
    reference = Dict(REFERENCES)["two_insulated_wires"]
    R = LineCableModels.BaseGeometry.far(first(reference.system.designs).outer)
    trefoil = build(CableSystem, fill(first(reference.system.designs), 3),
        [Placement(-R, -1), Placement(R, -1), Placement(0, -1 + sqrt(3) * R)];
        connections = [[:core => 1], [:core => 2], [:core => 3]],
        id = "touching_trefoil", line_length = 1.0)
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    bore = Enclosure(
        :duct, LineCableModels.Elliptic(30e-3, 20e-3), Material(:insulator, Inf),
        [Terminal(:core, CablePart(:core, Circular(0.01), copper))])
    duct = build(CableDesign, "elliptical-duct-wall", bore,
        CablePart(:wall, offset(bore, 3e-3), Material(:insulator, Inf, 3)))
    wall = build(CableSystem, [duct], [Placement(0, -1)];
        connections = [[:core => 1]], id = "elliptical-duct-wall", line_length = 1.0)
    problems = [[case => LineParametersProblem(reference.system, reference.earth;
                     temperature = reference.temperature, frequencies = reference.frequencies[1:1])
                 for (case, reference) in REFERENCES];
                "touching_trefoil" => LineParametersProblem(trefoil, reference.earth;
                    temperature = reference.temperature, frequencies = reference.frequencies[1:1]);
                "elliptical-duct-wall" => LineParametersProblem(
                    wall, homogeneous(rho = 100.0, eps_r = 10.0); frequencies = [0.1])]
    mktempdir() do folder
        cd(folder) do
            tolerance = options.overrides.ConductorGeometryTolerance
            @testset "$case" for (case, problem) in problems
                formulation = FEM()
                model = extension.FieldModel(problem, formulation)
                f = only(problem.frequencies)
                sample = (; f,
                    media = formulation.equivalent_earth(
                        problem.earth, formulation.earth_properties, f),
                    Γ = LineCableModels.Engine.Γx(
                        formulation.options.Γ, complex(0.0, 2π * f)),
                    κ = ())
                report = extension.directory(model, options) do path
                    mesh = only(extension.run_gmsh(path, [sample], options))
                    return meshreport(joinpath(path, "mesh", mesh.stem * ".msh"))
                end
                @test (report.components, report.holes) == (1, 0)
                @test all(surface -> surface.minDetJac > 0, values(report.surfaces))
                for g in eachindex(model.materials)
                    regions = findall(==(g), model.material)
                    expected = sum(r -> area(problem.system.regions[r].shape), regions)
                    group = report.groups[2, extension.TAGS.material_base + g]
                    @test group.measure ≈ expected rtol = tolerance
                end
                for (t, terminal) in enumerate(problem.system.terminals)
                    @test report.groups[2, extension.TAGS.terminal_base + t].name ==
                          "LCM/terminal/$(lpad(t, 4, '0'))/$(terminal.label)"
                end
                for (c, design) in enumerate(problem.system.designs)
                    @test report.groups[1, extension.TAGS.cable_contour_base + c].name ==
                          "LCM/cable_contour/$(lpad(c, 4, '0'))/$(design.id)"
                end
            end
        end
    end
    # Gmsh leaves a wire 0.9 µm under the ground surface without elements and only warns. The
    # result was a Y of 1e-18 S/m. The model keeps such a wire 1e-3 of its radius deep, so its
    # placement and regions are set here in a model of the wire at 1 m.
    @testset "a mesh with an empty surface throws" begin
        design = first(reference.system.designs)
        system(y) = build(CableSystem, [design], [Placement(0.0, y)];
            connections = [[:core => 1]], id = "wire", line_length = 1.0)
        model = extension.FieldModel(
            LineParametersProblem(
                system(-1.0), reference.earth; frequencies = [1.0e4]),
            FEM())
        near = system(-R * (1 + 2e-5))
        copyto!(model.problem.system.placements, near.placements)
        copyto!(model.problem.system.regions, near.regions)
        sample = (; f = 1.0e4, media = reference.earth.layers, Γ = 0.0im, κ = ())
        mktempdir() do folder
            cd(folder) do
                extension.directory(model, options) do path
                    @test_throws "a surface without elements" extension.run_gmsh(
                        path, [sample], options)
                end
            end
        end
    end
end
