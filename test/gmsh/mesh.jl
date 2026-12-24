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
    R = LineCableModels.BaseGeometry.far(boundary(first(reference.system.designs)))
    trefoil = build(CableSystem, fill(first(reference.system.designs), 3),
        [Placement(-R, -1), Placement(R, -1), Placement(0, -1 + sqrt(3) * R)];
        connections = [[:core => 1], [:core => 2], [:core => 3]],
        id = "touching_trefoil", line_length = 1.0)
    copper = Material(:conductor, 1.7241e-8, 1, 1, 20, 0.00393)
    bore = Enclosure(
        :duct, LineCableModels.Elliptic(30e-3, 20e-3), Material(:insulator, Inf),
        [Terminal(:core, Solid(:core, Circular(0.01), copper))])
    duct = build(CableDesign, "elliptical-duct-wall", bore,
        Solid(:wall, offset(bore, 3e-3), Material(:insulator, Inf, 3)))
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
                    expected = sum(i -> area(model.regions[i].shape),
                        findall(==(g), model.material))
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
    # The insulation is 0.3 mm thick and its size is half of that. The size of the bar alone
    # is 2.5 mm, too long for the field between the bar and a wire outside the insulation.
    @testset "a curve has the smallest size of the regions that it bounds" begin
        bar = Terminal(:core, Solid(:core, Rectangular(20.0e-3, 5.0e-3), copper))
        design = build(CableDesign, "insulated-bar", bar,
            Solid(:insulation, offset(bar, 0.3e-3), Material(:insulator, Inf, 2.3)))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[:core => 1]], id = "insulated-bar", line_length = 1.0)
        problem = LineParametersProblem(system, reference.earth; frequencies = [0.1])
        sample = (; f = 0.1, media = reference.earth.layers, Γ = 0.0im, κ = ())
        lengths = mktempdir() do folder
            cd(folder) do
                extension.directory(extension.FieldModel(problem, FEM()), options) do path
                    mesh = only(extension.run_gmsh(path, [sample], options))
                    gmsh.model.add("insulated-bar")
                    gmsh.merge(joinpath(path, "mesh", mesh.stem * ".msh"))
                    contour = gmsh.model.getEntitiesForPhysicalGroup(
                        1, extension.TAGS.terminal_contour_base + 1)
                    tags = [only(gmsh.model.mesh.getElements(1, curve)[2])
                            for curve in contour]
                    return gmsh.model.mesh.getElementQualities(
                        reduce(vcat, tags), "volume")
                end
            end
        end
        @test sum(lengths) ≈ 50.0e-3
        @test maximum(lengths) <= 0.15e-3 * (1 + 1e-9)
    end
    # Three cores touch, and so do two screen wires where the beds of two cores touch: four
    # circles have one point in common. The triangle at the tip of a cusp between them is thin,
    # and it keeps an inverse condition number near 1e-2. With a curved edge longer than its
    # distance from the contact, that of an element beside it was 1e-5.
    @testset "the elements beside a contact of four circles" begin
        polymer = Material(:insulator, Inf, 2.3)
        r, w = 8.0e-3, 1.0e-3
        d = 2 * (r + 2w) / sqrt(3)
        cores = map((:a, :b, :c), (0, 2π / 3, 4π / 3)) do name, θ
            core = Terminal(name, Solid(Symbol(name, :_core), Circular(5.0e-3), copper))
            insulation = Solid(Symbol(name, :_insulation), offset(core, 3.0e-3), polymer)
            wires = [Solid(Symbol(name, :_wire),
                         Circular(w, Placement((r + w) * cis(θ + π + π / 6 + k * π / 3))), copper)
                     for k in 0:5]
            screen = Terminal(Symbol(name, :_screen),
                Stranded(Symbol(name, :_bed), offset(insulation, 2w), polymer, wires))
            return LineCableModels.resolve(
                Placement(d * cos(θ), d * sin(θ)), Group(core, insulation, screen))
        end
        bundle = Enclosure(:filler, Circular(d + r + 2w), polymer, collect(cores))
        design = build(CableDesign, "screened-cores", bundle,
            Solid(:jacket, offset(bundle, 2.0e-3), polymer))
        system = build(CableSystem, [design], [Placement(0, -1)];
            connections = [[t.name => k for (k, t) in enumerate(terminals(design))]],
            id = "screened-cores", line_length = 1.0)
        problem = LineParametersProblem(system, reference.earth; frequencies = [0.1])
        sample = (; f = 0.1, media = reference.earth.layers, Γ = 0.0im, κ = ())
        report = mktempdir() do folder
            cd(folder) do
                extension.directory(extension.FieldModel(problem, FEM()), options) do path
                    mesh = only(extension.run_gmsh(path, [sample], options))
                    return meshreport(joinpath(path, "mesh", mesh.stem * ".msh"))
                end
            end
        end
        @test minimum(surface -> surface.minSICN, values(report.surfaces)) >= 1e-3
    end
    # The segments of a Milliken conductor touch where their corners begin. In a coarse mesh,
    # Gmsh stopped there when a chord had more than two edges, or when the edges of a side
    # grew without a limit.
    @testset "the segments of a Milliken conductor in a coarse mesh" begin
        milliken = Dict(REFERENCES)["milliken_solid_segments"]
        coarse = ComputationOptions(GmshBackend, FEM; workers = 1, mesh_size_factor = 2.0)
        problem = LineParametersProblem(
            milliken.system, milliken.earth; frequencies = [1.0e5])
        sample = (; f = 1.0e5, media = milliken.earth.layers, Γ = 0.0im, κ = ())
        mktempdir() do folder
            cd(folder) do
                extension.directory(extension.FieldModel(problem, FEM()), coarse) do path
                    mesh = joinpath(path, "mesh",
                        only(extension.run_gmsh(path, [sample], coarse)).stem * ".msh")
                    report = meshreport(mesh)
                    @test minimum(surface -> surface.minSICN, values(report.surfaces)) >=
                          1e-3
                    lists = eachmatch(r"FEMChordCurves~\{\d+\}\(\) = \{([^}]*)\}",
                        read(joinpath(path, "input", "physical.geo"), String))
                    chords = [parse(Int, tag) for list in lists
                              for tag in split(list[1], ',')]
                    gmsh.model.add("milliken")
                    gmsh.merge(mesh)
                    @test !isempty(chords)
                    @test all(chords) do tag
                        sum(length, gmsh.model.mesh.getElements(1, tag)[2]) == 2
                    end
                    gmsh.model.remove()
                end
            end
        end
    end
    # Gmsh leaves a wire 0.04 µm under the ground surface without elements and only warns. The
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
        near = system(-R * (1 + 1e-6))
        copyto!(model.problem.system.placements, near.placements)
        copyto!(model.regions, regions(near))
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
