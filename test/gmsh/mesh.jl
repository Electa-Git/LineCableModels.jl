using Gmsh: gmsh
using GetDP_jll: GetDP_jll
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

@testset "Gmsh mesh" begin
    extension = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
    references = Dict(REFERENCES)
    mktempdir() do folder
        cd(folder) do
            # A computation at one frequency keeps its run, with the mesh of its sample.
            runs = Dict(map(("two_bare_wires", "two_insulated_wires",
                "three_insulated_sectors")) do case
                reference = references[case]
                problem = LineParametersProblem(reference.system, reference.earth;
                    temperature = reference.temperature,
                    frequencies = reference.frequencies[1:1])
                compute(problem, FEM(); workers = 2, keep_run_directory = true)
                run = only(readdir(
                    joinpath(folder, ".linecablemodels", "fem", problem.system.id);
                    join = true))
                return case => (model = extension.FieldModel(problem, FEM()), run,
                    path = joinpath(run, "mesh", "sample-0001.msh"))
            end)
            gmsh.initialize(String[], false, false)
            try
                @testset "$case" for (case, (; model, run, path)) in runs
                    @test "FEMCircleSegments = 96;" in readlines(joinpath(run, "input", "model_data.pro"))
                    @test extension.validate(path, model) == path
                end
                # The faults derive from the mesh of the cable of three sectors, whose
                # terminals consist of several surfaces and whose regions take three materials.
                @testset "a damaged mesh is refused" begin
                    (; model, path) = runs["three_insulated_sectors"]
                    absent = joinpath(dirname(path), "absent.msh")
                    @test_throws "mesh_path: mesh file does not exist: $absent" (
                        extension.validate(absent, model))
                    tags = extension.TAGS
                    faulty = joinpath(dirname(path), "faulty.msh")
                    # Each fault damages the valid mesh in the current Gmsh model and
                    # returns the start of the refusal. The loop writes the copy as the
                    # package writes a mesh: binary, version 4.1, with the curves of no
                    # physical group.
                    faults = (
                        # The mesh loses its surfaces.
                        function ()
                            gmsh.model.removeEntities(gmsh.model.getEntities(2))
                            return "mesh_dimension: $faulty has no surfaces"
                        end,
                        # An empty volume makes the mesh three-dimensional.
                        function ()
                            gmsh.model.addDiscreteEntity(3)
                            return "mesh_dimension: $faulty must be two-dimensional"
                        end,
                        # The air has lost its physical group.
                        function ()
                            gmsh.model.removePhysicalGroups([(2, tags.air)])
                            return "physical_groups: $faulty is missing " *
                                   string((2, tags.air, "LCM/domain/air"))
                        end,
                        # A curve of the first measurement line has no elements.
                        function ()
                            curve = first(gmsh.model.getEntitiesForPhysicalGroup(
                                1, tags.measurement_line_base + 1))
                            gmsh.model.mesh.removeElements(1, curve)
                            return "physical_groups: $faulty has no elements on entity " *
                                   "$curve in LCM/measurement_line/0001"
                        end,
                        # A boundary curve of no physical group has no elements.
                        function ()
                            curve = first(c
                            for (_, c) in gmsh.model.getEntities(1)
                            if isempty(gmsh.model.getPhysicalGroupsForEntity(1, c)))
                            gmsh.model.mesh.removeElements(1, curve)
                            return "material_partition: $faulty curve $curve has no " *
                                   "boundary elements"
                        end,
                        # A surface of the first terminal keeps one element, so most edges
                        # of its boundary curves lie on no element of the surface.
                        function ()
                            surface = first(gmsh.model.getEntitiesForPhysicalGroup(
                                2, tags.terminal_base + 1))
                            elements = only(gmsh.model.mesh.getElements(2, surface)[2])
                            gmsh.model.mesh.removeElements(2, surface, elements[2:end])
                            return "material_partition: $faulty surface $surface " *
                                   "does not cover boundary curve"
                        end,
                        # A surface of the first terminal lacks one element whose nodes all
                        # lie inside it, so each edge of that element lies on one element.
                        function ()
                            surface = first(gmsh.model.getEntitiesForPhysicalGroup(
                                2, tags.terminal_base + 1))
                            inside = Set(first(gmsh.model.mesh.getNodes(2, surface)))
                            _, elements,
                            nodes = gmsh.model.mesh.getElements(2, surface)
                            k = findfirst(
                                k -> all(in(inside), only(nodes)[(3k - 2):(3k)]),
                                eachindex(only(elements)))
                            gmsh.model.mesh.removeElements(2, surface, [only(elements)[k]])
                            return "material_partition: $faulty surface $surface has " *
                                   "missing, overlapping or nonconformal elements"
                        end,
                        # The nodes of a surface of the first terminal meet at one point.
                        function ()
                            surface = first(gmsh.model.getEntitiesForPhysicalGroup(
                                2, tags.terminal_base + 1))
                            for node in
                                first(gmsh.model.mesh.getNodes(2, surface, true))
                                gmsh.model.mesh.setNode(node, [0.0, 0.0, 0.0], Float64[])
                            end
                            return "material_partition: $faulty surface $surface has no " *
                                   "positive-area elements"
                        end,
                        # The cable shrinks by 3 % toward the mean of its nodes. Each
                        # material then covers 6 % less than its regions.
                        function ()
                            nodes = unique(node
                            for material in model.materials
                            for node in first(gmsh.model.mesh.getNodesForPhysicalGroup(
                                2, material.tag)))
                            points = [first(gmsh.model.mesh.getNode(node))
                                      for node in nodes]
                            center = sum(points) / length(points)
                            for (node, point) in zip(nodes, points)
                                gmsh.model.mesh.setNode(
                                    node, center + 0.97 * (point - center), Float64[])
                            end
                            return "material_partition: $faulty material " *
                                   "$(first(model.materials).name) covers"
                        end,
                        # A surface of the first terminal also joins the group of the last
                        # material, which the check reads after the material of the surface.
                        function ()
                            surface = first(gmsh.model.getEntitiesForPhysicalGroup(
                                2, tags.terminal_base + 1))
                            material = last(model.materials)
                            surfaces = gmsh.model.getEntitiesForPhysicalGroup(
                                2, material.tag)
                            gmsh.model.removePhysicalGroups([(2, material.tag)])
                            gmsh.model.addPhysicalGroup(
                                2, [surfaces; surface], material.tag, material.name)
                            return "material_partition: $faulty has a surface with " *
                                   "multiple material laws"
                        end,
                        # The physical group of the first terminal also contains the air.
                        function ()
                            tag = tags.terminal_base + 1
                            name = gmsh.model.getPhysicalName(2, tag)
                            surfaces = [gmsh.model.getEntitiesForPhysicalGroup(2, tag);
                                        gmsh.model.getEntitiesForPhysicalGroup(2, tags.air)]
                            gmsh.model.removePhysicalGroups([(2, tag)])
                            gmsh.model.addPhysicalGroup(2, surfaces, tag, name)
                            return "material_partition: $faulty terminal 1 has " *
                                   "duplicate or nonconductive surface ownership"
                        end,
                        # The physical group of the first terminal loses its first entity.
                        function ()
                            tag = tags.terminal_base + 1
                            name = gmsh.model.getPhysicalName(2, tag)
                            surfaces = gmsh.model.getEntitiesForPhysicalGroup(2, tag)
                            gmsh.model.removePhysicalGroups([(2, tag)])
                            gmsh.model.addPhysicalGroup(2, surfaces[2:end], tag, name)
                            return "material_partition: $faulty has a conductor " *
                                   "surface with no terminal owner"
                        end,
                        # The first measurement line gains an element on a node of no element
                        # of the field, on a curve of the line inside a face. The partition
                        # of the materials already refuses such an element on a curve that
                        # bounds a face.
                        function ()
                            bounding = Set(abs(c) for (_, s) in gmsh.model.getEntities(2)
                            for (_, c) in gmsh.model.getBoundary(
                                [(2, s)], false, false, false))
                            curve = first(c
                            for c in gmsh.model.getEntitiesForPhysicalGroup(
                                    1, tags.measurement_line_base + 1) if c ∉ bounding)
                            node = Int(gmsh.model.mesh.getMaxNodeTag()) + 1
                            first_node = first(gmsh.model.mesh.getNodes(1, curve, true)[1])
                            gmsh.model.mesh.addNodes(1, curve, [node], [0.0, 0.0, 0.0])
                            gmsh.model.mesh.addElementsByType(curve, 1, Int[],
                                [Int(first_node), node])
                            return "measurement_line: $faulty line 1 has a node off the field"
                        end)
                    for (name, value) in
                        (("Mesh.Binary", 1), ("Mesh.SaveAll", 1),
                        ("Mesh.MshFileVersion", 4.1))
                        gmsh.option.setNumber(name, value)
                    end
                    for fault in faults
                        gmsh.model.add("fault")
                        message = try
                            gmsh.merge(path)
                            text = fault()
                            gmsh.write(faulty)
                            text
                        finally
                            gmsh.model.remove()
                        end
                        @testset "$(replace(message, "$faulty " => ""))" begin
                            @test_throws message extension.validate(faulty, model)
                        end
                    end
                end
            finally
                gmsh.finalize()
            end
        end
    end
end
