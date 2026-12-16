"""
$(TYPEDSIGNATURES)

Run `commands` with at most `options.workers` processes at once. Each process writes its
output to the path of the same index in `logs`. After the first failure, the other processes
are stopped with SIGTERM, then SIGKILL after two seconds. Return nothing after every process
stops.

# Errors

- Throws `ErrorException` with the label, log path, cause, and last twenty log lines of the
  first failed command.
- The cause of a process failure contains its exit code and signal.
- Rethrows `InterruptException` after all processes stop.
"""
function Base.run(commands::Vector{Cmd}, logs::Vector{String}, labels::Vector{String},
        options::ComputationOptions{GmshBackend})
    processes = Base.Process[]
    stopping = Ref(false)
    failures = Pair{Int, Exception}[]
    pool = @async asyncmap(eachindex(commands); ntasks = options.workers) do k
        try
            open(logs[k], "w") do io
                stopping[] && return
                process = run(pipeline(commands[k]; stdout = io, stderr = io); wait = false)
                push!(processes, process)
                wait(process)
                if !success(process) && !stopping[]
                    error("exit code $(process.exitcode), signal $(process.termsignal)")
                end
                return
            end
        catch exception
            if !stopping[]
                if exception isa InterruptException
                    push!(failures, k => exception)
                else
                    cause = sprint(showerror, exception)
                    tail = isfile(logs[k]) ? join(last(readlines(logs[k]), 20), '\n') : ""
                    message = labels[k] * ", log " * logs[k] * "\n" * cause * "\n" * tail
                    push!(failures, k => ErrorException(message))
                end
                stopping[] = true
            end
        end
        return
    end
    try
        while !istaskdone(pool) && !stopping[]
            sleep(0.02)
        end
    finally
        stopping[] = true
        deadline = time() + 2
        terminated = Set{Base.Process}()
        while !istaskdone(pool) || any(process_running, processes)
            for process in processes
                if process_running(process) &&
                   (!(process in terminated) || time() >= deadline)
                    kill(process, time() < deadline ? Base.SIGTERM : Base.SIGKILL)
                    push!(terminated, process)
                end
            end
            sleep(0.02)
        end
        for process in processes
            wait(process)
        end
        wait(pool)
    end
    isempty(failures) || throw(last(first(failures)))
    return
end

"""
$(TYPEDSIGNATURES)

Validate the two-dimensional mesh at `path` for `model` in the caller's initialized Gmsh
session. Check the physical groups, material coverage, surface edge incidence, material
and terminal ownership, and measurement lines whose nodes are nodes of the field.

For each material, compare the area from element vertices with its regions' area
\\[m²\\], within a relative tolerance of `1e-8` plus the chord allowance

```math
A_{\\mathrm{chord}} = \\frac{h^2}{6} \\sum_{\\mathrm{curves}} |\\varphi|,
```

where ``h²`` is the longest boundary edge squared \\[m²\\]. The angle ``\\varphi`` is the
signed turn \\[rad\\] of every curve in the regions' contours, with zero for a segment.
A curve of angle ``|\\varphi|``
cut into chords of length at most ``h`` loses at most ``|\\varphi|h²/12`` of area, so the
allowance is twice that loss. The area integral of a higher-order element is computed with
its Jacobian. Return `path` unchanged, and restore the caller's current Gmsh model.

# Errors

- Throws `ErrorException` with the failed check and mesh path.
"""
function validate(path::AbstractString, model::FieldModel)
    isfile(path) || error("mesh_path: mesh file does not exist: $path")
    current = gmsh.model.getCurrent()
    gmsh.model.add("LineCableModels-validation-$(time_ns())")
    try
        gmsh.merge(path)
        isempty(gmsh.model.getEntities(2)) && error("mesh_dimension: $path has no surfaces")
        isempty(gmsh.model.getEntities(3)) ||
            error("mesh_dimension: $path must be two-dimensional")
        expected = [
            (2, TAGS.air, "LCM/domain/air"),
            (2, TAGS.earth, "LCM/domain/earth"),
            (2, TAGS.air_pml, "LCM/domain/air_pml"),
            (2, TAGS.earth_pml, "LCM/domain/earth_pml"),
            (2, TAGS.pml, "LCM/domain/pml"),
            (1, TAGS.outer_boundary, "LCM/boundary/magnetic_dirichlet"),
            (1, TAGS.outer_air_boundary, "LCM/boundary/electric_reference_air"),
            (1, TAGS.outer_earth_boundary, "LCM/boundary/electric_reference_earth"),
            (1, TAGS.pml_inner_boundary, "LCM/boundary/pml_inner"),
            (1, TAGS.interface, "LCM/interface/air_earth"),
            (2, TAGS.conductors, "LCM/domain/conductors")
        ]
        for (i, terminal) in enumerate(model.problem.system.terminals)
            name = @sprintf("LCM/measurement_line/%04d", i)
            push!(expected, (1, TAGS.measurement_line_base + 2i - 1, name))
            name = @sprintf("LCM/terminal/%04d/%s", i, terminal.label)
            push!(expected, (2, TAGS.terminal_base + i, name))
            name = @sprintf("LCM/terminal_contour/%04d", i)
            push!(expected, (1, TAGS.terminal_contour_base + i, name))
        end
        for material in model.materials
            push!(expected, (2, material.tag, material.name))
        end
        available = Set((dim, tag, gmsh.model.getPhysicalName(dim, tag))
        for (dim, tag) in gmsh.model.getPhysicalGroups())
        for group in expected
            group in available || error("physical_groups: $path is missing $group")
            dim, tag, name = group
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                element_tags = gmsh.model.mesh.getElements(dim, entity)[2]
                any(!isempty, element_tags) || error(
                    "physical_groups: $path has no elements on entity $entity in $name")
            end
        end
        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        points = Dict(tag => (coordinates[3i - 2], coordinates[3i - 1])
        for (i, tag) in enumerate(node_tags))
        element_properties = Dict(kind => gmsh.model.mesh.getElementProperties(kind)
        for kind in first(gmsh.model.mesh.getElements()))
        curve_edges = Dict{Int, Vector{Tuple{UInt64, UInt64}}}()
        for (_, curve) in gmsh.model.getEntities(1)
            edges = Tuple{UInt64, UInt64}[]
            kinds, _, blocks = gmsh.model.mesh.getElements(1, curve)
            for (kind, vertices) in zip(kinds, blocks)
                n = element_properties[kind][4]
                for i in 1:n:length(vertices)
                    push!(edges, minmax(vertices[i], vertices[i + 1]))
                end
            end
            curve_edges[curve] = edges
        end
        areas = Dict{Int, Float64}()
        sizes = Dict{Int, Float64}()
        field_nodes = Set{UInt64}()
        for (_, surface) in gmsh.model.getEntities(2)
            incidence = Dict{Tuple{UInt64, UInt64}, Int}()
            surface_area = 0.0
            kinds, _, blocks = gmsh.model.mesh.getElements(2, surface)
            for (kind, vertices) in zip(kinds, blocks)
                union!(field_nodes, vertices)
                _, _, order, n, _, primary = element_properties[kind]
                for i in 1:n:length(vertices)
                    for corner in 0:(primary - 1)
                        edge = minmax(vertices[i + corner], vertices[i + mod(corner + 1, primary)])
                        incidence[edge] = get(incidence, edge, 0) + 1
                    end
                    if order == 1
                        a = points[vertices[i]]
                        for corner in 1:(primary - 2)
                            b,
                            c = points[vertices[i + corner]],
                            points[vertices[i + corner + 1]]
                            surface_area += abs((b[1] - a[1]) * (c[2] - a[2]) -
                                                (b[2] - a[2]) * (c[1] - a[1])) / 2
                        end
                    end
                end
                if order > 1
                    local_points,
                    weights = gmsh.model.mesh.getIntegrationPoints(kind, "Gauss$(2order)")
                    _, determinants,
                    _ = gmsh.model.mesh.getJacobians(kind, local_points, surface)
                    surface_area += sum(abs(value) * weights[mod1(i, length(weights))]
                    for (i, value) in enumerate(determinants))
                end
            end
            surface_area > 0 ||
                error("material_partition: $path surface $surface has no positive-area elements")
            boundary = Set{Tuple{UInt64, UInt64}}()
            longest = 0.0
            for (_, curve) in gmsh.model.getBoundary([(2, surface)], false, false, false)
                edges = curve_edges[curve]
                isempty(edges) &&
                    error("material_partition: $path curve $curve has no boundary elements")
                for edge in edges
                    push!(boundary, edge)
                    get(incidence, edge, 0) == 1 || error(
                        "material_partition: $path surface $surface does not cover boundary curve $curve")
                    a, b = points[edge[1]], points[edge[2]]
                    longest = max(longest, (a[1] - b[1])^2 + (a[2] - b[2])^2)
                end
            end
            all(n == (edge in boundary ? 1 : 2) for (edge, n) in incidence) || error(
                "material_partition: $path surface $surface has missing, overlapping or nonconformal elements")
            areas[surface] = surface_area
            sizes[surface] = longest
        end
        assigned = Set{Int}()
        contours = [Contour(region.shape) for region in model.problem.system.regions]
        for (g, material) in enumerate(model.materials)
            surfaces = gmsh.model.getEntitiesForPhysicalGroup(2, material.tag)
            any(surface -> surface in assigned, surfaces) && error(
                "material_partition: $path has a surface with multiple material laws")
            union!(assigned, surfaces)
            indices = findall(==(g), model.material)
            expected_area = sum(area(model.problem.system.regions[r].shape)
            for r in indices)
            actual = sum(areas[surface] for surface in surfaces)
            h2 = maximum(sizes[surface] for surface in surfaces)
            total_turn = sum(
                2π * turn(curve).fraction for r in indices
                for contour in (contours[r],)
                for boundary in (contour.outer, contour.holes...)
                for curve in boundary;
                init = 0.0)
            allowance = total_turn * h2 / 6
            abs(actual - expected_area) <= 1e-8 * expected_area + allowance || error(
                "material_partition: $path material $(material.name) covers $actual m², expected $expected_area m²")
        end
        conductor_surfaces = Set{Int}()
        for material in model.materials
            material.conductor || continue
            union!(conductor_surfaces, gmsh.model.getEntitiesForPhysicalGroup(2, material.tag))
        end
        terminals = Set{Int}()
        for i in eachindex(model.problem.system.terminals)
            surfaces = gmsh.model.getEntitiesForPhysicalGroup(2, TAGS.terminal_base + i)
            any(surface -> surface in terminals || surface ∉ conductor_surfaces, surfaces) &&
                error(
                    "material_partition: $path terminal $i has duplicate or nonconductive surface ownership")
            union!(terminals, surfaces)
        end
        terminals == conductor_surfaces ||
            error("material_partition: $path has a conductor surface with no terminal owner")
        for i in eachindex(model.problem.system.terminals), part in (2i - 1, 2i)

            tag = TAGS.measurement_line_base + part
            (1, tag) in gmsh.model.getPhysicalGroups(1) || continue
            for curve in gmsh.model.getEntitiesForPhysicalGroup(1, tag),
                block in last(gmsh.model.mesh.getElements(1, curve))

                issubset(block, field_nodes) ||
                    error("measurement_line: $path line $i has a node off the field")
            end
        end
    finally
        gmsh.model.remove()
        isempty(current) || gmsh.model.setCurrent(current)
    end
    return path
end
