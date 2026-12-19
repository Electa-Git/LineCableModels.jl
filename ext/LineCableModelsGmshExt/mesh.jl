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

Measure the two-dimensional mesh written at `path`, in a model of its own in the Gmsh
session of the caller, or in a session that the method opens and closes. Restore the
caller's current model. The measurements are Gmsh's own, and they read the mesh alone.

# Returns

A named tuple with these entries.

- `components` and `holes`: the ranks of the homology groups ``H_0`` and ``H_1`` of the
  mesh, as Gmsh computes them: the number of its connected parts and of its holes. The mesh
  of a cross-section with its domain has one part and no hole. A region that Gmsh left
  without elements inside it is a hole.
- `surfaces`: for the tag of each surface, its number of `elements`, its `area` \\[m²\\],
  and the least determinant of the Jacobian `minDetJac` \\[m²\\] and the least signed inverse
  condition number `minSICN` \\[dimensionless\\] of its elements.
- `groups`: for each physical group, keyed by its dimension and tag, its `name`, its
  `entities` and its `measure`: the length \\[m\\] of a group of curves, the area
  \\[m²\\] of a group of surfaces, zero for a group of points.
"""
function meshreport(path::AbstractString)
    owned = !Bool(gmsh.isInitialized())
    owned && gmsh.initialize(String[], false, false)
    current = gmsh.model.getCurrent()
    gmsh.model.add("LineCableModels-mesh-$(time_ns())")
    try
        gmsh.merge(path)
        mesh = gmsh.model.mesh
        surfaces = Dict(map(gmsh.model.getEntities(2)) do (_, surface)
            tags = reduce(vcat, mesh.getElements(2, surface)[2]; init = UInt64[])
            return Int(surface) => (elements = length(tags),
                area = sum(mesh.getElementQualities(tags, "volume"); init = 0.0),
                minDetJac = minimum(mesh.getElementQualities(tags, "minDetJac"); init = Inf),
                minSICN = minimum(mesh.getElementQualities(tags, "minSICN"); init = Inf))
        end)
        groups = Dict(map(gmsh.model.getPhysicalGroups()) do (dim, tag)
            entities = Int.(gmsh.model.getEntitiesForPhysicalGroup(dim, tag))
            blocks = (b for e in entities for b in mesh.getElements(dim, e)[2])
            tags = reduce(vcat, blocks; init = UInt64[])
            measure = dim == 0 ? 0.0 :
                      sum(mesh.getElementQualities(tags, "volume"); init = 0.0)
            name = gmsh.model.getPhysicalName(dim, tag)
            return (Int(dim), Int(tag)) => (; name, entities, measure)
        end)
        # Gmsh stores the bases of the homology as physical groups. The method computes the
        # homology after it reads the groups.
        mesh.addHomologyRequest("Homology", Int[], Int[], [0, 1])
        bases = mesh.computeHomology()
        return (components = count(base -> first(base) == 0, bases),
            holes = count(base -> first(base) == 1, bases), surfaces, groups)
    finally
        gmsh.model.remove()
        if owned
            gmsh.finalize()
        elseif !isempty(current)
            gmsh.model.setCurrent(current)
        end
    end
end
