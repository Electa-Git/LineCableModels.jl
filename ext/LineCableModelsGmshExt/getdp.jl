"""
$(TYPEDSIGNATURES)

Write `value` under `name` in the syntax that the parsers of Gmsh and GetDP share. A number
has 17 significant digits, a list of numbers is in braces and a string in quotes. A record
writes each of its values under `name` followed by the value's own name, and a list of
records writes record `i` with the suffix `~{i-1}`. A name that a record lacks is not
written. An empty list of another element type is an empty list.

# Errors

- `ArgumentError` for a string that holds `"`, which neither parser reads.
- `ArgumentError` for a nonempty list of another element type.
"""
function define(io::IO, name::AbstractString, value::Real)
    println(io, name, " = ", @sprintf("%.17g", Float64(value)), ";")
    return
end

function define(io::IO, name::AbstractString,
        value::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}})
    println(io, name, "() = {",
        join((@sprintf("%.17g", Float64(number)) for number in value), ", "), "};")
    return
end

function define(io::IO, name::AbstractString, value::AbstractString)
    occursin('"', value) &&
        throw(ArgumentError("$name: Gmsh and GetDP read no \" in $value"))
    println(io, name, " = \"", value, "\";")
    return
end

function define(io::IO, name::AbstractString, record::NamedTuple)
    for (field, value) in pairs(record)
        define(io, string(name, field), value)
    end
    return
end

function define(io::IO, name::AbstractString, value::AbstractVector)
    isempty(value) || throw(ArgumentError("$name: a list holds numbers or records"))
    println(io, name, "() = {};")
    return
end

function define(io::IO, name::AbstractString, records::AbstractVector{<:NamedTuple})
    for (i, record) in enumerate(records), (field, value) in pairs(record)

        define(io, string(name, field, "~{", i - 1, "}"), value)
    end
    return
end

"""
$(TYPEDSIGNATURES)

Write the native model data of `model` to `input/model_data.pro` of the run directory at
`path`, with the mesh and solver controls in `options`. Write also the vacuum permittivity
and permeability of the package.
Write ``FEMCircleSegments=segments(τ)``, where ``τ=ConductorGeometryTolerance``.
Each region's mesh parameters come from `section`.
The data have no frequency, and one file serves every frequency of the model.

A material group gives the name of its constitutive law as `MaterialConstitutive~{<index
from 0>}`.
It gives the properties of its material as lists by group, and the writer writes them as
the model stores them. The native file of the law, under `getdp/constitutive`, evaluates the
admittivity ``\\hat{y}`` \\[S/m\\] of the group from them, the temperature of the problem and
the frequency.

The data of the air are its conductivity \\[S/m\\], its relative permittivity and its
relative permeability \\[dimensionless\\]. They come from the first layer of the earth model.
Coordinates and lengths are in \\[m\\].

The data are the same for every sample of a run. Each process gets the frequency, the
wavenumbers and the equivalent earth of its sample on its command line. Return the data, as
`define` writes them.
"""
function make_getdp(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    system = model.problem.system
    controls = options.overrides
    materials = model.materials
    air = first(model.problem.earth.layers)
    data = (; NumTerminals = length(system.terminals), NumCables = length(system.designs),
        NumMaterialGroups = length(materials), CADGeometryTolerance = 1e-8,
        # The divisions of each region give ConductorThicknessElements to the native files.
        Base.structdiff(controls, NamedTuple{(:ConductorThicknessElements,)})...,
        DomainSizeFactor = options.domain_size_factor,
        MeshSizeFactor = options.mesh_size_factor, PmlReflection = options.pml_reflection,
        MaxElements = options.max_elements,
        FEMCircleSegments = segments(controls.ConductorGeometryTolerance),
        Eps0 = ε₀, Mu0 = μ₀,
        CableX = [at.x for at in system.placements],
        CableY = [at.y for at in system.placements],
        CableRadius = [far(boundary(design)) for design in system.designs],
        NumRegions = length(model.regions),
        Region = map(eachindex(model.regions)) do i
            (; shape) = model.regions[i]
            s = section(shape, shape, controls)
            return (
                H = s.h, Width = s.width, Divisions = s.divisions, Fraction = s.fraction)
        end,
        Cable = [(SizingRegions = [r - 1],)
                 for r in cumsum([length(regions(design)) for design in system.designs])],
        AIR_EM = TAGS.air, EARTH_EM = TAGS.earth, AIR_PML = TAGS.air_pml,
        EARTH_PML = TAGS.earth_pml, PASSIVE_CABLE = TAGS.passive, METAL = TAGS.conductors,
        CHARGE_EARTH = TAGS.charge_earth, DIRECT_EARTH = TAGS.direct_earth,
        CHARGE_BOUNDARY = TAGS.charge_boundary, DOMAIN_PML = TAGS.pml,
        OUTBND_EM = TAGS.outer_boundary, OUTBND_ELE_AIR = TAGS.outer_air_boundary,
        OUTBND_ELE_REF = TAGS.outer_earth_boundary, INTERFACE_AIR_SOIL = TAGS.interface,
        INNER_PML_BND = TAGS.pml_inner_boundary, TERMINAL = TAGS.terminal_base + 1,
        TERMINAL_CONTOUR = TAGS.terminal_contour_base + 1,
        CABLE_CONTOUR = TAGS.cable_contour_base + 1,
        MEASUREMENT_LINE = TAGS.measurement_line_base + 1,
        MATERIAL = TAGS.material_base + 1,
        Material = [(Constitutive = String(material.constitutive),)
                    for material in materials],
        MaterialIsConductor = [material.class === :conductor for material in materials],
        MaterialSigma = [material.σ for material in materials],
        MaterialEpsR = [material.εr for material in materials],
        MaterialMuR = [material.μr for material in materials],
        MaterialT0 = [material.T0 for material in materials],
        MaterialAlpha = [material.α for material in materials],
        MaterialTanDelta = [material.tanδ for material in materials],
        Temperature = model.problem.temperature, AirSigma = inv(air.rho),
        AirEpsR = air.eps_r, AirMuR = air.mu_r, Xcenter = model.center)
    open(joinpath(path, "input", "model_data.pro"), "w") do io
        println(io, "// Resolved LineCableModels FEM inputs; solver logic lives in getdp/*.pro")
        define(io, "", data)
    end
    return data
end

"""
$(TYPEDSIGNATURES)

Set up the processes of a computation on the run directory at `path`. Refuse an unavailable
GetDP executable. Create the folders of the run and copy the native files to `input/getdp`.
Then take the Gmsh session, a new one or the caller's, and set its verbosity from
`options`.

# Arguments

- `path`: the run directory of the computation.
- `options`: verbosity controls.

# Returns

- The state of the Gmsh session before the computation, a named tuple with these entries.
  - `owned`: whether the method initialized the session.
  - `current`: the name of the current model.
  - `models`: the names of the models of the session.
  - `terminal`: the option `General.Terminal`.
  - `verbosity`: the option `General.Verbosity`.

# Errors

- Throws for an unavailable executable or an executable path of 256 bytes or more.
"""
function setup_process(path::AbstractString, options::ComputationOptions{GmshBackend})
    GetDP_jll.is_available() || error("GetDP_jll has no GetDP build for $(Sys.MACHINE)")
    executable = GetDP_jll.getdp().exec[1]
    ncodeunits(executable) < 256 ||
        error("GetDP native paths must be shorter than 256 bytes: $executable")
    for name in (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
        "logs", "work")
        mkpath(joinpath(path, name))
    end
    for source in readdir(joinpath(@__DIR__, "getdp"); join = true)
        cp(source, joinpath(path, "input", "getdp", basename(source)))
    end
    owned = !Bool(gmsh.isInitialized())
    owned && gmsh.initialize(String[], false, false)
    session = (; owned, current = gmsh.model.getCurrent(),
        models = Set(gmsh.model.list()),
        terminal = gmsh.option.getNumber("General.Terminal"),
        verbosity = gmsh.option.getNumber("General.Verbosity"))
    gmsh.option.setNumber("General.Terminal", options.gmsh_verbosity > 0 ? 1 : 0)
    gmsh.option.setNumber("General.Verbosity", options.gmsh_verbosity)
    return session
end

"""
$(TYPEDSIGNATURES)

Apply `f` to the run directory of the computation of `model`. Set up its processes with
`setup_process`, which takes the Gmsh session. Write the inputs of every process under
`input/`: the model data with `make_getdp`, then the geometry of the cross-section with
`make_geometry`. Apply `f` in that session and restore the session after.

After `f` returns, write the combined rows of every sample to `results/Z.tsv` and
`results/P.tsv`, and those of the derivatives, where the directory has them, to
`results/dZ.tsv` and `results/dP.tsv`. Then remove the run directory. The option
`keep_run_directory` keeps it, and the run directory stays when `f` throws.

# Arguments

- `f`: function of the path of the run directory.
- `model`: field model with the problem and the materials.
- `options`: mesh, verbosity and run-directory controls.

# Returns

- The value of `f`.
"""
function directory(f, model::FieldModel, options::ComputationOptions{GmshBackend})
    path = directory(model.problem)
    (; owned, current, models, terminal, verbosity) = setup_process(path, options)
    local value
    try
        make_getdp(path, model, options)
        make_geometry(path, model, options)
        value = f(path)
        jobs = readdir(joinpath(path, "results", "jobs"))
        header = "sample_index\tfrequency_hz\tresponse_terminal\tbasis_terminal\treal\timaginary"
        # A directory whose samples solved no derivative has no derivative rows.
        for name in ("Z", "P", "dZ", "dP")
            rows = filter(endswith("-$name.tsv"), jobs)
            isempty(rows) && continue
            open(joinpath(path, "results", name * ".tsv"), "w") do io
                println(io, header)
                for file in rows, line in eachline(joinpath(path, "results", "jobs", file))

                    println(io, line)
                end
                return
            end
        end
    finally
        if owned
            gmsh.finalize()
        else
            for name in setdiff(Set(gmsh.model.list()), models)
                gmsh.model.setCurrent(name)
                gmsh.model.remove()
            end
            isempty(current) || gmsh.model.setCurrent(current)
            gmsh.option.setNumber("General.Terminal", terminal)
            gmsh.option.setNumber("General.Verbosity", verbosity)
        end
    end
    if options.keep_run_directory
        @info "FEM run directory" directory=path
    else
        rm(path; recursive = true)
        isempty(readdir(dirname(path))) && rm(dirname(path))
    end
    return value
end

"""
$(TYPEDSIGNATURES)

Mesh `samples` on the run directory at `path`, with at most `options.workers` Gmsh
processes at once. Leave each mesh under `mesh/` and its log under `logs/`.

A sample has the frequency `f` \\[Hz\\], the longitudinal wavenumber `Γ` \\[1/m\\] and the
equivalent earth `earth` of the frequency. It also has the transverse wavenumbers `κ`
\\[1/m\\] of the air and of the earth, or `()`. The method forms the numbers of a sample
once, as arguments of a command line. The mesh of the sample has them for the process that
solves on it. The native files continue a sample whose command line gives transverse
wavenumbers, and compute those of any other sample from its longitudinal wavenumber.

The label of a sample is its number among the samples that the directory has run. A later
call on the directory continues the count.

# Arguments

- `path`: the run directory of the computation.
- `samples`: the samples to mesh.
- `options`: mesh, verbosity and concurrency controls.

# Returns

- The meshes, one named tuple per sample with these entries.
  - `k`: the label of the sample.
  - `f`: its frequency \\[Hz\\].
  - `stem`: the name of its files, `sample-<k>`.
  - `arguments`: its numbers, as arguments of a command line.

# Errors

- Throws `DomainError` when the earth conductivity of a sample is negative or not finite, or
  when a transverse wavenumber of a sample is not finite. The native files have no perfectly
  matched layer for an earth whose conductivity is negative.
- Throws `DomainError` when the native files refuse the mesh of a sample, whose estimate of
  elements exceeds `options.max_elements`. Gmsh then does not write the mesh.
- Throws `ErrorException` for a failed process. The error gives the frequency, run
  directory, log path, and last twenty log lines.
- Throws `ErrorException` for a mesh in which a surface has no elements.
- Rethrows `InterruptException` after all processes stop.
"""
function run_gmsh(path::AbstractString, samples, options::ComputationOptions{GmshBackend})
    # Each sample of an earlier call on the directory left its mesh, so the count of the
    # meshes labels the next one.
    labels = length(readdir(joinpath(path, "mesh"))) .+ eachindex(samples)
    meshes = map(labels, samples) do k, sample
        earth = last(sample.media)
        σ = inv(earth.rho)
        isfinite(σ) && σ >= 0 || throw(DomainError(σ,
            "earth conductivity must be finite and at least zero at frequency $(sample.f) Hz"))
        all(isfinite, sample.κ) ||
            throw(DomainError(sample.κ, "the transverse wavenumbers must be finite"))
        numbers = Pair{String, Float64}["SampleIndex" => k, "FrequencyHz" => sample.f,
        "GammaRe" => real(sample.Γ), "GammaIm" => imag(sample.Γ), "EarthSigma" => σ,
        "EarthEpsR" => earth.eps_r, "EarthMuR" => earth.mu_r]
        # A sample without transverse wavenumbers has no medium to give.
        for (medium, κ) in enumerate(sample.κ),
            (name, part) in (("KappaRe", real), ("KappaIm", imag))

            push!(numbers, "$(name)_$(medium - 1)" => part(κ))
        end
        arguments = [argument
                     for (name, number) in numbers
                     for argument in ("-setnumber", name, @sprintf("%.17g", number))]
        return (; k, f = Float64(sample.f), stem = @sprintf("sample-%04d", k), arguments)
    end
    commands = map(meshes) do mesh
        (; stem, arguments) = mesh
        folder = joinpath(path, "work", stem)
        mkpath(folder)
        # Gmsh writes the mesh in the folder of the process.
        return Cmd(
            `$(Gmsh.gmsh_jll.gmsh()) ../../input/getdp/model.geo $arguments -2 -o model.msh -v $(options.gmsh_verbosity)`;
            dir = folder)
    end
    logs = [joinpath(path, "logs", mesh.stem * "-gmsh.log") for mesh in meshes]
    messages = ["mesh: sample $(mesh.k), frequency $(mesh.f) Hz, run directory $path"
                for mesh in meshes]
    run(commands, logs, messages, options)
    for (mesh, sample, log, message) in zip(meshes, samples, logs, messages)
        folder = joinpath(path, "work", mesh.stem)
        msh = joinpath(folder, "model.msh")
        isfile(msh) || throw(DomainError(sample.Γ,
            "$message: the native files estimate more than max_elements = " *
            "$(options.max_elements) elements for its mesh, log $log"))
        # Gmsh writes the mesh also where it leaves a surface without elements. As it reads the
        # mesh, it warns of the curves of the measurement lines, which lie inside the surfaces.
        gmsh.option.setNumber("General.Verbosity", min(1, options.gmsh_verbosity))
        gmsh.model.add(mesh.stem)
        gmsh.merge(msh)
        empty = filter(gmsh.model.getEntities(2)) do (dim, surface)
            return isempty(gmsh.model.mesh.getElementTypes(dim, surface))
        end
        gmsh.model.remove()
        gmsh.option.setNumber("General.Verbosity", options.gmsh_verbosity)
        isempty(empty) ||
            throw(ErrorException("$message: Gmsh left a surface without elements, log $log"))
        mv(msh, joinpath(path, "mesh", mesh.stem * ".msh"))
    end
    return meshes
end

"""
$(TYPEDSIGNATURES)

Solve the finite-element problem on `meshes` of the run directory at `path`, with at most
`options.workers` GetDP processes at once. Each process uses one mesh, with the numbers of
its sample, and reuses its factorization for every terminal basis. For a sample with
transverse wavenumbers, the process also solves the derivative of each basis with respect
to ``\\Gamma^2`` at fixed transverse wavenumbers. It uses the factorization of that basis.
Here ``\\Gamma`` is the longitudinal wavenumber \\[1/m\\].

After every process stops, move the job files of each sample to `results/jobs/` and its
logs to `logs/`, and remove its work folder. Set `LBT_DEFAULT_LIBS` to the ILP64 and LP64
OpenBLAS libraries for PETSc and MUMPS.

# Arguments

- `path`: the run directory of the computation.
- `meshes`: the meshes that `run_gmsh` returned.
- `options`: solver, verbosity and concurrency controls.

# Returns

- `nothing`.

# Errors

- Throws `ErrorException` for a failed process, as where MUMPS does not complete the
  factorization of a sample. The error gives the frequency, run directory, log path, last
  twenty log lines, exit code and signal.
- Rethrows `InterruptException` after all processes stop.
"""
function run_getdp(path::AbstractString, meshes, options::ComputationOptions{GmshBackend})
    command = addenv(GetDP_jll.getdp(),
        "LBT_DEFAULT_LIBS" => join(
            (OpenBLAS_jll.libopenblas_path, OpenBLAS32_jll.libopenblas_path), ';'))
    threads = string(options.solver_threads)
    commands = map(meshes) do mesh
        (; stem, arguments) = mesh
        folder = joinpath(path, "work", stem)
        mkpath(joinpath(folder, "results", "jobs"))
        # GetDP reads the mesh from the folder of the process. It resolves every other path
        # from the folder of the native file that reads it, `input/getdp`. It resolves the
        # raw directory from the folder of its own files, which `-name` gives.
        line = ["../../input/getdp/model.pro", "-solve", "LineCableModelsFEMScan",
            "-msh", "../../mesh/$stem.msh", "-name", "../../work/$stem/solver",
            "-v", string(options.getdp_verbosity),
            "-setstring", "RawDirectory", "results", arguments...]
        if options.getdp_verbosity >= 4
            append!(line, ["-cpu", "-log_view", ":petsc.log"])
        end
        return addenv(Cmd(`$command $line`; dir = folder),
            "OPENBLAS_NUM_THREADS" => threads, "OPENBLAS_DEFAULT_NUM_THREADS" => threads,
            "OMP_NUM_THREADS" => threads, "MKL_NUM_THREADS" => threads)
    end
    run(commands, [joinpath(path, "work", mesh.stem, "getdp.log") for mesh in meshes],
        ["solve: sample $(mesh.k), frequency $(mesh.f) Hz, run directory $path"
         for mesh in meshes], options)
    for mesh in meshes
        folder = joinpath(path, "work", mesh.stem)
        for job in readdir(joinpath(folder, "results", "jobs"); join = true)
            mv(job, joinpath(path, "results", "jobs", basename(job)))
        end
        mv(joinpath(folder, "getdp.log"), joinpath(path, "logs", mesh.stem * "-getdp.log"))
        petsc_path = joinpath(folder, "petsc.log")
        if isfile(petsc_path)
            mv(petsc_path, joinpath(path, "logs", mesh.stem * "-petsc.log"))
        end
        rm(folder; recursive = true)
    end
    return
end

"""
$(TYPEDSIGNATURES)

Fill `primitives` with the matrices of the samples of `meshes`, read from the job files
under `results/jobs/` of the run directory at `path`. The caller gives the destinations, and
each key reads the file of its matrix: `Z`, `P`, and the derivatives `∂Z` and `∂P` from the
files `dZ` and `dP`. A row of a file contains the sample, its frequency, the response and
basis terminals, and the real and imaginary parts of the entry.

Report the earth domain ceiling and exact transverse cutoff from the native PML row of each
sample as warnings. Warn also of a layer meshed with fewer intervals than its design asks.
Under the control `MumpsErrorAnalysis`, warn of a solve whose backward error in the log of
the solver exceeds `MumpsBackwardErrorTolerance`.

The derivatives are with respect to ``\\Gamma^2`` at fixed transverse wavenumbers. Here
``\\Gamma`` is the longitudinal wavenumber \\[1/m\\]. Only the run of a sample with
transverse wavenumbers writes their files. The native files evaluate

```math
\\frac{\\partial P_{ij}}{\\partial\\Gamma^2} = P_{ij}', \\qquad
\\frac{\\partial Z_{ij}}{\\partial\\Gamma^2} =
    K_{ij}' + P_{ij} + \\Gamma^2 P_{ij}',
```

where a prime denotes a quantity evaluated with the derivative of the solution of basis ``j``
in ``\\Gamma^2``. ``K_{ij}`` is the longitudinal drive \\[Ω/m\\], with
``Z_{ij} = K_{ij} + \\Gamma^2 P_{ij}``.

# Arguments

- `primitives`: the destinations, a named tuple of arrays indexed by response, basis, and
  sample. `Z` is the series impedance \\[Ω/m\\] and `P` the potential coefficient \\[Ω·m\\].
  `∂Z` \\[Ω·m\\] and `∂P` \\[Ω·m³\\] are their derivatives.
- `path`: the run directory of the computation.
- `model`: field model with the terminals.
- `meshes`: the meshes that `run_gmsh` returned, which `run_getdp` solved.
- `options`: the native solver controls.

# Returns

- `primitives`, with computed entries.

# Errors

- Throws `SystemError` for an absent file and `ArgumentError` for a value that is not a
  number.
- Throws `DomainError` for a nonfinite value of a matrix. The run did not solve the
  finite-element problem at its wavenumbers.
- Throws `ErrorException` for a table that has not one row per terminal.
"""
function post_process!(primitives, path::AbstractString, model::FieldModel, meshes,
        options::ComputationOptions{GmshBackend})
    n = length(model.problem.system.terminals)
    controls = options.overrides
    jobs = joinpath(path, "results", "jobs")
    for (i, mesh) in enumerate(meshes)
        frequency = mesh.f
        for basis in 1:n, (key, primitive) in pairs(primitives)

            name = replace(String(key), "∂" => "d")
            file = joinpath(jobs, @sprintf("getdp-s%04d-b%04d-%s.tsv", mesh.k, basis, name))
            rows = 0
            for line in eachline(file)
                _, _, response, _, x, y = parse.(Float64, split(line, '\t'))
                value = complex(x, y)
                isfinite(value) || throw(DomainError(value,
                    "$file: the run did not solve the finite-element problem"))
                primitive[Int(response), basis, i] = value
                rows += 1
            end
            rows == n || error("$file: $rows rows for $n terminals")
        end
        file = joinpath(jobs, @sprintf("pml-s%04d.tsv", mesh.k))
        entries = parse.(Float64, split(readline(file), '\t'))
        if !iszero(entries[8])
            @warn "earth too resistive for FEM domain sizing; results not qualified" frequency_hz=frequency
        end
        if !iszero(entries[3]) || !iszero(entries[4])
            @warn "exact transverse cutoff; the transverse problem is singular" frequency_hz=frequency
        end
        asked, meshed = entries[9:11], entries[5:7]
        if any(asked .> meshed)
            @warn "PML layer meshed with fewer intervals than its design asks; result retained" frequency_hz=frequency (
                layer => (asked = asked[direction], meshed = meshed[direction])
            for (direction, layer) in enumerate((:side, :top, :bottom))
            if asked[direction] > meshed[direction])...
        end
        if !iszero(controls.MumpsErrorAnalysis)
            log_path = joinpath(path, "logs", mesh.stem * "-getdp.log")
            text = read(log_path, String)
            blocks = eachmatch(r"(?ms)^KSP Object:.*?(?=^KSP Object:|\z)", text)
            # A basis has one solve for each pair of destinations: its own matrices, then
            # their derivatives.
            for (index, block) in enumerate(blocks)
                basis = cld(index, length(primitives) ÷ 2)
                pattern = r"RINFOG\(7\),\s*RINFOG\(8\)\s*\(backward error est\):\s*([^,\s]+),\s*(\S+)"
                found = match(pattern, block.match)
                if found === nothing
                    @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=frequency basis log=log_path
                    continue
                end
                omega1 = tryparse(Float64, found[1])
                omega2 = tryparse(Float64, found[2])
                if omega1 === nothing || omega2 === nothing
                    @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=frequency basis log=log_path
                    continue
                end
                backward_error = omega1 + omega2
                if !isfinite(backward_error) ||
                   backward_error > controls.MumpsBackwardErrorTolerance
                    @warn "MUMPS backward error above MumpsBackwardErrorTolerance; result retained" frequency_hz=frequency basis backward_error tolerance=controls.MumpsBackwardErrorTolerance log=log_path
                end
            end
        end
    end
    return primitives
end
