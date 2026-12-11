"""
$(TYPEDSIGNATURES)

Write the native model data of `model` to `input/model_data.pro` of the run directory at
`path`, with the mesh and solver controls in `options`. Write also the vacuum permittivity
and permeability of the package.
Write ``FEMCircleSegments=segments(τ)``, where ``τ=ConductorGeometryTolerance``.
Use 17 significant digits for numbers and braces for numerical lists. Each region's mesh
parameters come from `section`, and passive annuli from `model.layer`. Each conductor
region gives its terminal. The data have no frequency, and one file serves every frequency
of the model.

A material group gives the name of its constitutive law as `MaterialConstitutive_<index>`.
It gives the properties of its material as lists by group, and the writer writes them as
the model stores them. The native file of the law, under `getdp/constitutive`, evaluates the
admittivity ``\\hat{y}`` \\[S/m\\] of the group from them, the temperature of the problem and
the frequency.

The data of the air are its conductivity \\[S/m\\], its relative permittivity and its
relative permeability \\[dimensionless\\]. They come from the first layer of the earth model.
Coordinates and lengths are in \\[m\\].

Each terminal gives the points of its measurement line, `model.receivers`, as
`FEMReceiverX_<t>` and `FEMReceiverY_<t>`.

The data are the same for every sample of a run. Each process gets the frequency, the
wavenumbers and the equivalent earth of its sample on its command line. Return `path`.
"""
function make_getdp(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    system = model.problem.system
    controls = options.overrides
    open(joinpath(path, "input", "model_data.pro"), "w") do io
        println(io, "// Resolved LineCableModels FEM inputs; solver logic lives in getdp/*.pro")
        for (name, number) in (("NumTerminals", length(model.label)),
            ("NumCables", length(system.designs)),
            ("NumMaterialRegions", length(model.materials)),
            ("CADGeometryTolerance", 1e-8))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        # The divisions of each region give ConductorThicknessElements to the native files.
        for (name, number) in pairs(Base.structdiff(controls,
            NamedTuple{(:ConductorThicknessElements,)}))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        for (name, number) in (("DomainSizeFactor", options.domain_size_factor),
            ("MeshSizeFactor", options.mesh_size_factor),
            ("PmlReflection", options.pml_reflection),
            ("MaxElements", options.max_elements),
            ("FEMCircleSegments", segments(controls.ConductorGeometryTolerance)),
            ("Eps0", ε₀), ("Mu0", μ₀))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        radii = [support(design.outer) for design in system.designs]
        for (name, entries) in (("CableX", [at.x for at in system.placements]),
            ("CableY", [at.y for at in system.placements]), ("CableRadius", radii))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        for (t, vertices) in enumerate(model.receivers)
            for (name, coordinate) in (("FEMReceiverX", 1), ("FEMReceiverY", 2))
                numbers = [@sprintf("%.17g", point[coordinate]) for point in vertices]
                println(io, name, "~{", t - 1, "}() = {", join(numbers, ", "), "};")
            end
        end
        println(io, "NumPhysicalRegions = ", @sprintf("%.17g", length(system.regions)), ";")
        for i in eachindex(system.regions)
            s = section(model, i, controls)
            println(io, "RegionAnnularPassive~{", i - 1, "} = ", Int(model.layer[i]), ";")
            for (name, number) in (("RegionTarget", s.target), ("RegionWidth", s.width),
                ("RegionDivisions", s.divisions), ("RegionFraction", s.fraction))
                println(
                    io, name, "~{", i - 1, "} = ", @sprintf("%.17g", Float64(number)), ";")
            end
        end
        offset = 0
        for (k, design) in enumerate(system.designs)
            offset += length(design.regions)
            println(io, "CableSizingRegions~{", k - 1, "}() = {", offset - 1, "};")
        end
        for (t, terminal) in enumerate(system.terminals), i in terminal.regions

            model.materials[model.material[i]].conductor || continue
            println(io, "FEMConductorTerminal~{", i - 1, "} = ", t - 1, ";")
        end
        for (name, tag) in (("AIR_EM", TAGS.air), ("EARTH_EM", TAGS.earth),
            ("AIR_PML", TAGS.air_pml), ("EARTH_PML", TAGS.earth_pml),
            ("PASSIVE_CABLE", TAGS.passive), ("METAL", TAGS.conductors),
            ("CHARGE_EARTH", TAGS.charge_earth),
            ("DIRECT_EARTH", TAGS.direct_earth), ("CHARGE_BOUNDARY", TAGS.charge_boundary),
            ("DOMAIN_PML", TAGS.pml), ("OUTBND_EM", TAGS.outer_boundary),
            ("OUTBND_ELE_AIR", TAGS.outer_air_boundary),
            ("OUTBND_ELE_REF", TAGS.outer_earth_boundary),
            ("INTERFACE_AIR_SOIL", TAGS.interface),
            ("INNER_PML_BND", TAGS.pml_inner_boundary),
            ("TERMINAL", TAGS.terminal_base + 1),
            ("TERMINAL_CONTOUR", TAGS.terminal_contour_base + 1),
            ("MEASUREMENT_LINE", TAGS.measurement_line_base + 1),
            ("CONTACT", TAGS.contact_base + 1))
            println(io, name, " = ", @sprintf("%.17g", tag), ";")
        end
        for (name, key) in (("MaterialRegionTags", :tag),
            ("MaterialIsConductor", :conductor), ("MaterialSigma", :σ),
            ("MaterialEpsR", :εr), ("MaterialMuR", :μr), ("MaterialT0", :T0),
            ("MaterialAlpha", :α), ("MaterialTanDelta", :tanδ))
            numbers = [@sprintf("%.17g", Float64(material[key]))
                       for material in model.materials]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        for (i, material) in enumerate(model.materials)
            println(io, "MaterialConstitutive_", i, " = \"", material.constitutive, "\";")
        end
        println(io, "Temperature = ",
            @sprintf("%.17g", Float64(model.problem.temperature)), ";")
        air = first(model.problem.earth.layers)
        for (name, number) in (("AirSigma", inv(air.rho)), ("AirEpsR", air.eps_r),
            ("AirMuR", air.mu_r), ("Xcenter", model.center))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        return
    end
    return path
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
`make_mesh`. Apply `f` in that session and restore the session after.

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
        make_mesh(path, model, options)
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

Mesh `samples` of `model` on the run directory at `path`, with at most `options.workers`
Gmsh processes at once. Check each mesh in the Gmsh session of the caller. Leave each mesh under `mesh/` and its log under `logs/`.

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
- `model`: field model with the problem and the materials.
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
- Throws `ErrorException` for a failed process or mesh check. The error gives the frequency,
  run directory, log path, and last twenty log lines.
- Rethrows `InterruptException` after all processes stop.
"""
function run_gmsh(path::AbstractString, model::FieldModel, samples,
        options::ComputationOptions{GmshBackend})
    # Each sample of an earlier call on the directory left its mesh, so the count of the
    # meshes labels the next one.
    labels = length(readdir(joinpath(path, "mesh"))) .+ eachindex(samples)
    meshes = map(labels, samples) do k, sample
        σ = inv(sample.earth.rho)
        isfinite(σ) && σ >= 0 || throw(DomainError(σ,
            "earth conductivity must be finite and at least zero at frequency $(sample.f) Hz"))
        all(isfinite, sample.κ) ||
            throw(DomainError(sample.κ, "the transverse wavenumbers must be finite"))
        numbers = Pair{String, Float64}["SampleIndex" => k, "FrequencyHz" => sample.f,
        "GammaRe" => real(sample.Γ), "GammaIm" => imag(sample.Γ), "EarthSigma" => σ,
        "EarthEpsR" => sample.earth.eps_r, "EarthMuR" => sample.earth.mu_r]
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
        try
            validate(msh, model)
        catch exception
            exception isa InterruptException && rethrow()
            tail = join(last(readlines(log), 20), '\n')
            error("$message, log $log\n" * sprint(showerror, exception) * "\n$tail")
        end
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
files `dZ` and `dP`. Check each basis completion row and every response row for indices,
finite values, and the frequency of the sample within `16eps(T)` relative tolerance.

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
- `model`: field model with the terminal labels.
- `meshes`: the meshes that `run_gmsh` returned, which `run_getdp` solved.
- `options`: the native solver controls.

# Returns

- `primitives`, with computed entries.

# Errors

- Throws `ErrorException` for an absent file or malformed row.
- Throws `ErrorException` for inconsistent indices or frequency, or duplicate responses.
- Throws `DomainError` for a nonfinite value of a matrix. The run did not solve the
  finite-element problem at its wavenumbers.

The error identifies the file and the failed check.
"""
function post_process!(primitives, path::AbstractString, model::FieldModel{T}, meshes,
        options::ComputationOptions{GmshBackend}) where {T}
    n = length(model.label)
    controls = options.overrides
    for (i, mesh) in enumerate(meshes)
        k = mesh.k
        frequency = mesh.f
        for basis in 1:n
            stem = @sprintf("getdp-s%04d-b%04d", k, basis)
            file = joinpath(path, "results", "jobs", stem * ".done")
            isfile(file) || error("$file: completion file is missing")
            lines = readlines(file)
            length(lines) == 1 || error("$file: expected one completion row")
            parts = split(only(lines), '\t'; keepempty = true)
            length(parts) == 4 || error("$file: completion row must have four columns")
            entries = Float64[]
            for part in parts
                number = tryparse(Float64, part)
                number === nothing && error("$file: malformed completion value: $part")
                isfinite(number) || error("$file: nonfinite completion value: $part")
                push!(entries, number)
            end
            entries[1] == k || error("$file: completion frequency index does not match $k")
            isapprox(T(entries[2]), frequency; rtol = 16eps(T), atol = zero(T)) ||
                error("$file: completion frequency does not match $frequency Hz")
            entries[3] == basis || error("$file: completion basis does not match $basis")
            entries[4] == n || error("$file: completion terminal count does not match $n")
            for (key, target) in pairs(primitives)
                name = replace(String(key), "∂" => "d")
                file = joinpath(path, "results", "jobs", stem * "-$name.tsv")
                isfile(file) || error("$file: matrix file is missing")
                lines = readlines(file)
                length(lines) == n || error("$file: expected $n response rows")
                seen = falses(n)
                for (index, line) in enumerate(lines)
                    parts = split(line, '\t'; keepempty = true)
                    length(parts) == 6 || error("$file: row $index must have six columns")
                    entries = Float64[]
                    for part in parts
                        number = tryparse(Float64, part)
                        number === nothing && error("$file: malformed value in row $index")
                        isfinite(number) || throw(DomainError(number,
                            "$file: nonfinite value in row $index"))
                        push!(entries, number)
                    end
                    entries[1] == k ||
                        error("$file: frequency index in row $index must be $k")
                    isapprox(T(entries[2]), frequency; rtol = 16eps(T), atol = zero(T)) ||
                        error("$file: frequency in row $index does not match $frequency Hz")
                    entries[3] in 1:n ||
                        error("$file: response in row $index is out of range")
                    response = Int(entries[3])
                    seen[response] &&
                        error("$file: duplicate response $response in row $index")
                    entries[4] == basis ||
                        error("$file: basis in row $index must be $basis")
                    real_part = T(entries[5])
                    imaginary_part = T(entries[6])
                    isfinite(real_part) && isfinite(imaginary_part) ||
                        error("$file: converted value in row $index is nonfinite")
                    target[response, basis, i] = complex(real_part, imaginary_part)
                    seen[response] = true
                end
                all(seen) || error("$file: one or more response terminals are missing")
            end
        end
        file = joinpath(path, "results", "jobs", @sprintf("pml-s%04d.tsv", k))
        isfile(file) || error("$file: PML file is missing")
        lines = readlines(file)
        length(lines) == 1 || error("$file: expected one PML row")
        parts = split(only(lines), '\t'; keepempty = true)
        length(parts) == 11 || error("$file: PML row must have 11 columns")
        entries = Float64[]
        for part in parts
            number = tryparse(Float64, part)
            number === nothing && error("$file: malformed PML value: $part")
            isfinite(number) || error("$file: nonfinite PML value: $part")
            push!(entries, number)
        end
        entries[1] == k || error("$file: PML frequency index does not match $k")
        isapprox(T(entries[2]), frequency; rtol = 16eps(T), atol = zero(T)) ||
            error("$file: PML frequency does not match $frequency Hz")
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
                target = controls.MumpsBackwardErrorTolerance
                if !isfinite(backward_error) || backward_error > target
                    @warn "MUMPS backward-error target not met; result retained" frequency_hz=frequency basis backward_error target log=log_path
                end
            end
        end
    end
    return primitives
end
