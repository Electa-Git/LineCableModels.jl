"""
$(TYPEDSIGNATURES)

Write the native model data of `model` to `path`, with the mesh and solver controls in
`options`.
Write ``FEMCircleSegments=segments(τ)``, where ``τ=ConductorGeometryTolerance``.
Use 17 significant digits for numbers and braces for numerical lists. Each region's mesh
parameters come from `section`, and passive annuli from `model.layer`. The data have no
frequency, and one file serves every frequency of the model.

A material group gives the name of its constitutive law as `MaterialConstitutive_<index>`.
It gives the properties of its material as lists by group, and the writer writes them as
the model stores them. The native file of the law, under `getdp/constitutive`, evaluates the
admittivity ``\\hat{y}`` \\[S/m\\] of the group from them, the temperature of the problem and
the frequency.

The data of the air are its conductivity \\[S/m\\], its relative permittivity and its
relative permeability \\[dimensionless\\]. They come from the first layer of the earth model.
Coordinates and lengths are in \\[m\\].

The data are the same for every sample of a run. Each process gets the frequency, the
wavenumbers and the equivalent earth of its sample on its command line. Return `path`.
"""
function Base.write(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    system = model.problem.system
    controls = options.overrides
    open(path, "w") do io
        println(io, "// Resolved LineCableModels FEM inputs; solver logic lives in getdp/*.pro")
        for (name, number) in (("NumTerminals", length(model.label)),
            ("NumCables", length(system.designs)),
            ("NumMaterialRegions", length(model.materials)),
            ("CADGeometryTolerance", 1e-8))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        for (name, number) in pairs(controls)
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        for (name, number) in (("DomainSizeFactor", options.domain_size_factor),
            ("MeshSizeFactor", options.mesh_size_factor),
            ("PmlReflection", options.pml_reflection),
            ("FEMMumpsForwardErrorBudget", 0.01),
            ("FEMCircleSegments", segments(controls.ConductorGeometryTolerance)))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        radii = [support(design.outer) for design in system.designs]
        for (name, entries) in (("CableX", [at.x for at in system.placements]),
            ("CableY", [at.y for at in system.placements]), ("CableRadius", radii))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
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
        sampling_tag = ("VOLTAGE_SAMPLING_NODES", TAGS.sampling_nodes)
        for (name, tag) in (("AIR_EM", TAGS.air), ("EARTH_EM", TAGS.earth),
            ("AIR_PML", TAGS.air_pml), ("EARTH_PML", TAGS.earth_pml),
            ("DOMAIN_PML", TAGS.pml), ("OUTBND_EM", TAGS.outer_boundary),
            ("OUTBND_ELE_AIR", TAGS.outer_air_boundary),
            ("OUTBND_ELE_REF", TAGS.outer_earth_boundary),
            ("INTERFACE_AIR_SOIL", TAGS.interface),
            ("INNER_PML_BND", TAGS.pml_inner_boundary),
            ("TERMINAL", TAGS.terminal_base + 1),
            ("TERMINAL_CONTOUR", TAGS.terminal_contour_base + 1),
            sampling_tag,
            ("MEASUREMENT_LINE", TAGS.measurement_line_base + 1))
            println(io, name, " = ", @sprintf("%.17g", tag), ";")
        end
        receivers = [Int(model.air[terminal.cable]) for terminal in system.terminals]
        println(io, "ReceiverInAir() = {", join(receivers, ", "), "};")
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

Apply `f` to the run directory of the computation of `model`. Create the directory and write
the inputs of every process under `input/`. They are the native files and the model data,
with the requested bases and the entry of Gmsh. Build the geometry of the cross-section in a Gmsh session and
write its physical groups there too. The method initializes the session or borrows the
caller's. It applies `f` in that session and restores it after.

After `f` returns, write the combined rows of every sample to `results/Z.tsv` and
`results/P.tsv`, and those of the derivatives, where the samples have them, to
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
    for name in (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
        "logs", "work")
        mkpath(joinpath(path, name))
    end
    for source in readdir(joinpath(@__DIR__, "getdp"); join = true)
        cp(source, joinpath(path, "input", "getdp", basename(source)))
    end
    write(joinpath(path, "input", "model_data.pro"), model, options)
    write(joinpath(path, "input", "bases.pro"),
        "RequestedBases() = {" * join(eachindex(model.label), ", ") * "};\n")
    # Gmsh stops at the first Error of the native files, as GetDP does.
    write(joinpath(path, "input", "model.geo"),
        "General.AbortOnError = 4;\n" *
        "Include \"model_data.pro\";\n" *
        "Include \"getdp/parameters.pro\";\n" *
        "Include \"physical.geo\";\n" *
        "Include \"getdp/geometry.geo\";\n" *
        "Include \"getdp/mesh.geo\";\n")
    owned = !Bool(gmsh.isInitialized())
    owned && gmsh.initialize(String[], false, false)
    current = gmsh.model.getCurrent()
    models = Set(gmsh.model.list())
    terminal = gmsh.option.getNumber("General.Terminal")
    verbosity = gmsh.option.getNumber("General.Verbosity")
    local value
    try
        gmsh.option.setNumber("General.Terminal", options.gmsh_verbosity > 0 ? 1 : 0)
        gmsh.option.setNumber("General.Verbosity", options.gmsh_verbosity)
        geometry = build(Geometry, model, options)
        write(joinpath(path, "input", "physical.geo"), geometry)
        value = f(path)
        jobs = readdir(joinpath(path, "results", "jobs"))
        header = "sample_index\tfrequency_hz\tresponse_terminal\tbasis_terminal\treal\timaginary"
        # A computation whose samples have no transverse wavenumbers has no derivative rows.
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

Run the finite-element computation of `model` at `samples` on the run directory at `path`,
which [`directory`](@ref) prepares, in its Gmsh session. Mesh the samples with at most
`options.workers` Gmsh processes at once. Check each mesh and add its voltage sampling nodes
in the session. Then solve the samples with at most `options.workers` GetDP processes at
once. Each GetDP process uses one mesh and reuses its factorization for every terminal basis.

A sample has the frequency `f` \\[Hz\\], the longitudinal wavenumber `Γ` \\[1/m\\] and the
equivalent earth `earth` of the frequency. It also has the transverse wavenumbers `κ`
\\[1/m\\] of the air and of the earth, or `()`. The method forms the numbers of a sample
once, and both of its processes get them on their command lines. The native files continue
a sample whose command line gives transverse wavenumbers, and compute those of any other
sample from its longitudinal wavenumber.

The label of a sample is its number among the samples that the directory has run. A later
run on the directory continues the count.

Read the outputs after every process stops, keep each log under `logs/`, and remove each work
directory. Set `LBT_DEFAULT_LIBS` to the ILP64 and LP64 OpenBLAS libraries for PETSc and
MUMPS.

For samples with transverse wavenumbers, each process also solves the derivative of each basis
with respect to ``\\Gamma^2`` at fixed transverse wavenumbers. It uses the factorization of
that basis. Here ``\\Gamma`` is the longitudinal wavenumber \\[1/m\\].

# Arguments

- `path`: the run directory of the computation.
- `model`: field model with the problem and the materials.
- `samples`: the samples of the run, all with transverse wavenumbers or all without.
- `options`: mesh, solver and concurrency controls.

# Returns

- `Z`: series impedance in \\[Ω/m\\], indexed by response, basis, and sample.
- `P`: potential coefficient \\[Ω·m\\], with the same indices as `Z`.
- `∂Z`: derivative ``\\partial Z/\\partial\\Gamma^2`` \\[Ω·m\\], with the same indices as
  `Z`. Only samples with transverse wavenumbers return it.
- `∂P`: derivative ``\\partial P/\\partial\\Gamma^2`` \\[Ω·m³\\], with the same indices as
  `Z`. Only samples with transverse wavenumbers return it.

# Errors

- Throws for an unavailable executable or an executable path of 256 bytes or more.
- Throws `DomainError` when the earth conductivity or a transverse wavenumber of a sample is not
  finite.
- Throws `ErrorException` for a failed process or output check.
- Rethrows `InterruptException` after all processes stop.

The error gives the frequency, run directory, log path, and last twenty log lines.
Process failures also give the exit code and signal.
"""
function Base.run(path::AbstractString, model::FieldModel{T}, samples,
        options::ComputationOptions{GmshBackend}) where {T}
    GetDP_jll.is_available() || error("GetDP_jll has no GetDP build for $(Sys.MACHINE)")
    command = addenv(GetDP_jll.getdp(),
        "LBT_DEFAULT_LIBS" => join(
            (OpenBLAS_jll.libopenblas_path, OpenBLAS32_jll.libopenblas_path), ';'))
    executable = command.exec[1]
    ncodeunits(executable) < 256 ||
        error("GetDP native paths must be shorter than 256 bytes: $executable")
    # Each sample of an earlier run on the directory left its mesh, so the count of the meshes
    # labels the next one.
    labels = length(readdir(joinpath(path, "mesh"))) .+ eachindex(samples)
    stems = [@sprintf("sample-%04d", k) for k in labels]
    n = length(model.label)
    Z = Array{Complex{T}, 3}(undef, n, n, length(samples))
    P = Array{Complex{T}, 3}(undef, n, n, length(samples))
    primitives = isempty(first(samples).κ) ? (Z = Z, P = P) :
                 (Z = Z, P = P, ∂Z = similar(Z), ∂P = similar(P))
    meshers = Vector{Cmd}(undef, length(samples))
    solvers = Vector{Cmd}(undef, length(samples))
    messages = Vector{String}(undef, length(samples))
    for (i, (k, sample)) in enumerate(zip(labels, samples))
        σ = inv(sample.earth.rho)
        isfinite(σ) || throw(DomainError(σ,
            "earth conductivity must be finite at frequency $(sample.f) Hz"))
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
        stem = stems[i]
        folder = joinpath(path, "work", stem)
        mkpath(joinpath(folder, "results", "jobs"))
        # Gmsh writes the mesh in the folder of the process. A native file resolves the path of
        # the metadata from its own folder, `input/getdp`.
        meshers[i] = Cmd(
            `$(Gmsh.gmsh_jll.gmsh()) ../../input/model.geo $arguments -setstring MeshMetadataPath ../../work/$stem/mesh-metadata.txt -2 -o model.msh -v $(options.gmsh_verbosity)`;
            dir = folder)
        # GetDP reads the mesh from the folder of the process. It resolves every other path
        # from the folder of the native file that reads it, `input/getdp`. It resolves the
        # raw directory from the folder of its own files, which `-name` gives.
        line = ["../../input/getdp/model.pro", "-solve", "LineCableModelsFEMScan",
            "-msh", "../../mesh/$stem.msh", "-name", "../../work/$stem/solver",
            "-v", string(options.getdp_verbosity),
            "-setstring", "ModelDataPath", "../model_data.pro",
            "-setstring", "RawDirectory", "results",
            "-setstring", "BasisListPath", "../bases.pro", arguments...]
        if options.getdp_verbosity >= 4
            append!(line, [
                "-cpu", "-ksp_view", "::ascii_info_detail", "-log_view", ":petsc.log"])
        end
        threads = string(options.solver_threads)
        solvers[i] = addenv(Cmd(`$command $line`; dir = folder),
            "OPENBLAS_NUM_THREADS" => threads, "OPENBLAS_DEFAULT_NUM_THREADS" => threads,
            "OMP_NUM_THREADS" => threads, "MKL_NUM_THREADS" => threads)
        messages[i] = "sample $k, frequency $(sample.f) Hz, run directory $path"
    end
    logs = [joinpath(path, "logs", stem * "-gmsh.log") for stem in stems]
    run(meshers, logs, "mesh: " .* messages, options)
    # The check of each mesh and its voltage sampling nodes, in the Gmsh session of the caller.
    for (i, stem) in enumerate(stems)
        folder = joinpath(path, "work", stem)
        msh = joinpath(folder, "model.msh")
        try
            validate(msh, model)
            voltage_nodes!(msh, model)
        catch exception
            exception isa InterruptException && rethrow()
            tail = join(last(readlines(logs[i]), 20), '\n')
            error("mesh: $(messages[i]), log $(logs[i])\n" *
                  sprint(showerror, exception) * "\n$tail")
        end
        mv(msh, joinpath(path, "mesh", stem * ".msh"))
        mv(joinpath(folder, "mesh-metadata.txt"),
            joinpath(path, "logs", stem * "-mesh-metadata.txt"))
    end
    run(solvers, [joinpath(path, "work", stem, "getdp.log") for stem in stems],
        "solve: " .* messages, options)
    for (i, (k, stem)) in enumerate(zip(labels, stems))
        folder = joinpath(path, "work", stem)
        controls = options.overrides
        for job in readdir(joinpath(folder, "results", "jobs"); join = true)
            mv(job, joinpath(path, "results", "jobs", basename(job)))
        end
        log_path = joinpath(path, "logs", stem * "-getdp.log")
        mv(joinpath(folder, "getdp.log"), log_path)
        petsc_path = joinpath(folder, "petsc.log")
        if isfile(petsc_path)
            mv(petsc_path, joinpath(path, "logs", stem * "-petsc.log"))
        end
        rm(folder; recursive = true)
        for (target, matrix) in zip(primitives, read(path, model, k, samples[i]))
            target[:, :, i] = matrix
        end
        if !iszero(controls.MumpsErrorAnalysis)
            text = read(log_path, String)
            blocks = eachmatch(r"(?ms)^KSP Object:.*?(?=^KSP Object:|\z)", text)
            # A basis has one solve for each pair of matrices: its own, then its derivative's.
            for (index, block) in enumerate(blocks)
                basis = cld(index, length(primitives) ÷ 2)
                pattern = r"RINFOG\(7\),\s*RINFOG\(8\)\s*\(backward error est\):\s*([^,\s]+),\s*(\S+)"
                found = match(pattern, block.match)
                if found === nothing
                    @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=samples[i].f basis log=log_path
                    continue
                end
                omega1 = tryparse(Float64, found[1])
                omega2 = tryparse(Float64, found[2])
                if omega1 === nothing || omega2 === nothing
                    @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=samples[i].f basis log=log_path
                    continue
                end
                backward_error = omega1 + omega2
                target = controls.MumpsBackwardErrorTolerance
                if !isfinite(backward_error) || backward_error > target
                    @warn "MUMPS backward-error target not met; result retained" frequency_hz=samples[i].f basis backward_error target log=log_path
                end
            end
        end
    end
    return primitives
end

"""
$(TYPEDSIGNATURES)

Read the primitive matrices of the sample labelled `k` from the job files under
`results/jobs/`. Check each basis completion row and every response row for indices, finite
values, and the frequency of the sample within `16eps(T)` relative tolerance. Report the earth domain ceiling and exact
transverse cutoff from the native PML row as warnings. Warn also of a layer meshed with
fewer intervals than its design asks.

For a sample with transverse wavenumbers, read also the derivatives of the two matrices with
respect to ``\\Gamma^2`` at fixed transverse wavenumbers, with the same checks. Here
``\\Gamma`` is the longitudinal wavenumber \\[1/m\\]. The native files evaluate

```math
\\frac{\\partial P_{ij}}{\\partial\\Gamma^2} = P_{ij}', \\qquad
\\frac{\\partial Z_{ij}}{\\partial\\Gamma^2} =
    K_{ij}' - \\frac{V_i}{I_j} + P_{ij} + \\Gamma^2 P_{ij}',
```

where ``I_j`` is the current of basis ``j`` \\[A\\] and ``V_i`` is the floating potential of
terminal ``i`` divided by ``\\Gamma`` \\[V·m\\]. A prime denotes a quantity evaluated with
the derivative of the solution of basis ``j`` in ``\\Gamma^2``. ``K_{ij}`` is the
longitudinal drive \\[Ω/m\\], with ``Z_{ij} = K_{ij} + \\Gamma^2 P_{ij}``.

# Arguments

- `directory`: run directory with the native output files.
- `model`: field model with the terminal labels.
- `k`: label of the sample in the run directory.
- `sample`: the sample, with its frequency `f` \\[Hz\\] and its transverse wavenumbers `κ` or
  `()`.

# Returns

- `Z`: series impedance in \\[Ω/m\\], indexed by response and basis terminal.
- `P`: potential coefficient \\[Ω·m\\], with the same indices as `Z`.
- `∂Z`: derivative ``\\partial Z/\\partial\\Gamma^2`` \\[Ω·m\\], with the same indices as
  `Z`. Only a sample with transverse wavenumbers returns it.
- `∂P`: derivative ``\\partial P/\\partial\\Gamma^2`` \\[Ω·m³\\], with the same indices as
  `Z`. Only a sample with transverse wavenumbers returns it.

# Errors

- Throws `ErrorException` for an absent file or malformed row.
- Throws `ErrorException` for inconsistent indices or frequency, or duplicate responses.
- Throws `DomainError` for a nonfinite value of a matrix. The run did not solve the
  finite-element problem at its wavenumbers.

The error identifies the file and the failed check.
"""
function Base.read(directory::AbstractString, model::FieldModel{T}, k::Integer,
        sample) where {T}
    n = length(model.label)
    frequency = sample.f
    Z = Matrix{Complex{T}}(undef, n, n)
    P = Matrix{Complex{T}}(undef, n, n)
    primitives = isempty(sample.κ) ? (Z = Z, P = P) :
                 (Z = Z, P = P, ∂Z = similar(Z), ∂P = similar(P))
    for basis in 1:n
        stem = @sprintf("getdp-s%04d-b%04d", k, basis)
        path = joinpath(directory, "results", "jobs", stem * ".done")
        isfile(path) || error("$path: completion file is missing")
        lines = readlines(path)
        length(lines) == 1 || error("$path: expected one completion row")
        parts = split(only(lines), '\t'; keepempty = true)
        length(parts) == 5 || error("$path: completion row must have five columns")
        entries = Float64[]
        for part in parts
            number = tryparse(Float64, part)
            number === nothing && error("$path: malformed completion value: $part")
            isfinite(number) || error("$path: nonfinite completion value: $part")
            push!(entries, number)
        end
        entries[1] == 4 || error("$path: completion version must be 4")
        entries[2] == k || error("$path: completion frequency index does not match $k")
        isapprox(T(entries[3]), frequency; rtol = 16eps(T), atol = zero(T)) ||
            error("$path: completion frequency does not match $frequency Hz")
        entries[4] == basis || error("$path: completion basis does not match $basis")
        entries[5] == n || error("$path: completion terminal count does not match $n")
        # A sample without transverse wavenumbers has no derivative to read.
        for (name, target) in zip(("Z", "P", "dZ", "dP"), primitives)
            path = joinpath(directory, "results", "jobs", stem * "-$name.tsv")
            isfile(path) || error("$path: matrix file is missing")
            lines = readlines(path)
            length(lines) == n || error("$path: expected $n response rows")
            seen = falses(n)
            for (index, line) in enumerate(lines)
                parts = split(line, '\t'; keepempty = true)
                length(parts) == 6 || error("$path: row $index must have six columns")
                entries = Float64[]
                for part in parts
                    number = tryparse(Float64, part)
                    number === nothing && error("$path: malformed value in row $index")
                    isfinite(number) || throw(DomainError(number,
                        "$path: nonfinite value in row $index"))
                    push!(entries, number)
                end
                entries[1] == k || error("$path: frequency index in row $index must be $k")
                isapprox(T(entries[2]), frequency; rtol = 16eps(T), atol = zero(T)) ||
                    error("$path: frequency in row $index does not match $frequency Hz")
                entries[3] in 1:n || error("$path: response in row $index is out of range")
                response = Int(entries[3])
                seen[response] && error("$path: duplicate response $response in row $index")
                entries[4] == basis || error("$path: basis in row $index must be $basis")
                real_part = T(entries[5])
                imaginary_part = T(entries[6])
                isfinite(real_part) && isfinite(imaginary_part) ||
                    error("$path: converted value in row $index is nonfinite")
                target[response, basis] = complex(real_part, imaginary_part)
                seen[response] = true
            end
            all(seen) || error("$path: one or more response terminals are missing")
        end
    end
    path = joinpath(directory, "results", "jobs", @sprintf("pml-s%04d.tsv", k))
    isfile(path) || error("$path: PML file is missing")
    lines = readlines(path)
    length(lines) == 1 || error("$path: expected one PML row")
    parts = split(only(lines), '\t'; keepempty = true)
    length(parts) == 28 || error("$path: PML row must have 28 columns")
    entries = Float64[]
    for part in parts
        number = tryparse(Float64, part)
        number === nothing && error("$path: malformed PML value: $part")
        isfinite(number) || error("$path: nonfinite PML value: $part")
        push!(entries, number)
    end
    entries[1] == k || error("$path: PML frequency index does not match $k")
    isapprox(T(entries[2]), frequency; rtol = 16eps(T), atol = zero(T)) ||
        error("$path: PML frequency does not match $frequency Hz")
    if !iszero(entries[19])
        @warn "earth too resistive for FEM domain sizing; results not qualified" frequency_hz=frequency
    end
    if !iszero(entries[6]) || !iszero(entries[7])
        @warn "exact transverse cutoff; the transverse problem is singular" frequency_hz=frequency
    end
    asked, meshed = entries[26:28], entries[13:15]
    if any(asked .> meshed)
        @warn "PML layer meshed with fewer intervals than its design asks; result retained" frequency_hz=frequency (
            layer => (asked = asked[direction], meshed = meshed[direction])
        for (direction, layer) in enumerate((:side, :top, :bottom))
        if asked[direction] > meshed[direction])...
    end
    return primitives
end
