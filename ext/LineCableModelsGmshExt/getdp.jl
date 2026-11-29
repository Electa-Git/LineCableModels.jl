"""
$(TYPEDSIGNATURES)

Write the native model data of `model` to `path`, with the mesh controls in `options`.
Write ``FEMCircleSegments=segments(τ)``, where ``τ=ConductorGeometryTolerance``.
Use 17 significant digits for numbers and braces for numerical lists. Each region's mesh
parameters come from `section`, passive annuli from `model.layer`, and terminal
names from the model's labels.

The material data evaluates

```math
\\sigma = \\operatorname{Re}\\hat{y}, \\qquad
\\varepsilon = \\frac{\\operatorname{Im}\\hat{y}}{2\\pi f}, \\qquad
\\mu = \\frac{\\operatorname{Im}\\hat{z}}{2\\pi f},
```

Here ``\\hat{y}`` is admittivity \\[S/m\\] and ``\\hat{z}`` is impedivity \\[Ω/m\\], at the
frequency ``f`` \\[Hz\\]. Conductivity is ``\\sigma`` \\[S/m\\] and permittivity is
``\\varepsilon`` \\[F/m\\]. Permeability is ``\\mu`` \\[H/m\\].

A material group takes them from `model.materials`, with its conductivity and permittivity
at each frequency. Earth takes them from medium 2 of `model.earth` at each frequency, and
air from medium 1. The permeability of a material group and the properties of air do not
depend on the frequency. The writer evaluates them at the first frequency and writes them
once. Coordinates and lengths are in \\[m\\], and wavenumbers are in \\[1/m\\].

A model with transverse wavenumbers writes `Continued = 1`. It writes their real and
imaginary parts at each frequency as `KappaReValues~{m}()` and `KappaImValues~{m}()`, where
`m` is 0 for the air and 1 for the earth. Any other model writes `Continued = 0`, and the
native files compute the transverse wavenumbers from the longitudinal one. Return `path`.
"""
function Base.write(path::AbstractString, model::FieldModel,
        options::ComputationOptions{GmshBackend})
    system = model.problem.system
    frequencies = model.problem.frequencies
    controls = options.overrides
    open(path, "w") do io
        println(io, "// Resolved LineCableModels FEM inputs; solver logic lives in getdp/*.pro")
        for (name, number) in (("NumTerminals", length(model.label)),
            ("NumCables", length(system.designs)),
            ("NumMaterialRegions", length(model.materials)),
            ("CADGeometryTolerance", 1e-8), ("FrequencyCount", length(frequencies)))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        for (name, entries) in (("Frequencies", frequencies),
            ("GammaReValues", real.(model.gamma)), ("GammaImValues", imag.(model.gamma)))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        # A model without transverse wavenumbers has no medium to write.
        for medium in first(axes(model.kappa)),
            (name, part) in (("KappaReValues", real), ("KappaImValues", imag))

            numbers = [@sprintf("%.17g", Float64(part(κ)))
                       for κ in view(model.kappa, medium, :)]
            println(io, name, "~{", medium - 1, "}() = {", join(numbers, ", "), "};")
        end
        for (name, number) in (("PmlSideThicknessFactor", controls.PmlSideThicknessFactor),
            ("PmlSideLayers", controls.PmlSideLayers),
            ("PmlSideGrading", controls.PmlSideGrading),
            ("PmlTopThicknessFactor", controls.PmlTopThicknessFactor),
            ("PmlTopLayers", controls.PmlTopLayers),
            ("PmlTopGrading", controls.PmlTopGrading),
            ("PmlBottomThicknessFactor", controls.PmlBottomThicknessFactor),
            ("PmlBottomLayers", controls.PmlBottomLayers),
            ("PmlBottomGrading", controls.PmlBottomGrading),
            ("DomainSizeFactor", options.domain_size_factor),
            ("MeshSizeFactor", options.mesh_size_factor),
            ("ExteriorMeshSizeFactor", controls.ExteriorMeshSizeFactor),
            ("InterfaceRefinementFactor", controls.InterfaceRefinementFactor),
            ("PmlQuadrangles", controls.PmlQuadrangles),
            ("ThinLayerStrips", controls.ThinLayerStrips),
            ("Continued", !isempty(model.kappa)),
            ("VolumeQuadrature", controls.VolumeQuadrature),
            ("PhysicalVolumeQuadrature", controls.PhysicalVolumeQuadrature),
            ("FEMMumpsForwardErrorBudget", 0.01),
            ("PmlQuadrature", controls.PmlQuadrature),
            ("ConductorGeometryTolerance", controls.ConductorGeometryTolerance),
            ("FEMCircleSegments", segments(controls.ConductorGeometryTolerance)),
            ("ConductorSkinDepthElements", controls.ConductorSkinDepthElements),
            ("ConductorMeshGrowth", controls.ConductorMeshGrowth),
            ("ConductorSkinDepths", controls.ConductorSkinDepths),
            ("ConductorThicknessElements", controls.ConductorThicknessElements))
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
        println(io, "PmlReflection = ", @sprintf("%.17g", options.pml_reflection), ";")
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
        println(io, "CABLE_CONTOUR = ", TAGS.cable_contour_base + 1, ";")
        labels = ["\"" * replace(label, '\\' => "\\\\", '"' => "\\\"") * "\""
                  for label in model.label]
        println(io, "TerminalNames() = Str[", join(labels, ", "), "];")
        tags = [material.tag for material in model.materials]
        conductive = [material.conductor for material in model.materials]
        losses = [any(ŷ -> !iszero(real(ŷ)), material.ŷ)
                  for material in model.materials]
        permeabilities = [imag(first(material.ẑ)) / (2π * first(frequencies))
                          for material in model.materials]
        for (name, entries) in (("MaterialRegionTags", tags),
            ("MaterialIsConductor", conductive), ("MaterialHasLoss", losses),
            ("MaterialMu", permeabilities))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        for (i, material) in enumerate(model.materials)
            epsilon = imag.(material.ŷ) ./ (2π .* frequencies)
            for (name, entries) in
                (("Sigma", real.(material.ŷ)), ("Epsilon", epsilon))
                numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
                println(io, "Material", name, "_", i, "() = {", join(numbers, ", "), "};")
            end
        end
        (; ŷ, ẑ) = model.earth
        for (name, entries) in (("EarthSigma", real.(ŷ[2, :])),
            ("EarthEpsilon", imag.(ŷ[2, :]) ./ (2π .* frequencies)),
            ("EarthMu", imag.(ẑ[2, :]) ./ (2π .* frequencies)))
            numbers = [@sprintf("%.17g", Float64(number)) for number in entries]
            println(io, name, "() = {", join(numbers, ", "), "};")
        end
        for (name, number) in (("AirSigma", real(ŷ[1, 1])),
            ("AirEpsilon", imag(ŷ[1, 1]) / (2π * first(frequencies))),
            ("AirMu", imag(ẑ[1, 1]) / (2π * first(frequencies))),
            ("Xcenter", model.center), ("Ycenter", 0), ("Zcenter", 0))
            println(io, name, " = ", @sprintf("%.17g", Float64(number)), ";")
        end
        return
    end
    return path
end

"""
$(TYPEDSIGNATURES)

Run the finite-element computation of `model` and return its primitive matrices. Create the
run directory and write the native inputs. Build the geometry of the cross-section and mesh
it at every frequency with Gmsh.

Then solve the frequencies with at most `options.workers` GetDP processes at once. Each
process uses one mesh and reuses its factorization for every terminal basis. Read the
outputs after every process stops, keep each log under `logs/`, and remove each work
directory. Write the combined rows to `results/Z.tsv` and `results/P.tsv`.
Set `LBT_DEFAULT_LIBS` to the ILP64 and LP64 OpenBLAS libraries for PETSc and MUMPS.

Remove the run directory after the run. The option `keep_run_directory` keeps it.

For a model with transverse wavenumbers, each process also solves the derivative of each
basis with respect to ``\\Gamma^2`` at fixed transverse wavenumbers. It uses the
factorization of that basis. Here ``\\Gamma`` is the longitudinal wavenumber \\[1/m\\]. The
run then also writes the combined rows to `results/dZ.tsv` and `results/dP.tsv`.

# Arguments

- `model`: field model with the problem, the materials and the wavenumbers.
- `options`: mesh, solver, concurrency and run-directory controls.

# Returns

- `Z`: series impedance in \\[Ω/m\\], indexed by response, basis, and frequency.
- `P`: potential coefficient \\[Ω·m\\], with the same indices as `Z`.
- `∂Z`: derivative ``\\partial Z/\\partial\\Gamma^2`` \\[Ω·m\\], with the same indices as
  `Z`. Only a model with transverse wavenumbers returns it.
- `∂P`: derivative ``\\partial P/\\partial\\Gamma^2`` \\[Ω·m³\\], with the same indices as
  `Z`. Only a model with transverse wavenumbers returns it.

# Errors

- Throws for an unavailable executable or an executable path of 256 bytes or more.
- Throws `ErrorException` for a failed process or output check.
- Rethrows `InterruptException` after all processes stop.

The error gives the frequency, run directory, log path, and last twenty log lines.
Process failures also give the exit code and signal. The run directory stays on failure.
"""
function Base.run(model::FieldModel{T},
        options::ComputationOptions{GmshBackend}) where {T}
    GetDP_jll.is_available() || error("GetDP_jll has no GetDP build for $(Sys.MACHINE)")
    command = addenv(GetDP_jll.getdp(),
        "LBT_DEFAULT_LIBS" => join(
            (OpenBLAS_jll.libopenblas_path, OpenBLAS32_jll.libopenblas_path), ';'))
    executable = command.exec[1]
    ncodeunits(executable) < 256 ||
        error("GetDP native paths must be shorter than 256 bytes: $executable")
    path = directory(model.problem)
    for name in (joinpath("input", "getdp"), "mesh", joinpath("results", "jobs"),
        "logs", "work")
        mkpath(joinpath(path, name))
    end
    for source in readdir(joinpath(@__DIR__, "getdp"); join = true)
        cp(source, joinpath(path, "input", "getdp", basename(source)))
    end
    write(joinpath(path, "input", "model_data.pro"), model, options)
    entry = "Include \"model_data.pro\";\n" *
            "Include \"getdp/parameters.pro\";\n" *
            "Include \"physical.geo\";\n" *
            "Include \"getdp/geometry.geo\";\n" *
            "Include \"getdp/mesh.geo\";\n"
    write(joinpath(path, "input", "model.geo"), entry)
    owned = !Bool(gmsh.isInitialized())
    owned && gmsh.initialize(String[], false, false)
    current = gmsh.model.getCurrent()
    models = Set(gmsh.model.list())
    terminal = gmsh.option.getNumber("General.Terminal")
    verbosity = gmsh.option.getNumber("General.Verbosity")
    local primitives
    try
        gmsh.option.setNumber("General.Terminal", options.gmsh_verbosity > 0 ? 1 : 0)
        gmsh.option.setNumber("General.Verbosity", options.gmsh_verbosity)
        geometry = build(Geometry, model, options)
        write(joinpath(path, "input", "physical.geo"), geometry)
        mesh(path, model, options)
        n = length(model.label)
        nf = length(model.problem.frequencies)
        Z = Array{Complex{T}, 3}(undef, n, n, nf)
        P = Array{Complex{T}, 3}(undef, n, n, nf)
        primitives = model.kappa === () ? (Z = Z, P = P) :
                     (Z = Z, P = P, ∂Z = similar(Z), ∂P = similar(P))
        commands = Vector{Cmd}(undef, nf)
        logs = Vector{String}(undef, nf)
        labels = Vector{String}(undef, nf)
        for (k, f) in enumerate(model.problem.frequencies)
            stem = @sprintf("frequency-%04d", k)
            folder = joinpath(path, "work", stem)
            mkpath(joinpath(folder, "results", "jobs"))
            for source in readdir(joinpath(path, "input", "getdp"); join = true)
                endswith(source, ".pro") && cp(source, joinpath(folder, basename(source)))
            end
            cp(joinpath(path, "input", "model_data.pro"),
                joinpath(folder, "model_data.pro"))
            write(joinpath(folder, "bases.pro"),
                "RequestedBases() = {" * join(1:n, ", ") * "};\n")
            mesh_path = @sprintf("../../mesh/frequency-%04d.msh", k)
            controls = options.overrides
            tolerance = string(controls.MumpsBackwardErrorTolerance)
            arguments = ["model.pro", "-solve", "LineCableModelsFEMScan",
                "-setnumber", "Physics", "1",
                "-msh", mesh_path, "-name", "solver", "-v", string(options.getdp_verbosity),
                "-setstring", "ModelDataPath", "model_data.pro",
                "-setstring", "RunDirectory", ".", "-setstring", "RawDirectory", "results",
                "-setstring", "BasisListPath", "bases.pro",
                "-setnumber", "FrequencyIndex", string(k),
                "-setnumber", "PlotFieldMaps", "0", "-setnumber", "ReuseFactorization", "1",
                "-setnumber", "LinearSolver", "0",
                "-setnumber", "MumpsOrdering", string(controls.MumpsOrdering),
                "-setnumber", "PetscPrealloc", string(controls.PetscPrealloc),
                "-setnumber", "MumpsErrorAnalysis", string(controls.MumpsErrorAnalysis),
                "-setnumber", "MumpsRefinementMax", string(controls.MumpsRefinementMax),
                "-setnumber", "MumpsBackwardErrorTolerance", tolerance]
            if options.getdp_verbosity >= 4
                append!(arguments, [
                    "-cpu", "-ksp_view", "::ascii_info_detail", "-log_view", ":petsc.log"])
            end
            threads = string(options.solver_threads)
            commands[k] = addenv(Cmd(`$command $arguments`; dir = folder),
                "OPENBLAS_NUM_THREADS" => threads, "OPENBLAS_DEFAULT_NUM_THREADS" => threads,
                "OMP_NUM_THREADS" => threads, "MKL_NUM_THREADS" => threads)
            logs[k] = joinpath(folder, "getdp.log")
            labels[k] = "solve: frequency $f Hz, run directory $path"
        end
        run(commands, logs, labels, options)
        for k in eachindex(model.problem.frequencies)
            stem = @sprintf("frequency-%04d", k)
            folder = joinpath(path, "work", stem)
            controls = options.overrides
            for job in readdir(joinpath(folder, "results", "jobs"); join = true)
                mv(job, joinpath(path, "results", "jobs", basename(job)))
            end
            log_path = joinpath(path, "logs", stem * ".log")
            mv(joinpath(folder, "getdp.log"), log_path)
            petsc_path = joinpath(folder, "petsc.log")
            if isfile(petsc_path)
                mv(petsc_path, joinpath(path, "logs", stem * "-petsc.log"))
            end
            rm(folder; recursive = true)
            for (target, matrix) in zip(primitives, read(path, model, k))
                target[:, :, k] = matrix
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
                        @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=model.problem.frequencies[k] basis log=log_path
                        continue
                    end
                    omega1 = tryparse(Float64, found[1])
                    omega2 = tryparse(Float64, found[2])
                    if omega1 === nothing || omega2 === nothing
                        @warn "MUMPS diagnostics unavailable; inspect native log" frequency_hz=model.problem.frequencies[k] basis log=log_path
                        continue
                    end
                    backward_error = omega1 + omega2
                    target = controls.MumpsBackwardErrorTolerance
                    if !isfinite(backward_error) || backward_error > target
                        @warn "MUMPS backward-error target not met; result retained" frequency_hz=model.problem.frequencies[k] basis backward_error target log=log_path
                    end
                end
            end
        end
        header = "frequency_index\tfrequency_hz\tresponse_terminal\tbasis_terminal\treal\timaginary"
        for (name, _) in zip(("Z", "P", "dZ", "dP"), primitives)
            open(joinpath(path, "results", name * ".tsv"), "w") do io
                println(io, header)
                for k in eachindex(model.problem.frequencies), basis in 1:n

                    stem = @sprintf("getdp-f%04d-b%04d", k, basis)
                    rows = joinpath(path, "results", "jobs", stem * "-$name.tsv")
                    for line in eachline(rows)
                        println(io, line)
                    end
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
    return primitives
end

"""
$(TYPEDSIGNATURES)

Read the primitive matrices of frequency `k` from the job files under `results/jobs/`.
Check each basis completion row and every response row for indices, finite values, and a
frequency within `16eps(T)` relative tolerance. Report the earth domain ceiling and exact
transverse cutoff from the native PML row as warnings. Warn also of a layer meshed with
fewer intervals than its design asks.

For a model with transverse wavenumbers, read also the derivatives of the two matrices with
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
- `model`: field model with terminal labels and frequencies \\[Hz\\].
- `k`: frequency index in the problem.

# Returns

- `Z`: series impedance in \\[Ω/m\\], indexed by response and basis terminal.
- `P`: potential coefficient \\[Ω·m\\], with the same indices as `Z`.
- `∂Z`: derivative ``\\partial Z/\\partial\\Gamma^2`` \\[Ω·m\\], with the same indices as
  `Z`. Only a model with transverse wavenumbers returns it.
- `∂P`: derivative ``\\partial P/\\partial\\Gamma^2`` \\[Ω·m³\\], with the same indices as
  `Z`. Only a model with transverse wavenumbers returns it.

# Errors

- Throws `ErrorException` for an absent file or malformed row.
- Throws `ErrorException` for inconsistent indices or frequency, or duplicate responses.
- Throws `DomainError` for a nonfinite value of a matrix. The run did not solve the
  finite-element problem at its wavenumbers.

The error identifies the file and the failed check.
"""
function Base.read(directory::AbstractString, model::FieldModel{T}, k::Integer) where {T}
    n = length(model.label)
    frequency = model.problem.frequencies[k]
    Z = Matrix{Complex{T}}(undef, n, n)
    P = Matrix{Complex{T}}(undef, n, n)
    primitives = model.kappa === () ? (Z = Z, P = P) :
                 (Z = Z, P = P, ∂Z = similar(Z), ∂P = similar(P))
    for basis in 1:n
        stem = @sprintf("getdp-f%04d-b%04d", k, basis)
        path = joinpath(directory, "results", "jobs", stem * ".done")
        isfile(path) || error("$path: completion file is missing")
        lines = readlines(path)
        length(lines) == 1 || error("$path: expected one completion row")
        parts = split(only(lines), '\t'; keepempty = true)
        length(parts) == 6 || error("$path: completion row must have six columns")
        entries = Float64[]
        for part in parts
            number = tryparse(Float64, part)
            number === nothing && error("$path: malformed completion value: $part")
            isfinite(number) || error("$path: nonfinite completion value: $part")
            push!(entries, number)
        end
        entries[1] == 2 || error("$path: completion version must be 2")
        entries[2] == k || error("$path: completion frequency index does not match $k")
        isapprox(T(entries[3]), frequency; rtol = 16eps(T), atol = zero(T)) ||
            error("$path: completion frequency does not match $frequency Hz")
        entries[4] == basis || error("$path: completion basis does not match $basis")
        entries[5] == n || error("$path: completion terminal count does not match $n")
        iszero(entries[6]) || error("$path: completion field map flag must be zero")
        # A model without transverse wavenumbers has no derivative to read.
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
    path = joinpath(directory, "results", "jobs", @sprintf("pml-f%04d.tsv", k))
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
