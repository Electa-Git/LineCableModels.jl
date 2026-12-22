using TOML: TOML

# A package loaded before LineCableModels adds methods to functions of Base. The session then
# discards the package's compiled code that calls one of them on a value whose type the compiler
# did not infer. Each process loads one such package, then runs the cables of `src/workload.jl`,
# whose code the precompile cache holds. `--trace-compile` marks a method compiled again with
# `# recompile`.
#
# The process runs without the bounds checks that `Pkg.test` forces and without coverage, as a
# user's session does. With forced bounds checks, a session kept code that a user's session
# discarded. Under coverage, Julia compiles the package's code again in every session.
@testset "the workload's compiled code with $name loaded first" for name in (
    "StaticArrays", "IntervalArithmetic", "ChainRulesCore", "GeometryBasics", "Makie")
    manifest = TOML.parsefile(joinpath(dirname(Base.active_project()), "Manifest.toml"))
    uuid = only(manifest["deps"][name])["uuid"]
    # In this module, `@setup_workload` and `@compile_workload` run their block, as those of
    # PrecompileTools do while the package precompiles. The workload calls `resolve`, which
    # the package declares public and does not export.
    script = """
        Base.require(Base.PkgId(Base.UUID("$uuid"), "$name"))
        module Workload
        using LineCableModels
        using LineCableModels: resolve
        macro setup_workload(block)
            return esc(block)
        end
        macro compile_workload(block)
            return esc(block)
        end
        include(joinpath(pkgdir(LineCableModels), "src", "workload.jl"))
        end
        """
    command = `$(Base.julia_cmd()) --check-bounds=auto --code-coverage=none --color=no --startup-file=no --project=$(Base.active_project()) --trace-compile=stderr -e $script`
    trace = IOBuffer()
    run(pipeline(command; stdout = devnull, stderr = trace))
    @test filter(
        line -> endswith(line, "# recompile") && occursin("LineCableModels", line),
        readlines(seekstart(trace))) == String[]
end
