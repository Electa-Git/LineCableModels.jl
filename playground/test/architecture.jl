# The architectural tests of the repository, the guards of `test/architecture/guards.jl`, applied
# to the two packages of the playground. Each guard below reads a failure that the code of the
# playground can have. The docstring of a guard describes it, and a guard that reports prints it.
include(joinpath(root, "..", "test", "architecture", "guards.jl"))
# With REPL, `Docs.doc` returns the description of a guard.
import REPL
using TOML: TOML

# The worker's project resolves PlaygroundWorker and its dependencies.
push!(LOAD_PATH, joinpath(root, "worker"))
using PlaygroundWorker: PlaygroundWorker

@testset "architecture" begin
    # The keys and the entries of the waiver record give paths from the root of the repository.
    repository = normpath(root, "..")
    record = joinpath(repository, ".github", "waivers.toml")
    files = filter(endswith(".jl"),
        [Guards.repository_files(joinpath(root, "src"))
         Guards.repository_files(joinpath(root, "worker", "src"))])
    register = TOML.parsefile(joinpath(@__DIR__, "names.toml"))
    reports = Pair{Function, Dict{String, Int}}[guard => guard(files, repository)
                                                for guard in (
        Guards.validate_returns, Guards.reserved_verbs, Guards.repeated_access_names,
        Guards.listed_values, Guards.literal_arguments, Guards.file_hygiene,
        Guards.constructor_docstrings, Guards.local_functions)]
    push!(reports,
        Guards.symbol_switches => Guards.symbol_switches(files, repository, Symbol[]),
        Guards.absences => Guards.absences(files, repository,
            Guards.waivers(record, "absences", "decisions by absence")),
        Guards.body_clones => Guards.body_clones(files, repository,
            Guards.waivers(record, "clones", "clones of every body")))
    for (M, directory) in (Playground => root, PlaygroundWorker => joinpath(root, "worker"))
        tree = Guards.PackageTree(M, Module[], repository)
        methods = Guards.package_methods(tree)
        push!(reports,
            Guards.shadowing => Guards.shadowing(tree, Guards.DEPENDENCIES),
            # ExplicitImports reads the module from `src/<module>.jl` of its package.
            Guards.explicit_imports => Guards.explicit_imports(
                Guards.PackageTree(M, Module[], directory), Module[]),
            Guards.boxed_captures => Guards.boxed_captures(methods, tree),
            Guards.typed_values => Guards.typed_values(
                tree, Guards.waivers(record, "values", "typed values")),
            Guards.register_differences => Guards.register_differences(
                tree, register[string(nameof(M))]))
    end
    @testset "$(nameof(guard))" for (guard, found) in reports
        isempty(found) || display(Docs.doc(guard))
        @test found == Dict{String, Int}()
    end
end
