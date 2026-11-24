include("guards.jl")
# With REPL, `Docs.doc` returns the description of a guard.
import REPL

# Loads a probe package from `probes/<directory>`: `src/<name>.jl` and, if given, the
# extension `ext/<extension>.jl`. Returns its tree and its extension modules.
function probe(directory, name; extension = nothing)
    root_directory = joinpath(@__DIR__, "probes", directory)
    root = Base.include(Main, joinpath(root_directory, "src", name * ".jl"))
    extensions = extension === nothing ? Module[] :
                 [Base.include(Main, joinpath(root_directory, "ext", extension * ".jl"))]
    tree = Base.invokelatest(Guards.PackageTree, root, extensions, root_directory)
    return tree, extensions
end

@testset "architecture" begin
    extensions = [E
                  for E in (Base.get_extension(LineCableModels, :LineCableModelsGmshExt),
                          Base.get_extension(LineCableModels, :LineCableModelsMeasurementsExt),
                          Base.get_extension(LineCableModels, :LineCableModelsForwardDiffExt),
                          Base.get_extension(LineCableModels, :LineCableModelsIntervalArithmeticExt),
                          Base.get_extension(LineCableModels, :LineCableModelsMakieExt))
                  if E isa Module]
    tree = Guards.PackageTree(LineCableModels, extensions, pkgdir(LineCableModels))
    files = Guards.source_files(pkgdir(LineCableModels))
    directory = pkgdir(LineCableModels)
    curve_members = nameof.(Base.uniontypes(LineCableModels.BaseGeometry.Curve{Float64}))
    datamodel = LineCableModels.DataModel
    shapes = [name
              for name in names(datamodel; all = true)
              if isdefined(datamodel, name) && getfield(datamodel, name) isa Type &&
                 getfield(datamodel, name) <: datamodel.AbstractShape &&
                 !isabstracttype(getfield(datamodel, name))]
    methods = Guards.package_methods(tree)
    homes = Guards.home_directories(tree)

    @testset "ownership" begin
        found = Guards.ownership(methods, tree)
        isempty(found) || display(Docs.doc(Guards.ownership))
        @test found == Dict{String, Int}()
    end

    @testset "placement" begin
        found = Guards.placement(methods, tree, homes)
        isempty(found) || display(Docs.doc(Guards.placement))
        @test found == Dict{String, Int}()
    end

    @testset "names" begin
        found = Guards.shared_names(tree)
        isempty(found) || display(Docs.doc(Guards.shared_names))
        @test found == Dict{String, Int}()
    end

    @testset "shadowing" begin
        found = Guards.shadowing(tree, Guards.DEPENDENCIES)
        isempty(found) || display(Docs.doc(Guards.shadowing))
        @test found == Dict{String, Int}()
    end

    @testset "explicit imports" begin
        found = Guards.explicit_imports(tree, extensions)
        isempty(found) || display(Docs.doc(Guards.explicit_imports))
        @test found == Dict{String, Int}()
    end

    @testset "direction" begin
        @test Set(nameof(M)
        for M in tree.core
        if M !== tree.root && parentmodule(M) === tree.root) ⊆ Set(Guards.ORDER)
        found = Guards.direction(methods, tree, Guards.ORDER)
        isempty(found) || display(Docs.doc(Guards.direction))
        @test found == Dict{String, Int}()
    end

    @testset "validate returns its subject" begin
        found = Guards.validate_returns(files, directory)
        isempty(found) || display(Docs.doc(Guards.validate_returns))
        @test found == Dict{String, Int}()
    end

    @testset "reserved verbs" begin
        found = Guards.reserved_verbs(files, directory)
        isempty(found) || display(Docs.doc(Guards.reserved_verbs))
        @test found == Dict{String, Int}()
    end

    @testset "storage vocabulary" begin
        found = Guards.storage_vocabulary(files, directory)
        isempty(found) || display(Docs.doc(Guards.storage_vocabulary))
        @test found == Dict{String, Int}()
    end

    @testset "repeated access names" begin
        found = Guards.repeated_access_names(files, directory)
        isempty(found) || display(Docs.doc(Guards.repeated_access_names))
        @test found == Dict{String, Int}()
    end

    @testset "symbol switches and probes" begin
        found = Guards.symbol_switches(files, directory, curve_members)
        isempty(found) || display(Docs.doc(Guards.symbol_switches))
        @test found == Dict{String, Int}()
    end

    @testset "listed values" begin
        found = Guards.listed_values(files, directory)
        isempty(found) || display(Docs.doc(Guards.listed_values))
        @test found == Dict{String, Int}()
    end

    @testset "literal arguments" begin
        found = Guards.literal_arguments(files, directory)
        isempty(found) || display(Docs.doc(Guards.literal_arguments))
        @test found == Dict{String, Int}()
    end

    @testset "the method-table closure over the curves" begin
        found = Guards.closure(methods, tree, LineCableModels.BaseGeometry.Curve{Float64})
        isempty(found) || display(Docs.doc(Guards.closure))
        @test found == Dict{String, Int}()
    end

    @testset "decisions by absence" begin
        found = Guards.absences(files, directory)
        isempty(found) || display(Docs.doc(Guards.absences))
        @test found == Dict{String, Int}()
    end

    @testset "file hygiene" begin
        found = Guards.file_hygiene(files, directory)
        isempty(found) || display(Docs.doc(Guards.file_hygiene))
        @test found == Dict{String, Int}()
    end

    @testset "narrow floating types" begin
        found = Guards.narrow_floats(directory)
        isempty(found) || display(Docs.doc(Guards.narrow_floats))
        @test found == Dict{String, Int}()
    end

    @testset "offset reads" begin
        found = Guards.offset_reads(directory)
        isempty(found) || display(Docs.doc(Guards.offset_reads))
        @test found == Dict{String, Int}()
    end

    @testset "default tolerances" begin
        sources = filter(endswith(".jl"), Guards.repository_files(joinpath(directory, "src")))
        found = Guards.default_tolerances(sources, directory)
        isempty(found) || display(Docs.doc(Guards.default_tolerances))
        @test found == Dict{String, Int}()
    end

    @testset "no distance across on a concrete shape" begin
        found = Guards.dimension_methods(directory, shapes)
        isempty(found) || display(Docs.doc(Guards.dimension_methods))
        @test found == Dict{String, Int}()
        planted = joinpath(@__DIR__, "probes", "sources", "planted")
        @test Guards.dimension_methods(planted, shapes) == Dict{String, Int}(
            "src/dimensions.jl:1 | dimension(shape::Rectangle) = 1" => 1,
            "src/dimensions.jl:4 | dimension(::Sector) = 1" => 1,
            "src/dimensions.jl:5 | dimension(shape::Circle{T}) where {T} = 1" => 1,
            "src/dimensions.jl:6 | dimension(shape::Union{Annulus, Ellipse}) = 1" => 1)
        clean = joinpath(@__DIR__, "probes", "sources", "clean")
        @test Guards.dimension_methods(clean, shapes) == Dict{String, Int}()
    end

    @testset "no distance across outside dimension and sector mesh targets" begin
        found = Guards.distances_across(directory)
        isempty(found) || display(Docs.doc(Guards.distances_across))
        @test found == Dict{String, Int}()
        planted = joinpath(@__DIR__, "probes", "sources", "planted")
        @test Guards.distances_across(planted) == Dict{String, Int}(
            "ext/distances.jl:2 | x.ro - x.ri" => 1)
    end

    @testset "Commons admission" begin
        found = Guards.commons_admission(methods, tree, homes)
        isempty(found) || display(Docs.doc(Guards.commons_admission))
        @test found == Dict{String, Int}()
    end

    @testset "reserved vocabulary" begin
        found = Guards.reserved_vocabulary(files, directory, Guards.VOCABULARY)
        isempty(found) || display(Docs.doc(Guards.reserved_vocabulary))
        @test found == Dict{String, Int}()
    end

    @testset "literal fingerprints" begin
        found = Guards.fingerprints(files, directory, first(Guards.VOCABULARY[:ε₀]))
        isempty(found) || display(Docs.doc(Guards.fingerprints))
        @test found == Dict{String, Int}()
    end

    @testset "clones of Commons bodies" begin
        found = Guards.clones(files, methods, tree)
        isempty(found) || display(Docs.doc(Guards.clones))
        @test found == Dict{String, Int}()
    end

    @testset "clones of every body" begin
        found = Guards.body_clones(files, methods, tree)
        isempty(found) || display(Docs.doc(Guards.body_clones))
        @test found == Dict{String, Int}()
    end

    @testset "register" begin
        names = Guards.TOML.parsefile(joinpath(@__DIR__, "names.toml"))
        found = Guards.register_differences(tree, names)
        isempty(found) || display(Docs.doc(Guards.register_differences))
        @test found == Dict{String, Int}()
    end

    @testset "local functions" begin
        found = Guards.local_functions(files, directory)
        isempty(found) || display(Docs.doc(Guards.local_functions))
        @test found == Dict{String, Int}()
    end

    @testset "forwarders" begin
        found = Guards.forwarders(tree)
        isempty(found) || display(Docs.doc(Guards.forwarders))
        @test found == Dict{String, Int}()
    end

    @testset "constructor docstrings" begin
        found = Guards.constructor_docstrings(files, directory)
        isempty(found) || display(Docs.doc(Guards.constructor_docstrings))
        @test found == Dict{String, Int}()
    end

    @testset "root module" begin
        found = Guards.root_definitions(tree)
        isempty(found) || display(Docs.doc(Guards.root_definitions))
        @test found == Dict{String, Int}()
    end

    @testset "boxed captures" begin
        found = Guards.boxed_captures(methods, tree)
        isempty(found) || display(Docs.doc(Guards.boxed_captures))
        @test found == Dict{String, Int}()
    end

    @testset "typed values" begin
        found = Guards.typed_values(tree)
        isempty(found) || display(Docs.doc(Guards.typed_values))
        @test found == Dict{String, Int}()
    end

    @testset "Val tags" begin
        names = Guards.TOML.parsefile(joinpath(@__DIR__, "names.toml"))
        found = Guards.val_tags(methods, tree, names)
        isempty(found) || display(Docs.doc(Guards.val_tags))
        @test found == Dict{String, Int}()
    end

    @testset "formula registry" begin
        names = Guards.TOML.parsefile(joinpath(@__DIR__, "names.toml"))
        found = Guards.formula_registry(methods, tree, names)
        isempty(found) || display(Docs.doc(Guards.formula_registry))
        @test found == Dict{String, Int}()
    end

    @testset "naming rule" begin
        names = Guards.TOML.parsefile(joinpath(@__DIR__, "names.toml"))
        found = Guards.naming_rule(methods, tree, names)
        isempty(found) || display(Docs.doc(Guards.naming_rule))
        @test found == Dict{String, Int}()
    end

    @testset "negative controls" begin
        planted, _ = probe("structure/planted", "ArchitectureProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_homes = Base.invokelatest(Guards.home_directories, planted)
        @test Base.invokelatest(Guards.ownership, planted_methods, planted) ==
              Dict{String, Int}(
            "Consumer | Early.extend | src/consumer/Consumer.jl" => 1,
            "Consumer | Early.Item | src/consumer/Consumer.jl" => 1)
        @test Base.invokelatest(Guards.placement, planted_methods, planted, planted_homes) ==
              Dict{String, Int}(
            "src/early/stray.jl | Consumer" => 1,
            "ext/core.jl | Consumer" => 1)
        @test Base.invokelatest(Guards.direction, planted_methods, planted,
            (:Early, :Late, :Consumer)) ==
              Dict{String, Int}("Early -> Late | src/early/Early.jl" => 1)
        @test Base.invokelatest(Guards.shared_names, planted) ==
              Dict{String, Int}("quantity" => 2)
        @test Base.invokelatest(Guards.shadowing, planted, (Base,)) ==
              Dict{String, Int}("Consumer.filter -> Base" => 1)

        clean,
        _ = probe("structure/clean", "ArchitectureProbeClean";
            extension = "ArchitectureProbeCleanExt")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_homes = Base.invokelatest(Guards.home_directories, clean)
        @test Base.invokelatest(Guards.ownership, clean_methods, clean) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.placement, clean_methods, clean, clean_homes) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.direction, clean_methods, clean, (:Early, :Late)) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.shared_names, clean) == Dict{String, Int}()
        @test Base.invokelatest(Guards.shadowing, clean, (Base,)) == Dict{String, Int}()

        planted,
        planted_extensions = probe("imports/planted", "ImportsProbePlanted";
            extension = "ImportsProbePlantedExt")
        @test Base.invokelatest(Guards.explicit_imports, planted, planted_extensions) ==
              Dict{String, Int}(
            "no_implicit_imports | Consumer | Exporter" => 1,
            "no_implicit_imports | Consumer | implicit_value" => 1,
            "no_stale_explicit_imports | Consumer | public_value" => 1,
            "all_explicit_imports_via_owners | Consumer | relayed_value" => 1,
            "all_explicit_imports_are_public | Consumer | relayed_value" => 1,
            "all_explicit_imports_are_public | Consumer | private_import" => 1,
            "all_qualified_accesses_via_owners | Consumer | relayed_value" => 1,
            "all_qualified_accesses_are_public | Consumer | relayed_value" => 1,
            "all_qualified_accesses_are_public | Consumer | private_value" => 1,
            "all_qualified_accesses_are_public | ImportsProbePlantedExt | private_value" => 1,
            "no_self_qualified_accesses | Consumer | implicit" => 1)

        clean,
        clean_extensions = probe("imports/clean", "ImportsProbeClean";
            extension = "ImportsProbeCleanExt")
        @test Base.invokelatest(Guards.explicit_imports, clean, clean_extensions) ==
              Dict{String, Int}()

        directory = joinpath(@__DIR__, "probes", "sources", "planted")
        files = Guards.source_files(directory)
        @test Guards.validate_returns(files, directory) ==
              Dict{String, Int}("src/validate.jl" => 6)
        @test Guards.reserved_verbs(files, directory) == Dict{String, Int}(
            "src/validate.jl | __validate_shape" => 1,
            "src/validate.jl | _check_input" => 1,
            "src/validate.jl | ensure_ready" => 1,
            "src/validate.jl | require_kind" => 1)
        @test Guards.storage_vocabulary(files, directory) == Dict{String, Int}(
            "src/storage.jl | AbstractStorage" => 1,
            "src/storage.jl | FormulaBuffers" => 1,
            "src/storage.jl | KernelCache" => 1,
            "src/storage.jl | cache" => 2,
            "src/storage.jl | kernel_workspace" => 1,
            "src/storage.jl | sample_storage" => 1,
            "src/storage.jl | scratch" => 1,
            "src/storage.jl | storage" => 1,
            "src/storage.jl | trace_buffers" => 1,
            "src/storage.jl | work" => 2)
        @test Guards.repeated_access_names(files, directory) ==
              Dict{String, Int}("src/repeats.jl" => 3)
        @test Guards.constructor_docstrings(files, directory) == Dict{String, Int}(
            "src/docstrings.jl:3 | Layer" => 1,
            "src/docstrings.jl:11 | Layer" => 1,
            "src/docstrings.jl:17 | Layer" => 1,
            "src/docstrings.jl:24 | Wire" => 1)
        @test Guards.symbol_switches(
            filter(file -> basename(file) == "curves.jl", files), directory, curve_members) ==
              Dict{String, Int}("src/curves.jl | type test" => 6, "src/curves.jl | negation" => 1)
        @test Guards.symbol_switches(
            filter(file -> basename(file) != "curves.jl", files), directory, curve_members) ==
              Dict{String, Int}(
            "src/switches.jl | applicable" => 2,
            "src/switches.jl | eval" => 2,
            "src/switches.jl | negation" => 1,
            "src/switches.jl | symbol" => 9,
            "src/switches.jl | type test" => 9)
        @test Guards.listed_values(files, directory) == Dict{String, Int}(
            "src/listed.jl:3 | pass == 1" => 1,
            "src/listed.jl:4 | pass == 1" => 1,
            "src/listed.jl:9 | pass == 1" => 1,
            "src/listed.jl:12 | magnetic" => 1,
            "src/listed.jl:13 | !magnetic" => 1,
            "src/listed.jl:18 | field.magnetic" => 1,
            "src/listed.jl:19 | field[2]" => 1,
            "src/listed.jl:24 | magnetic" => 1,
            "src/listed.jl:31 | image === interior.impedance" => 1,
            "src/listed.jl:32 | image == interior.potential" => 1,
            "src/listed.jl:33 | image in (interior.impedance,)" => 1,
            "src/listed.jl:34 | image !== first(interior)" => 1,
            "src/listed.jl:40 | pass > 1" => 1,
            "src/listed.jl:44 | k == 2" => 1,
            "src/listed.jl:45 | flag" => 1,
            "src/listed.jl:46 | isodd(pass)" => 1,
            "src/listed.jl:47 | pass == 1" => 1,
            "src/listed.jl:48 | pass - 1 == 0" => 1,
            "src/listed.jl:49 | pass != 1" => 1,
            "src/listed.jl:49 | pass == 1" => 1,
            "src/listed.jl:50 | pass == 1" => 1,
            "src/listed.jl:54 | i == j" => 1,
            "src/listed.jl:58 | pass < 2" => 1,
            "src/listed.jl:61 | pass == 1" => 1,
            "src/listed.jl:63 | pass == 2" => 1,
            "src/listed.jl:68 | pass == 1" => 1,
            "src/listed.jl:71 | magnetic" => 1,
            "src/listed.jl:74 | k == 1" => 1,
            "src/listed.jl:89 | pass == 2" => 1,
            "src/listed.jl:92 | pass in (1, 3)" => 1,
            "src/listed.jl:98 | p == 1" => 1)
        @test Guards.literal_arguments(files, directory) == Dict{String, Int}(
            "src/listed.jl:76 | reflected | 2 = false" => 1,
            "src/listed.jl:76 | reflected | 2 = true" => 1,
            "src/listed.jl:78 | optioned | mode = 1" => 1,
            "src/listed.jl:78 | optioned | mode = 2" => 1,
            "src/listed.jl:85 | ordered | 2 = 2" => 1,
            "src/listed.jl:95 | flipped | 2 = true" => 1,
            "src/listed.jl:95 | typed | 2 = false" => 1)
        @test Guards.absences(files, directory) == Dict{String, Int}(
            "src/absence.jl | argument" => 9,
            "src/absence.jl | comparison" => 9,
            "src/absence.jl | ismissing" => 1,
            "src/absence.jl | isnothing" => 4,
            "src/absence.jl | parameter" => 7,
            "src/absence.jl | something" => 1)
        @test Guards.file_hygiene(files, directory) == Dict{String, Int}(
            "ext/hygiene.jl | homedir" => 1,
            "src/hygiene.jl | homedir" => 1,
            "src/hygiene.jl | mktempdir" => 1,
            "src/hygiene.jl | tempdir" => 1,
            "src/hygiene.jl | tempname" => 1)
        @test Guards.default_tolerances(files, directory) == Dict{String, Int}(
            "src/tolerances.jl:1 | isapprox" => 1,
            "src/tolerances.jl:2 | ≈" => 1,
            "src/tolerances.jl:3 | ≉" => 1,
            "src/tolerances.jl:4 | isapprox" => 1,
            "src/tolerances.jl:5 | isapprox" => 1,
            "src/tolerances.jl:6 | ≈" => 1,
            "src/tolerances.jl:7 | ≈" => 1,
            "src/tolerances.jl:8 | isapprox" => 1,
            "src/tolerances.jl:9 | isapprox" => 1,
            "src/tolerances.jl:10 | isapprox" => 1,
            "src/tolerances.jl:11 | isapprox" => 1,
            "src/tolerances.jl:12 | ≈" => 1)

        directory = joinpath(@__DIR__, "probes", "sources", "clean")
        files = Guards.source_files(directory)
        @test Guards.validate_returns(files, directory) == Dict{String, Int}()
        @test Guards.reserved_verbs(files, directory) == Dict{String, Int}()
        @test Guards.storage_vocabulary(files, directory) == Dict{String, Int}()
        @test Guards.repeated_access_names(files, directory) == Dict{String, Int}()
        @test Guards.constructor_docstrings(files, directory) == Dict{String, Int}()
        @test Guards.symbol_switches(files, directory, curve_members) == Dict{String, Int}()
        @test Guards.symbol_switches(
            filter(file -> basename(file) == "curves.jl", files), directory, curve_members) ==
              Dict{String, Int}()
        @test Guards.listed_values(files, directory) == Dict{String, Int}()
        @test Guards.literal_arguments(files, directory) == Dict{String, Int}()
        @test Guards.absences(files, directory) == Dict{String, Int}()
        @test Guards.file_hygiene(files, directory) == Dict{String, Int}()
        @test Guards.default_tolerances(files, directory) == Dict{String, Int}()

        planted, _ = probe("closure/planted", "ClosureProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        curves = Base.invokelatest(getproperty, planted.root, :Curve){Float64}
        @test Base.invokelatest(Guards.closure, planted_methods, planted, curves) ==
              Dict{String, Int}(
            "src/ClosureProbePlanted.jl | extent | 1 | EllipticArc" => 1,
            "src/ClosureProbePlanted.jl | kwcall | 3 | Arc" => 1,
            "src/ClosureProbePlanted.jl | kwcall | 3 | EllipticArc" => 1,
            "src/ClosureProbePlanted.jl | measure | 1 | Arc" => 1,
            "src/ClosureProbePlanted.jl | measure | 1 | EllipticArc" => 1,
            "src/ClosureProbePlanted.jl | pair | 1 | EllipticArc" => 1,
            "src/ClosureProbePlanted.jl | pair | 1 | Segment" => 1,
            "src/ClosureProbePlanted.jl | pair | 2 | EllipticArc" => 1,
            "src/ClosureProbePlanted.jl | pair | 2 | Segment" => 1,
            "src/ClosureProbePlanted.jl | reverse | 1 | EllipticArc" => 2)

        clean, _ = probe("closure/clean", "ClosureProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        curves = Base.invokelatest(getproperty, clean.root, :Curve){Float64}
        @test Base.invokelatest(Guards.closure, clean_methods, clean, curves) ==
              Dict{String, Int}()

        vocabulary = Dict{Symbol, Pair{String, Regex}}(
            :ideal_transposition! => "src/commons" => r"transpos",
            :vacuum_permittivity => "src/commons" => r"(?i)^_*(\w+_)?(vacuum_permittivity|eps(ilon)?_?[0₀]|[εϵ]_?[0₀])$",
            :vacuum_permeability => "src/commons" => r"(?i)^_*(\w+_)?(vacuum_permeability|mu_?[0₀]|[μµ]_?[0₀])$")
        planted,
        _ = probe("commons/planted", "CommonsProbePlanted";
            extension = "CommonsProbePlantedExt")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_homes = Base.invokelatest(Guards.home_directories, planted)
        planted_files = Guards.source_files(planted.directory)
        @test Base.invokelatest(Guards.commons_admission, planted_methods, planted, planted_homes) ==
              Dict{String, Int}(
            "Lone | owners" => 1,
            "extension_shared | owners" => 1,
            "hidden | docstring" => 1,
            "hidden | owners" => 1,
            "hidden | public" => 1,
            "hidden | tests" => 1,
            "hidden_wrapper | docstring" => 1,
            "hidden_wrapper | public" => 1,
            "hidden_wrapper | tests" => 1,
            "inner_only | owners" => 1,
            "lonely | owners" => 1,
            "undocumented | docstring" => 1,
            "untested | tests" => 1,
            "welcome | tests" => 1)
        @test Base.invokelatest(Guards.reserved_vocabulary, planted_files, planted.directory, vocabulary) ==
              Dict{String, Int}(
            "src/alpha/Alpha.jl | EPS0" => 1,
            "src/alpha/Alpha.jl | transposed!" => 1,
            "src/alpha/Alpha.jl | μ0" => 1)
        @test Base.invokelatest(Guards.fingerprints, planted_files, planted.directory,
            first(vocabulary[:vacuum_permittivity])) ==
              Dict{String, Int}("src/alpha/Alpha.jl" => 2, "src/beta/Beta.jl" => 4)
        @test Base.invokelatest(Guards.fingerprints,
            filter(contains("alpha"), planted_files), planted.directory,
            first(vocabulary[:vacuum_permittivity])) ==
              Dict{String, Int}("src/alpha/Alpha.jl" => 2)
        @test Base.invokelatest(Guards.clones, planted_files, planted_methods, planted) ==
              Dict{String, Int}("src/beta/Beta.jl | average_cyclic! ~ ideal_transposition!" => 1)
        @test Base.invokelatest(Guards.root_definitions, planted) ==
              Dict{String, Int}("CommonsProbePlanted" => 2)

        clean,
        _ = probe("commons/clean", "CommonsProbeClean";
            extension = "CommonsProbeCleanExt")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_homes = Base.invokelatest(Guards.home_directories, clean)
        clean_files = Guards.source_files(clean.directory)
        @test Base.invokelatest(Guards.commons_admission, clean_methods, clean, clean_homes) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.reserved_vocabulary, clean_files, clean.directory, vocabulary) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.fingerprints, clean_files, clean.directory,
            first(vocabulary[:vacuum_permittivity])) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.clones, clean_files, clean_methods, clean) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.root_definitions, clean) == Dict{String, Int}()

        planted, _ = probe("clones/planted", "ClonesProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_files = Guards.source_files(planted.directory)
        @test Base.invokelatest(Guards.body_clones, planted_files, planted_methods, planted) ==
              Dict{String, Int}(
            "src/ClonesProbePlanted.jl | Box ~ sorted_sides" => 1,
            "src/ClonesProbePlanted.jl | Crate ~ sorted_sides" => 1,
            "src/ClonesProbePlanted.jl | sorted_sides ~ Box" => 1,
            "src/ClonesProbePlanted.jl | sorted_sides ~ Crate" => 1,
            "src/ClonesProbePlanted.jl | spread_left ~ spread_right" => 1,
            "src/ClonesProbePlanted.jl | spread_right ~ spread_left" => 1)

        clean, _ = probe("clones/clean", "ClonesProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_files = Guards.source_files(clean.directory)
        @test Base.invokelatest(Guards.body_clones, clean_files, clean_methods, clean) ==
              Dict{String, Int}()

        planted, _ = probe("values/planted", "ValuesProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        @test Base.invokelatest(Guards.boxed_captures, planted_methods, planted) ==
              Dict{String, Int}(
            "ValuesProbePlanted | boxed | src/ValuesProbePlanted.jl" => 1,
            "ValuesProbePlanted | boxed_keyword | src/ValuesProbePlanted.jl" => 1)
        @test Base.invokelatest(Guards.typed_values, planted) == Dict{String, Int}(
            "ValuesProbePlanted | Blend | x" => 1,
            "ValuesProbePlanted | Either | x" => 1,
            "ValuesProbePlanted | Loose | constructor | src/ValuesProbePlanted.jl" => 1,
            "ValuesProbePlanted | Loose | x" => 1,
            "ValuesProbePlanted | Nested | x" => 1,
            "ValuesProbePlanted | Nested | y" => 1,
            "ValuesProbePlanted | Open | constructor | src/ValuesProbePlanted.jl" => 1,
            "ValuesProbePlanted | Open | x" => 1,
            "ValuesProbePlanted | Plain | constructor | src/ValuesProbePlanted.jl" => 3,
            "ValuesProbePlanted | Wide | constructor | src/ValuesProbePlanted.jl" => 1,
            "ValuesProbePlanted | Wide | x" => 1)

        clean, _ = probe("values/clean", "ValuesProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        @test Base.invokelatest(Guards.boxed_captures, clean_methods, clean) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.typed_values, clean) == Dict{String, Int}()

        planted, _ = probe("tags/planted", "TagsProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_names = Guards.TOML.parsefile(joinpath(planted.directory, "names.toml"))
        @test Base.invokelatest(Guards.val_tags, planted_methods, planted, planted_names) ==
              Dict{String, Int}(
            "Laws | bare | Val first" => 1,
            "Laws | choose | Val(x)" => 1,
            "Laws | curly | Val(x)" => 1,
            "Laws | either | Val first" => 1,
            "Laws | gone | stale lift" => 1,
            "Laws | Knob | Val first" => 1,
            "Laws | law | Val first" => 1,
            "Laws | pick | Val(x)" => 1,
            "Uses | pick | Val(x)" => 1)

        clean, _ = probe("tags/clean", "TagsProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_names = Guards.TOML.parsefile(joinpath(clean.directory, "names.toml"))
        @test Base.invokelatest(Guards.val_tags, clean_methods, clean, clean_names) ==
              Dict{String, Int}()

        planted, _ = probe("formulas/planted", "FormulasProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_names = Guards.TOML.parsefile(joinpath(planted.directory, "names.toml"))
        @test Base.invokelatest(
            Guards.formula_registry, planted_methods, planted, planted_names) ==
              Dict{String, Int}(
            "Laws | default | router" => 1,
            "Laws | ghost | FORMULAS" => 1,
            "Laws | ghost | defaults" => 1,
            "Laws | ghost | physics" => 1,
            "Laws | idle | physics" => 1,
            "Laws | orphan | FORMULAS" => 1,
            "Laws | stray | FORMULAS" => 1,
            "Laws | stray | defaults" => 1,
            "Laws | stray | table" => 1)

        clean, _ = probe("formulas/clean", "FormulasProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_names = Guards.TOML.parsefile(joinpath(clean.directory, "names.toml"))
        @test Base.invokelatest(Guards.formula_registry, clean_methods, clean, clean_names) ==
              Dict{String, Int}()

        planted, _ = probe("names/planted", "NamesProbePlanted")
        planted_methods = Base.invokelatest(Guards.package_methods, planted)
        planted_names = Guards.TOML.parsefile(joinpath(planted.directory, "names.toml"))
        @test Base.invokelatest(Guards.naming_rule, planted_methods, planted, planted_names) ==
              Dict{String, Int}(
            "base | function | Earth | filter" => 1,
            "base | function | Earth | length" => 1,
            "context | function | Earth | earth_layer | earth" => 1,
            "file | Earth | formula | sanctioned twice" => 1,
            "file | global | check | rejected" => 1,
            "file | global | check | unused" => 1,
            "file | global | of | preposition" => 1,
            "file | global | of | unused" => 1,
            "file | global | resistivity | one module" => 1,
            "file | global | unused | unused" => 1,
            "shape | field | Earth | mean_free_path | length" => 1,
            "shape | function | Earth | at | form" => 1,
            "shape | function | Earth | mesh_build | form" => 1,
            "shape | function | Earth | radial_half_extent | length" => 1,
            "shape | keyword | Earth | outer_layer_count | length" => 1,
            "shape | type | Earth | AbstractDisk | form" => 1,
            "shape | type | Earth | BuildPlan | form" => 1,
            "subject | function | Earth | ring_poses | ring" => 1,
            "terms | field | Engine | γ | unknown" => 1,
            "terms | function | Earth | abc | ambiguous" => 1,
            "terms | function | Earth | filter | unknown" => 1,
            "terms | function | Earth | frobnicate | unknown" => 1,
            "terms | function | Earth | get_radius | rejected get -> the name of the quantity" => 1,
            "terms | function | Earth | get_radius | unknown" => 1,
            "terms | keyword | Engine | tolerance | unknown" => 1,
            "verbs | function | Earth | compute | compute" => 1)
        @test Base.invokelatest(Guards.shared_names, planted) ==
              Dict{String, Int}("Plan" => 2, "compute" => 2)

        clean, _ = probe("names/clean", "NamesProbeClean")
        clean_methods = Base.invokelatest(Guards.package_methods, clean)
        clean_names = Guards.TOML.parsefile(joinpath(clean.directory, "names.toml"))
        @test Base.invokelatest(Guards.naming_rule, clean_methods, clean, clean_names) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.shared_names, clean) == Dict{String, Int}()

        planted,
        _ = probe("register/planted", "RegisterProbePlanted";
            extension = "RegisterProbePlantedExt")
        planted_names = Guards.TOML.parsefile(joinpath(planted.directory, "names.toml"))
        planted_files = Guards.source_files(planted.directory)
        @test Base.invokelatest(Guards.register_differences, planted, planted_names) ==
              Dict{String, Int}(
            "Alpha | @twice | unregistered" => 1,
            "Alpha | Shapes | unregistered" => 1,
            "Alpha | _ABSENT | unregistered" => 1,
            "Alpha | _Absent | unregistered" => 1,
            "Alpha | _half | unregistered" => 1,
            "Alpha | area | twice" => 1,
            "Alpha | depth | private, registered public" => 1,
            "Alpha | gone | stale" => 1,
            "Alpha | half | unregistered" => 1,
            "Alpha | outer | meaning" => 1,
            "Alpha | radius | public, registered private" => 1,
            "Alpha | total | unregistered" => 1,
            "Commons | _pad | unregistered" => 1,
            "Missing | stale module" => 1,
            "RegisterProbePlantedExt | _mesh | unregistered" => 1)
        @test Base.invokelatest(Guards.local_functions, planted_files, planted.directory) ==
              Dict{String, Int}(
            "src/alpha/Alpha.jl | double" => 1,
            "src/alpha/Alpha.jl | inner" => 1,
            "src/alpha/Alpha.jl | shift" => 1,
            "src/alpha/Alpha.jl | shifted" => 1)
        @test Base.invokelatest(Guards.forwarders, planted) == Dict{String, Int}(
            "Alpha | alias" => 1,
            "RegisterProbePlantedExt | draw" => 1)

        clean,
        _ = probe("register/clean", "RegisterProbeClean";
            extension = "RegisterProbeCleanExt")
        clean_names = Guards.TOML.parsefile(joinpath(clean.directory, "names.toml"))
        clean_files = Guards.source_files(clean.directory)
        @test Base.invokelatest(Guards.register_differences, clean, clean_names) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.local_functions, clean_files, clean.directory) ==
              Dict{String, Int}()
        @test Base.invokelatest(Guards.forwarders, clean) == Dict{String, Int}()
    end
end
