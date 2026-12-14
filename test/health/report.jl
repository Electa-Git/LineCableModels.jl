# The health report of the package. It writes three files beside itself, and a change of the
# package shows in them as a diff. Usage: `julia --project=test/health test/health/report.jl`.
#
# - `complexity.tsv` has one line `metric value definition file` for each definition over the
#   limit of a metric of CodeComplexity.
# - `roots.tsv` has one line `function methods roots` for each function of the package with
#   more than one method, where the last two are counts.
# - `public.tsv` has one line for each public name of each module.
#
# The report reads `src/` and `ext/` as text and the method tables of the loaded package. It
# fails no test.
using CodeComplexity
using LineCableModels

const PACKAGE = pkgdir(LineCableModels)

# complexity.tsv
complexity = String[]
for (label, metric) in ("cognitive" => CognitiveComplexity(),
    "cyclomatic" => CyclomaticComplexity(), "arguments" => ArgumentCountComplexity())
    over = Tuple{Int, String, String}[]
    for top in ("src", "ext"),
        file in check_measure(metric, joinpath(PACKAGE, top); throw_on_violation = false),
        definition in file.functions
        push!(over, (definition.value, relpath(file.path, PACKAGE), definition.name))
    end
    for (value, path, name) in sort!(over; by = row -> (-row[1], row[2], row[3]))
        push!(complexity, join((label, value, name, path), '\t'))
    end
end
write(joinpath(@__DIR__, "complexity.tsv"), join(complexity, "\n"), "\n")

# The modules of the package, the root first.
modules = Module[LineCableModels]
for M in modules, name in names(M; all = true)

    isdefined(M, name) || continue
    N = getfield(M, name)
    N isa Module && parentmodule(N) === M && !(N in modules) && push!(modules, N)
end

# The argument types of a method. A parameter written `where {T}` takes the bound that its
# type declares, so that `Segment{T} where T` is read as `Segment`.
function arguments(m::Method)
    slots = Base.unwrap_unionall(m.sig).parameters[2:end]
    declared = Tuple{(p isa DataType && !Base.isvarargtype(p) ? p.name.wrapper : Any
    for p in slots)...}
    written = Base.rewrap_unionall(Tuple{slots...}, m.sig)
    bounded = typeintersect(written, declared)
    return bounded === Union{} ? written : bounded
end

# roots.tsv. A root of a function is a method that specializes no other method of it: the
# methods under a root are the same act on narrower types, and each root is a call form.
roots = String[]
for M in modules, name in names(M; all = true)

    isdefined(M, name) || continue
    f = getfield(M, name)
    f isa Function && parentmodule(f) === M && !startswith(String(name), "#") || continue
    signatures = [arguments(m) for m in methods(f) if parentmodule(m) in modules]
    length(signatures) > 1 || continue
    count = sum(eachindex(signatures)) do i
        !any(
            j -> j != i && signatures[i] <: signatures[j] &&
                 !(signatures[j] <: signatures[i]),
            eachindex(signatures))
    end
    push!(roots, join((string(nameof(M), ".", name), length(signatures), count), '\t'))
end
write(joinpath(@__DIR__, "roots.tsv"), join(sort!(roots), "\n"), "\n")

# public.tsv
public = String[]
for M in modules, name in names(M)

    name === nameof(M) || push!(public, string(nameof(M), ".", name))
end
write(joinpath(@__DIR__, "public.tsv"), join(sort!(public), "\n"), "\n")

println(length(complexity), " definitions over a limit, ", length(roots),
    " functions with more than one method, ", length(public), " public names")
