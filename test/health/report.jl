# The health report of the package. It writes four files beside itself, and a change of the
# package shows in them as a diff. Usage: `julia --project=test/health test/health/report.jl`.
#
# - `complexity.tsv` has one line `metric value definition file` for each definition over the
#   limit of a metric of CodeComplexity.
# - `roots.tsv` has one line `function methods roots` for each function of the package with
#   more than one method, where the last two are counts.
# - `public.tsv` has one line for each public name of each module.
# - `size.tsv` has one line of counts for each module of `src/` and `ext/`, under a header,
#   and a last line of their sums. Its columns are read together, never one alone.
#
# The report reads `src/` and `ext/` as text and the method tables of the loaded package. It
# fails no test.
using CodeComplexity
using JuliaSyntax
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

# size.tsv. A file belongs to the module that it opens, or else to the module of its folder
# or of the nearest folder above it. The columns of a module:
# - `tokens`: the tokens of its code, without docstrings and comments.
# - `definitions`: its definitions of functions, local ones included, by CodeComplexity.
# - `functions`, `types`, `constants`: the distinct names that it defines, where a method of
#   a function of another module defines no name.
# - `cognitive`, `cyclomatic`: the complexity summed over its definitions.
# - `imported`: the distinct names of another module of the package that it imports by name
#   or reads qualified, as `Module.name`.
files = [joinpath(dir, file) for top in ("src", "ext")
         for (dir, _, names) in walkdir(joinpath(PACKAGE, top))
         for file in names if endswith(file, ".jl")]
opened = Dict(file => m[1]
for file in files
for m in (match(r"^(?:bare)?module\s+(\w+)"m, read(file, String)),) if m !== nothing)
folders = Dict(dirname(file) => name for (file, name) in opened)
modulenames = Set(values(opened))
counts = Dict{String, Vector{Int}}()
vocabulary = Dict{String, NTuple{4, Set{String}}}()
for file in files
    folder = dirname(file)
    while !haskey(opened, file) && !haskey(folders, folder)
        folder = dirname(folder)
    end
    owner = get(opened, file, get(folders, folder, ""))
    text = read(file, String)
    tree = parseall(SyntaxNode, text; ignore_errors = true)
    docs = UnitRange{Int}[]
    functions, types,
    constants,
    imported = get!(vocabulary, owner) do
        return (Set{String}(), Set{String}(), Set{String}(), Set{String}())
    end
    stack = [tree]
    while !isempty(stack)
        node = pop!(stack)
        k = kind(node)
        kids = JuliaSyntax.haschildren(node) ? JuliaSyntax.children(node) : SyntaxNode[]
        leaves = [kid for kid in kids if kind(kid) == K"Identifier"]
        if k == K"doc"
            push!(docs, JuliaSyntax.byte_range(first(kids)))
        elseif k in (K"struct", K"abstract", K"const")
            # The first identifier of the head, under `<:`, `{}` and `=`.
            head = first(kids)
            while kind(head) != K"Identifier" && JuliaSyntax.haschildren(head)
                head = first(JuliaSyntax.children(head))
            end
            kind(head) == K"Identifier" &&
                push!(k == K"const" ? constants : types, string(head.val))
        elseif k in (K"using", K"import") && kind(first(kids)) == K":"
            path, names... = JuliaSyntax.children(first(kids))
            source = string(last([leaf.val
                                  for leaf in JuliaSyntax.children(path)
                                  if kind(leaf) == K"Identifier"]))
            source in modulenames && source != owner &&
                foreach(names) do name
                    leaf = first(JuliaSyntax.children(name))
                    kind(leaf) == K"Identifier" &&
                        push!(imported, source * "." * string(leaf.val))
                end
        elseif k == K"." && length(leaves) == 2
            source, name = string(leaves[1].val), string(leaves[2].val)
            source in modulenames && source != owner && !(name in modulenames) &&
                push!(imported, source * "." * name)
        end
        append!(stack, kids)
    end
    row = get!(() -> zeros(Int, 4), counts, owner)
    row[1] += count(
        t -> !(kind(t) in (K"Whitespace", K"Comment", K"NewlineWs")) &&
             !any(d -> first(t.range) in d, docs),
        JuliaSyntax.tokenize(text))
    cognitive = measure_file(CognitiveComplexity(), file)
    for definition in cognitive.functions
        occursin("anonymous", definition.name) && continue
        row[2] += 1
        occursin('.', definition.name) || push!(functions, definition.name)
    end
    row[3] += cognitive.total_value
    row[4] += measure_file(CyclomaticComplexity(), file).total_value
end
table = [Any[name; counts[name][1:2]; collect(length.(vocabulary[name][1:3]));
             counts[name][3:4]; length(vocabulary[name][4])]
         for name in sort!(collect(keys(counts)))]
push!(table, ["total"; [sum(row[i] for row in table) for i in 2:9]])
header = join(
    ("module", "tokens", "definitions", "functions", "types", "constants",
        "cognitive", "cyclomatic", "imported"),
    '\t')
lines = [header; [join(row, '\t') for row in table]]
write(joinpath(@__DIR__, "size.tsv"), join(lines, "\n"), "\n")

println(length(complexity), " definitions over a limit, ", length(roots),
    " functions with more than one method, ", length(public), " public names, ",
    last(table)[2], " tokens of code")
