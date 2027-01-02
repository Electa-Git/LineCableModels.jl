# Documenter renders each paragraph of a page or a docstring on one line. Several Vale rules
# match a phrase only within one line, so a hard wrap in the source hides it. This script
# gives Vale a copy of each input with every prose paragraph joined onto its first line. It
# then reports each alert at its line and column in the input.
#
# Usage: `julia --startup-file=no vale-unwrapped.jl --config=<vale.ini> [flag...] file...`.
# An argument that starts with a hyphen goes to Vale. The other arguments are the inputs,
# under the current directory. The environment variable `VALE` gives the path of the binary,
# `vale` by default. The output is one line per alert,
# `path:line:column:severity:check:message`, and the exit status is the status of Vale.
# The last line on stderr is the summary sentence of Vale, which counts the inputs.
#
# The copy of a Markdown or Quarto file joins the whole file, less its YAML front matter. A
# line of colons, which opens or closes a div of Pandoc, ends a paragraph and keeps its line.
# The copy of a Julia file joins its docstrings, its `#=` blocks and its runs of `#` comments.
# Vale reads an input of another kind as it is. A copy has the line count of its input, since
# each joined line leaves a blank line in its place. The code stays on its lines for the
# tree-sitter view of Vale.
#
# The copy leaves the body of an admonition as it is, since its indentation under `!!!`
# makes it code. It also leaves as they are the docstrings that have text on the line of
# their opening quotes. The tokens come from `Base.JuliaSyntax`, which Base vendors but does
# not declare public. The tokenizer is the same from Julia 1.10 to 1.12, the version that CI
# runs. Where Vale places an alert at column 1 of a joined line, the script reports column 1
# of the first line of its paragraph.
#
# The file `.github/waivers.toml` lists waivers, and the environment variable `WAIVERS` gives
# the path of another such file. A file that does not exist counts as one without entries.
# The script reads the entries whose `tool` is `vale`. An entry waives each alert of its
# `rule` in its `file` whose paragraph contains its `text`. The paragraph is the joined line
# of the copy, or the line of the alert in an input of another kind. Both sides of the
# comparison count a run of whitespace as one space.
#
# On an input `.html`, whatever its path, an entry also waives each alert of its `rule` whose
# line contains its `text`. Such an input is a page that Documenter builds from a source.
# There the comparison first drops the HTML tags and the backticks and decodes the entities
# on both sides. Whether an entry is stale depends on the alerts of its own file alone. A
# page's alert counts only for an entry whose `file` is that page.
#
# The script does not print a waived alert. When it waives every error of Vale, its exit
# status is 0. An entry for an input is stale when no alert of that input matches it. The
# script reports a stale entry as an error `Waiver.Stale` at line 1 of its file. Before the
# summary, stderr gives the count of waived alerts. An entry that lacks a key, or that has an
# unknown `kind`, stops the script. When Vale fails to run, the script does not call
# an entry stale, and its exit status is that of Vale.

using Base.JuliaSyntax: tokenize, kind, @K_str
using TOML

const FENCE = r"^\s*(```|~~~)"
# The first line of a block other than a paragraph.
const BLOCK = r"^\s*(#{1,6}(\s|$)|[-*+]\s|\d+[.)]\s|\||>|!!!|:::|<|\[[^\]]+\]:|\$\$|[=-]+\s*$|\$\(\w+\)\s*$)"
# The first line of a block that takes no continuation line. List items and quotes take one.
const CLOSED = r"^\s*(#{1,6}(\s|$)|\||!!!|:::|<|\[[^\]]+\]:|\$\$|[=-]+\s*$|\$\(\w+\)\s*$)"
# The text before the opening quotes of a docstring, on their line.
const DOCOPEN = r"^\s*(@doc\s+)?(raw)?$"

indentation(line) = length(line) - length(lstrip(line))
hardbreak(line) = endswith(line, "  ") || endswith(line, "\\")

"""
Index of the paragraph line that each Markdown line continues. A line that starts a block
gets its own index. So does a blank line or a line of code.
"""
function paragraph_heads(lines)
    heads = collect(eachindex(lines))
    fenced = false
    head = 0 # first line of the open paragraph or list item, 0 when none is open
    for (i, line) in enumerate(lines)
        if occursin(FENCE, line)
            fenced = !fenced
            head = 0
        elseif fenced || isempty(strip(line))
            head = 0
        elseif head > 0 && !occursin(BLOCK, line) && !hardbreak(lines[i - 1])
            heads[i] = head
        elseif head == 0 && indentation(line) >= 4 && !occursin(BLOCK, line)
            head = 0 # indented code
        else
            head = occursin(CLOSED, line) ? 0 : i
        end
    end
    return heads
end

"""
Lines of prose in a source. `markdown` is the Markdown text of each line in `rows`. A line
becomes `emptied` once its words move to the first line of their paragraph.
"""
struct ProseRegion
    rows::Vector{Int}
    markdown::Vector{String}
    emptied::Vector{String}
end

"""
The lines of a docstring or of a `#=` block, less the indentation they share.
"""
function body_region(lines, rows)
    shared = minimum((indentation(lines[k]) for k in rows if !isempty(strip(lines[k]))); init = 0x7fff)
    markdown = [String(chop(lines[k]; head = min(shared, indentation(lines[k])), tail = 0))
                for k in rows]
    return ProseRegion(collect(rows), markdown, fill("", length(rows)))
end

"""
The bodies of the docstrings and `#=` blocks of a Julia source, and its runs of whole-line
`#` comments.
"""
function prose_regions(src::String, lines::Vector{String})
    bytes = codeunits(src)
    starts = [1; findall(==(UInt8('\n')), bytes) .+ 1]
    row(byte) = searchsortedlast(starts, byte)
    before(byte) = String(bytes[starts[row(byte)]:(byte - 1)])
    regions = ProseRegion[]
    comments = Tuple{Int, String, String}[] # row, indentation, text after the hash
    opening = nothing
    for t in tokenize(src)
        b = first(t.range)
        if kind(t) == K"\"\"\""
            if opening === nothing
                opening = t
                continue
            end
            first_row, last_row = row(first(opening.range)) + 1, row(b) - 1
            if occursin(DOCOPEN, before(first(opening.range))) &&
               bytes[last(opening.range) + 1] == UInt8('\n') && last_row >= first_row
                push!(regions, body_region(lines, first_row:last_row))
            end
            opening = nothing
        elseif kind(t) == K"Comment" && opening === nothing && isempty(strip(before(b)))
            text = String(bytes[t.range])
            if startswith(text, "#=")
                first_row, last_row = row(b) + 1, row(last(t.range)) - 1
                if last_row >= first_row && strip(lines[first_row - 1]) == "#=" &&
                   strip(lines[last_row + 1]) == "=#"
                    push!(regions, body_region(lines, first_row:last_row))
                end
            elseif text == "#" || startswith(text, "# ")
                words = chop(text; head = min(2, length(text)), tail = 0)
                push!(comments, (row(b), before(b), words))
            end
        end
    end
    # A run of comments is a sequence of consecutive rows at one indentation.
    run = Tuple{Int, String, String}[]
    function close_run()
        isempty(run) && return
        markdown, emptied = [c[3] for c in run], [c[2] * "#" for c in run]
        push!(regions, ProseRegion(first.(run), markdown, emptied))
        empty!(run)
    end
    for c in comments
        !isempty(run) && (c[1] != run[end][1] + 1 || c[2] != run[end][2]) && close_run()
        push!(run, c)
    end
    close_run()
    return regions
end

"""
Join each paragraph of `region` onto its first line in `lines`. Each entry of `pieces[row]`
gives a column of the copied line and the source row and column of the text there.
"""
function unwrap!(lines, pieces, region::ProseRegion)
    heads = paragraph_heads(region.markdown)
    for (k, row) in enumerate(region.rows)
        heads[k] == k && continue
        head = region.rows[heads[k]]
        words = lstrip(region.markdown[k])
        lines[head] = rstrip(lines[head])
        column = length(lines[row]) - length(words) + 1
        push!(pieces[head], (length(lines[head]) + 2, row, column))
        lines[head] *= " " * words
        lines[row] = region.emptied[k]
    end
end

"""
Write the unwrapped copy of `path` to `copied`. Return the lines of the copy and their
column map.
"""
function write_unwrapped(path, copied)
    src = read(path, String)
    lines = String.(split(src, '\n'))
    pieces = [[(1, row, 1)] for row in eachindex(lines)]
    regions = if endswith(path, ".md") || endswith(path, ".qmd")
        # The YAML front matter of a page keeps its lines.
        front = lines[1] == "---" ? something(findnext(==("---"), lines, 2), 0) : 0
        rows = (front + 1):lastindex(lines)
        [ProseRegion(collect(rows), lines[rows], fill("", length(rows)))]
    else
        prose_regions(src, copy(lines))
    end
    foreach(region -> unwrap!(lines, pieces, region), regions)
    mkpath(dirname(copied))
    write(copied, join(lines, '\n'))
    return lines, pieces
end

const WAIVER_KEYS = ("tool", "rule", "file", "text", "kind", "reason")
const WAIVER_KINDS = ("misfire", "exception")

"""
`text` with each run of whitespace as one space and none at its ends.
"""
collapsed(text) = replace(strip(text), r"\s+" => " ")

"""
`text` without its HTML tags and backticks, with its entities decoded.
"""
function unmarked(text)
    text = replace(text, r"<[^>]*>" => "")
    text = replace(text, "&lt;" => "<", "&gt;" => ">", "&amp;" => "&", "&quot;" => "\"",
        "&#39;" => "'", "&nbsp;" => " ")
    return replace(text, '`' => "")
end

"""
The entries of the waiver file `path` whose tool is Vale. Each holds its `text` collapsed,
and under `page` its text unmarked and collapsed.
"""
function vale_waivers(path)
    isfile(path) || return Dict{String, String}[]
    entries = get(TOML.parsefile(path), "waiver", Dict{String, Any}[])
    entries isa Vector || error("$path: `waiver` is not a list of tables `[[waiver]]`")
    waivers = Dict{String, String}[]
    for (i, entry) in enumerate(entries)
        entry isa AbstractDict || error("$path: waiver $i is not a table")
        name = "$path: waiver $i ($(get(entry, "rule", "no rule")) in $(get(entry, "file", "no file")))"
        for key in WAIVER_KEYS
            haskey(entry, key) || error("$name has no key `$key`")
            entry[key] isa String || error("$name: `$key` is not a string")
        end
        entry["kind"] in WAIVER_KINDS ||
            error("$name: kind \"$(entry["kind"])\" is none of $(join(WAIVER_KINDS, ", "))")
        entry["tool"] == "vale" || continue
        waiver = Dict{String, String}(key => entry[key] for key in WAIVER_KEYS)
        waiver["page"] = collapsed(unmarked(waiver["text"]))
        waiver["text"] = collapsed(waiver["text"])
        push!(waivers, waiver)
    end
    return waivers
end

"""
The row and column in the source of the text at `column` of the copied line `row`.
"""
function source_location(pieces, row, column)
    piece = findlast(p -> p[1] <= column, pieces[row])
    start, source_row, source_column = pieces[row][piece]
    return source_row, source_column + column - start
end

# Vale writes one record per alert, and the character 0x1E ends each one. A message quotes
# its match, and a match can span two lines.
const TEMPLATE = """
{{- range .Files}}{{- \$path := .Path -}}{{- range .Alerts -}}
{{ \$path }}\t{{ .Line }}\t{{ index .Span 0 }}\t{{ .Severity }}\t{{ .Check }}\t{{ .Message }}\x1e
{{- end -}}{{- end -}}
"""

"""
The count `n` and its noun, singular for one, as Vale writes them.
"""
counted(n, noun) = n == 1 ? "1 $noun" : "$n $(noun)s"

function main(args)
    flags = filter(startswith("-"), args)
    inputs = filter(!startswith("-"), args)
    any(startswith("--output"), flags) && error("vale-unwrapped.jl sets the output of Vale")
    waivers = vale_waivers(get(ENV, "WAIVERS", joinpath(dirname(@__DIR__), "waivers.toml")))
    return mktempdir() do temporary
        mirror = realpath(temporary)
        maps = Dict{String, Tuple{String, Vector{String}, Vector{Vector{NTuple{3, Int}}}}}()
        targets = String[]
        relatives = Set{String}()
        for input in inputs
            relative = relpath(abspath(input), pwd())
            startswith(relative, "..") && error("$input is outside the current directory")
            push!(relatives, relative)
            if endswith(input, ".md") || endswith(input, ".qmd") || endswith(input, ".jl")
                copied = joinpath(mirror, relative)
                maps[copied] = (relative, write_unwrapped(input, copied)...)
                push!(targets, copied)
            else
                push!(targets, input)
            end
        end
        template = joinpath(mirror, "alerts.tmpl")
        write(template, TEMPLATE)
        vale = get(ENV, "VALE", "vale")
        process = open(pipeline(ignorestatus(`$vale $flags --output=$template $targets`); stderr))
        records = split(read(process, String), '\x1e'; keepempty = false)
        wait(process)
        # Without the alerts of Vale every waiver would look stale.
        if process.exitcode > 1
            println(
                stderr, "Vale did not run, and no input was checked. In a new clone or ",
                "worktree, run `vale sync --no-global --config=.github/prose/vale.ini` first.")
            return process.exitcode
        end
        counts = Dict("error" => 0, "warning" => 0, "suggestion" => 0)
        sources = Dict{String, Vector{String}}() # lines of the inputs of other kinds
        uses = zeros(Int, length(waivers)) # alerts that each waiver clears
        waived = 0
        waived_errors = 0
        for record in records
            path, row, column, severity, check, message = split(record, '\t'; limit = 6)
            row, column = parse(Int, row), parse(Int, column)
            if haskey(maps, path)
                path, lines, pieces = maps[path]
                relative, paragraph = path, lines[row]
                row, column = source_location(pieces, row, column)
            else
                relative = relpath(abspath(path), pwd())
                paragraph = get!(() -> readlines(path), sources, path)[row]
            end
            page = endswith(relative, ".html")
            matches = findall(w -> w["rule"] == check && (page || w["file"] == relative),
                waivers)
            if !isempty(matches)
                text = collapsed(page ? unmarked(paragraph) : paragraph)
                filter!(k -> occursin(waivers[k][page ? "page" : "text"], text), matches)
            end
            if !isempty(matches)
                # A source's alert is a use of the entries that waive it, and a page's alert only
                # of an entry whose `file` is that page.
                uses[filter(k -> !page || waivers[k]["file"] == relative, matches)] .+= 1
                waived += 1
                waived_errors += severity == "error"
                continue
            end
            counts[severity] = get(counts, severity, 0) + 1
            println("$path:$row:$column:$severity:$check:", replace(message, '\n' => ' '))
        end
        stale = [w for (w, n) in zip(waivers, uses) if n == 0 && w["file"] in relatives]
        for w in stale
            println(
                "$(w["file"]):1:1:error:Waiver.Stale:$(w["rule"]): no finding of this rule ",
                "in a paragraph with \"$(first(w["text"], 60))\"")
        end
        # Flush the alerts first, so that a stream that joins the two outputs ends with the
        # summary.
        flush(stdout)
        waived > 0 && println(stderr, "waived: $waived")
        counts["error"] += length(stale)
        severities = ("error", "warning", "suggestion")
        alerts = join((counted(counts[k], k) for k in severities), ", ", " and ")
        println(stderr, alerts, " in ", counted(length(targets), "file"), ".")
        # Vale exits with 1 when it reports an error alert.
        status = process.exitcode
        if status == 1 && waived_errors > 0 && counts["error"] == 0
            status = 0
        end
        return isempty(stale) ? status : max(status, 1)
    end
end

exit(main(ARGS))
