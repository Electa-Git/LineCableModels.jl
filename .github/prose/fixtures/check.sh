#!/usr/bin/env bash
# Verify CLI exit status, rendered exclusions, and source selection.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
vale_args=(--no-global --config="$root/.github/prose/vale.ini" --output=JSON)
cspell_args=(lint --root="$scratch" --config="$root/.github/prose/cspell.json" --no-progress --no-cache)

# An advisory modal finding must remain visible without failing the command.
printf 'The result should match.\n' > "$scratch/advisory.md"
vale "${vale_args[@]}" "$scratch/advisory.md" > "$scratch/advisory.json"
grep -Fq 'STE.Modals' "$scratch/advisory.json"

cat > "$scratch/scientific.md" <<'MARKDOWN'
Apply the boundary conditions in the canonical basis.

Window closure stops the event loop.

The Etch Competence Hub uses HTTP/TLS.

The component's objective is identical to the optimum remainder.

The result is equivalent.
MARKDOWN
vale "${vale_args[@]}" "$scratch/scientific.md" > "$scratch/scientific.json"

printf 'provenance\n' > "$scratch/invalid.md"
if vale "${vale_args[@]}" "$scratch/invalid.md" > "$scratch/invalid.json"; then
    echo 'Vale accepted a forbidden word.' >&2
    exit 1
else
    test "$?" -eq 1
fi
grep -Fq 'Project.BannedTerms' "$scratch/invalid.json"

cat > "$scratch/rendered.html" <<'HTML'
<html><body><nav class="docs-sidebar">provenance</nav>
<article class="content"><code>contract</code>
<span class="math-container">closure</span>
<p>Apply the boundary conditions in the canonical basis.</p>
<article class="docstring"><p>provenance</p></article></article></body></html>
HTML
if vale "${vale_args[@]}" "$scratch/rendered.html" > "$scratch/rendered.json"; then
    echo 'Vale missed a rendered docstring.' >&2
    exit 1
else
    test "$?" -eq 1
fi
test "$(grep -c '"Check": "Project.BannedTerms"' "$scratch/rendered.json")" -eq 1
if grep -Fq 'Project.Closure' "$scratch/rendered.json"; then
    echo 'Vale read the text of a math container.' >&2
    exit 1
fi

# Generated binding labels and typed field labels retain their punctuation.
cat > "$scratch/fields.html" <<'HTML'
<details class="docstring"><summary><code>f</code> — Function</summary>
<section><ul><li><p><code>x::Float64</code>: Physical length. Read this: Ordinary text.</p></li></ul>
<ul><li><code>y::Float64</code>: Physical length.</li></ul>
<p>Read the file; contract</p></section></details>
HTML
if vale "${vale_args[@]}" "$scratch/fields.html" > "$scratch/fields.json"; then
    exit 1
fi
if grep -Fq 'Project.EmDashUsage' "$scratch/fields.json"; then
    echo 'Vale flagged the dash of a generated binding label.' >&2
    exit 1
fi
test "$(grep -c '"Check": "Project.ColonUsage"' "$scratch/fields.json")" -eq 1
grep -Fq '"Match": ": Ordinary"' "$scratch/fields.json"
grep -Fq 'Project.Semicolons' "$scratch/fields.json"
grep -Fq 'Project.BannedTerms' "$scratch/fields.json"

# The cap of 20 words on a list item holds in a Markdown file. A docstring is exempt from it, in its
# source and on a page of the build. The cap of 25 words on a sentence holds in all three.
item='`radius`: Outer radius of the conductor that the first argument gives, from the center of the core to the outside of the wires.'
long='`x`: Value that the function reads from the first file, then from the second file, then from the third file, and writes to the last file of the list of the caller.'
printf -- '- %s\n- %s\n' "$item" "$long" > "$scratch/items.md"
printf '"""\n    f(x)\n\nReturn the value.\n\n- %s\n- %s\n"""\nf(x) = x\n' "$item" "$long" > "$scratch/items.jl"
printf '<details class="docstring"><section><ul><li>%s</li><li>%s</li></ul></section></details>\n' "$item" "$long" > "$scratch/items.html"
for input in items.md items.jl items.html; do
    vale "${vale_args[@]}" "$scratch/$input" > "$scratch/$input.json" || true
    test "$(grep -c '"Check": "Project.SentenceLength"' "$scratch/$input.json")" -eq 1
done
test "$(grep -c '"Check": "Project.ProcedureLength"' "$scratch/items.md.json")" -eq 2
if grep -Fq 'Project.ProcedureLength' "$scratch/items.jl.json" "$scratch/items.html.json"; then
    echo 'Vale applied the cap on a list item to a docstring.' >&2
    exit 1
fi

# "Therefore" is accepted on a page of physics or mathematics alone. "Moreover" is refused on every page.
mkdir "$scratch/theory"
for input in fem.md theory/earth.md computing.md; do
    printf 'The field outside is therefore zero.\n\nMoreover, the screen is thin.\n' > "$scratch/$input"
    vale "${vale_args[@]}" "$scratch/$input" > "$scratch/$input.json" || true
done
test "$(grep -c '"Check": "Project.FormalTransitions"' "$scratch/fem.md.json")" -eq 1
test "$(grep -c '"Check": "Project.FormalTransitions"' "$scratch/theory/earth.md.json")" -eq 1
test "$(grep -c '"Check": "ai-tells.FormalTransitions"' "$scratch/computing.md.json")" -eq 2

cat > "$scratch/signature.jl" <<'JULIA'
"""
    f(x; contract=1)

Read the file; check its contents.
"""
f(x; contract=1) = x
JULIA
if vale "${vale_args[@]}" "$scratch/signature.jl" > "$scratch/signature.json"; then
    exit 1
fi
test "$(grep -c '"Check": "Project.Semicolons"' "$scratch/signature.json")" -eq 1
if grep -Fq 'Project.BannedTerms' "$scratch/signature.json"; then
    echo 'Vale read the signature line of a docstring.' >&2
    exit 1
fi

# Constant fields are valid Julia syntax that the bundled grammar cannot parse.
# Documentation must remain visible around such declarations.
cat > "$scratch/modern.jl" <<'JULIA'
"""
$(TYPEDEF)

contract
"""
mutable struct Sample
    const value::Int
end
"""
$(TYPEDSIGNATURES)

provenance
"""
f(x) = x
JULIA
if vale "${vale_args[@]}" "$scratch/modern.jl" > "$scratch/modern.json"; then
    exit 1
fi
grep -Fq '"Line": 4' "$scratch/modern.json"
# Check the later docstring independently of the earlier error.
sed 's/^contract$/A physical field./' "$scratch/modern.jl" > "$scratch/modern-function.jl"
if vale "${vale_args[@]}" "$scratch/modern-function.jl" > "$scratch/modern-function.json"; then
    exit 1
fi
grep -Fq '"Match": "provenance"' "$scratch/modern-function.json"
grep -Fq '"Line": 12' "$scratch/modern-function.json"

# vale-unwrapped.jl reports what a hard wrap hides from Vale, at its line and column in the
# source. Code and tables stay as Vale reads them, and so do inputs of other kinds. The
# script reads its inputs under the current directory.
unwrapped_dir="$scratch/unwrapped"
mkdir "$unwrapped_dir"
unwrapped_args=(--no-global --config="$root/.github/prose/vale.ini")
plain() { (cd "$unwrapped_dir" && vale "${unwrapped_args[@]}" --output=line "$@" || true); }
unwrapped() {
    (cd "$unwrapped_dir" && julia --startup-file=no "$root/.github/prose/vale-unwrapped.jl" \
        "${unwrapped_args[@]}" "$@" 2> /dev/null || true)
}

# A docstring with a line break inside a pair of parallel sentences.
cat > "$unwrapped_dir/docstring.jl" <<'JULIA'
"""
$(TYPEDSIGNATURES)

Return whether `shape`, or the set `shapes`, fills an annulus about the center. Its area
is then that of the annulus between its least `distance` and its greatest `support`. The
comparison takes `nominal` values and the relative tolerance of `isapprox`. A centered
circle or annulus fills one. A course of wires does not. A row of strips does not either.
"""
function isannular(shapes::AbstractVector{<:AbstractShape})
    return isapprox(nominal(sum(area, shapes)), 1.0)
end
JULIA
if plain docstring.jl | grep -Fq StackedAnaphora; then
    echo 'Vale matched the wrapped docstring across its line break.' >&2
    exit 1
fi
unwrapped docstring.jl | grep -Fq 'docstring.jl:6:77:error:Project.StackedAnaphora:'

# A run of comments, a Literate block, a field docstring and a multibyte character.
cat > "$unwrapped_dir/remarks.jl" <<'JULIA'
# The comparison takes values. A centered
# circle or annulus fills one. A course of wires does not. A row of strips does not either.
x = 1

#=
## Materials

The comparison takes π values. A centered
circle or annulus fills one. A course of wires does not. A row of strips does not either.
=#
struct Sample
    """
    The comparison takes values. A centered
    circle or annulus fills one. A course of wires does not. A row of strips does not either.
    """
    value::Int
end
JULIA
if plain remarks.jl | grep -Fq StackedAnaphora; then
    echo 'Vale matched the wrapped remarks across their line breaks.' >&2
    exit 1
fi
unwrapped remarks.jl > "$scratch/remarks.txt"
grep -Fq 'remarks.jl:1:32:error:Project.StackedAnaphora:' "$scratch/remarks.txt"
grep -Fq 'remarks.jl:8:32:error:Project.StackedAnaphora:' "$scratch/remarks.txt"
grep -Fq 'remarks.jl:13:34:error:Project.StackedAnaphora:' "$scratch/remarks.txt"
test "$(wc -l < "$scratch/remarks.txt")" -eq 3

# Tables, fenced code, signatures and ordinary strings keep their lines.
cat > "$unwrapped_dir/blocks.jl" <<'JULIA'
"""
    f(x; provenance = 1)

| A centered | circle or annulus fills one. |
|---|---|
| A course of wires | does not. |

```julia
A centered
circle or annulus fills one. A course of wires does not.
```
"""
f(x; provenance = 1) = x
template = """
A centered
circle or annulus fills one. A course of wires does not.
"""
JULIA
test -z "$(unwrapped blocks.jl)"

# A list item in Markdown, as GitHub renders it.
cat > "$unwrapped_dir/list.md" <<'MARKDOWN'
- **Cable modeling:** Detailed representation of solid and stranded conductors,
  with round wires or rectangular strands laid on helices.
MARKDOWN
if plain list.md | grep -Fq ColonUsage; then
    echo 'Vale matched the wrapped list item across its line break.' >&2
    exit 1
fi
unwrapped list.md | grep -Fq 'list.md:1:19:error:Project.ColonUsage:'

# A Quarto page. Its front matter and the lines of its divs keep their lines, and Vale reads no
# path of an image.
cat > "$unwrapped_dir/page.qmd" <<'QUARTO'
---
title: "A page"
image: ../../assets/logo.svg
---

::: {.notes}
The comparison takes values. A centered
circle or annulus fills one. A course of wires does not.
:::
::: {.panel}
Text.
:::
QUARTO
if plain page.qmd | grep -Fq StackedAnaphora; then
    echo 'Vale matched the wrapped paragraph of a Quarto page across its line break.' >&2
    exit 1
fi
unwrapped page.qmd > "$scratch/page.txt"
grep -Fq 'page.qmd:7:30:error:ai-tells.StackedAnaphora:' "$scratch/page.txt"
test "$(wc -l < "$scratch/page.txt")" -eq 1

# Vale reads an input of another kind as it is, with the alerts of a plain run.
printf '<html><body><p>The value has provenance.</p></body></html>\n' > "$unwrapped_dir/page.html"
test "$(unwrapped page.html | cut -d: -f1-3,5)" = "$(plain page.html | cut -d: -f1-4)"

# The exit status is that of Vale.
printf 'The result matches.\n' > "$unwrapped_dir/clean.md"
(cd "$unwrapped_dir" && julia --startup-file=no "$root/.github/prose/vale-unwrapped.jl" \
    "${unwrapped_args[@]}" clean.md 2> /dev/null)
if (cd "$unwrapped_dir" && julia --startup-file=no "$root/.github/prose/vale-unwrapped.jl" \
    "${unwrapped_args[@]}" page.html > /dev/null 2>&1); then
    echo 'An error alert left the exit status at 0.' >&2
    exit 1
else
    test "$?" -eq 1
fi
# The summary on stderr is the sentence of Vale for the same inputs, less its leading mark.
for input in page.html clean.md; do
    expected=$( (cd "$unwrapped_dir" && vale "${unwrapped_args[@]}" --no-color "$input" 2>&1 || true) | tail -n 1)
    actual=$( (cd "$unwrapped_dir" && julia --startup-file=no "$root/.github/prose/vale-unwrapped.jl" \
        "${unwrapped_args[@]}" "$input" 2>&1 > /dev/null || true) | tail -n 1)
    test "$actual" = "${expected#* }"
done
# In a stream that joins both outputs, as the log of CI does, every alert comes before the
# summary.
for i in $(seq 1 3000); do printf 'It has provenance.\n\n'; done > "$unwrapped_dir/many.md"
(cd "$unwrapped_dir" && julia --startup-file=no "$root/.github/prose/vale-unwrapped.jl" \
    "${unwrapped_args[@]}" many.md > "$scratch/many.txt" 2>&1 || true)
test "$(tail -n 1 "$scratch/many.txt")" = '3000 errors, 0 warnings and 0 suggestions in 1 file.'
test "$(grep -cxE 'many.md:[0-9]+:[0-9]+:error:Project.BannedTerms:.*' "$scratch/many.txt")" -eq 3000
# The path of the temporary directory can hold a parent step. The alerts keep the path of
# each input and its columns.
(cd "$unwrapped_dir" && TMPDIR="$unwrapped_dir/.." julia --startup-file=no \
    "$root/.github/prose/vale-unwrapped.jl" "${unwrapped_args[@]}" docstring.jl 2> /dev/null || true) |
    grep -q '^docstring.jl:6:77:error:Project.StackedAnaphora:'
grep -Fq 'run: bash .github/prose/check.sh "$RUNNER_TEMP/prose-reports"' "$root/.github/workflows/Docs.yml"

# A waiver accepts the alerts of its rule in its file whose paragraph contains its text. The
# variable WAIVERS points the script at the waiver file of each case. The status of a run
# goes to a file, since set -e stops at a failed command.
waivers_dir="$scratch/waivers"
mkdir "$waivers_dir"
waiver() { # file, rule, text, and the key that the entry leaves out
    for key in tool rule file text kind reason; do
        [ "$key" = "${4:-}" ] && continue
        case "$key" in
            tool) printf '[[waiver]]\ntool = "vale"\n' ;;
            rule) printf 'rule = "%s"\n' "$2" ;;
            file) printf 'file = "%s"\n' "$1" ;;
            text) printf "text = '''%s'''\n" "$3" ;;
            kind) printf 'kind = "misfire"\n' ;;
            reason) printf 'reason = "Two sentences of one subject."\n' ;;
        esac
    done
}
waived() { # waiver file, inputs
    local waivers=$1
    shift
    (cd "$unwrapped_dir" && WAIVERS="$waivers" julia --startup-file=no \
        "$root/.github/prose/vale-unwrapped.jl" "${unwrapped_args[@]}" "$@" \
        > "$waivers_dir/out.txt" 2> "$waivers_dir/err.txt" && echo 0 || echo "$?") > "$waivers_dir/status.txt"
}
anaphora='docstring.jl:6:77:error:Project.StackedAnaphora:'
# The script does not print a waived error, and its exit status is 0.
waiver docstring.jl Project.StackedAnaphora 'A course of wires does not.' > "$waivers_dir/waived.toml"
waived "$waivers_dir/waived.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -eq 0
test ! -s "$waivers_dir/out.txt"
test "$(tail -n 2 "$waivers_dir/err.txt")" = "waived: 1
0 errors, 0 warnings and 0 suggestions in 1 file."
# Without the waiver, the same input gives the alert and the status of Vale.
waived "$waivers_dir/none.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -eq 1
grep -Fq "$anaphora" "$waivers_dir/out.txt"
test "$(tail -n 1 "$waivers_dir/err.txt")" = '1 error, 0 warnings and 0 suggestions in 1 file.'
# The text of a waiver matches across a hard wrap of the source, in either of its forms.
waiver docstring.jl Project.StackedAnaphora 'tolerance of `isapprox`. A centered circle or annulus' > "$waivers_dir/wrapped.toml"
waiver docstring.jl Project.StackedAnaphora '`isapprox`.  A centered
    circle' >> "$waivers_dir/wrapped.toml"
waived "$waivers_dir/wrapped.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -eq 0
test ! -s "$waivers_dir/out.txt"
# The entry of a source waives the same alert on a page built from it, whose code is HTML.
# The page does not make an entry stale.
mkdir "$unwrapped_dir/build"
cat > "$unwrapped_dir/build/isannular.html" <<'HTML'
<html><body><article class="docstring"><section>
<p>Return whether <code>shape</code>, or the set <code>shapes</code>, fills an annulus about the center. Its area is then that of the annulus between its least <code>distance</code> and its greatest <code>support</code>. The comparison takes <code>nominal</code> values and the relative tolerance of <code>isapprox</code>. A centered circle or annulus fills one. A course of wires does not. A row of strips does not either.</p>
</section></article></body></html>
HTML
waived "$waivers_dir/none.toml" build/isannular.html
test "$(cat "$waivers_dir/status.txt")" -eq 1
grep -q '^build/isannular.html:2:[0-9]*:error:Project.StackedAnaphora:' "$waivers_dir/out.txt"
waived "$waivers_dir/wrapped.toml" build/isannular.html
test "$(cat "$waivers_dir/status.txt")" -eq 0
test ! -s "$waivers_dir/out.txt"
test "$(tail -n 2 "$waivers_dir/err.txt" | head -n 1)" = 'waived: 1'
# An entry whose `file` is a page waives an alert that exists on the page alone, and the
# entry is not stale. An entry of a source without an alert of its own is stale, even where
# its text waives the alert of a page.
waiver build/isannular.html Project.StackedAnaphora 'A course of wires does not.' > "$waivers_dir/page.toml"
waived "$waivers_dir/page.toml" build/isannular.html
test "$(cat "$waivers_dir/status.txt")" -eq 0
test ! -s "$waivers_dir/out.txt"
test "$(tail -n 2 "$waivers_dir/err.txt" | head -n 1)" = 'waived: 1'
waiver clean.md Project.StackedAnaphora 'A course of wires does not.' > "$waivers_dir/source.toml"
waived "$waivers_dir/source.toml" clean.md build/isannular.html
test "$(cat "$waivers_dir/status.txt")" -eq 1
test "$(cat "$waivers_dir/out.txt")" = 'clean.md:1:1:error:Waiver.Stale:Project.StackedAnaphora: no finding of this rule in a paragraph with "A course of wires does not."'
test "$(tail -n 2 "$waivers_dir/err.txt" | head -n 1)" = 'waived: 1'
# A waiver of another rule, or of a text outside the paragraph, leaves the alert. The entry
# of the input that waives no alert is stale and an error.
{
    waiver docstring.jl ai-tells.VerbTricolon 'A course of wires does not.'
    waiver docstring.jl Project.StackedAnaphora 'A course of cables does not.'
} > "$waivers_dir/stale.toml"
waived "$waivers_dir/stale.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -eq 1
grep -Fq "$anaphora" "$waivers_dir/out.txt"
grep -Fxq 'docstring.jl:1:1:error:Waiver.Stale:ai-tells.VerbTricolon: no finding of this rule in a paragraph with "A course of wires does not."' \
    "$waivers_dir/out.txt"
grep -Fxq 'docstring.jl:1:1:error:Waiver.Stale:Project.StackedAnaphora: no finding of this rule in a paragraph with "A course of cables does not."' \
    "$waivers_dir/out.txt"
test "$(tail -n 1 "$waivers_dir/err.txt")" = '3 errors, 0 warnings and 0 suggestions in 1 file.'
# A stale entry fails a run that Vale passes. Its line quotes the first 60 characters of
# its text.
waiver clean.md Project.BannedTerms 'The result matches, and the value of the result matches the value of the reference.' \
    > "$waivers_dir/clean.toml"
waived "$waivers_dir/clean.toml" clean.md
test "$(cat "$waivers_dir/status.txt")" -eq 1
test "$(cat "$waivers_dir/out.txt")" = 'clean.md:1:1:error:Waiver.Stale:Project.BannedTerms: no finding of this rule in a paragraph with "The result matches, and the value of the result matches the "'
# A new worktree lacks the packages of rules, and Vale does not run there. No entry is then
# stale. On 2027-01-01 a run in such a worktree called each waiver stale and gave no other error.
sed 's/^StylesPath = .*/StylesPath = absent/' "$root/.github/prose/vale.ini" > "$waivers_dir/vale.ini"
(cd "$unwrapped_dir" && WAIVERS="$waivers_dir/clean.toml" julia --startup-file=no \
    "$root/.github/prose/vale-unwrapped.jl" --no-global --config="$waivers_dir/vale.ini" clean.md \
    > "$waivers_dir/out.txt" 2> "$waivers_dir/err.txt" && echo 0 || echo "$?") > "$waivers_dir/status.txt"
test "$(cat "$waivers_dir/status.txt")" -eq 2
test ! -s "$waivers_dir/out.txt"
grep -Fq 'Vale did not run' "$waivers_dir/err.txt"
# The script does not judge an entry for a file outside the inputs or an entry of another
# tool.
{
    waiver other.md Project.BannedTerms 'The value has provenance.'
    waiver clean.md Project.BannedTerms 'The value has provenance.' | sed 's/^tool = "vale"$/tool = "cspell"/'
} > "$waivers_dir/unjudged.toml"
waived "$waivers_dir/unjudged.toml" clean.md
test "$(cat "$waivers_dir/status.txt")" -eq 0
test ! -s "$waivers_dir/out.txt"
# An entry with a key missing, or with an unknown kind, stops the script before Vale runs.
{
    waiver docstring.jl Project.StackedAnaphora 'A course of wires does not.'
    waiver docstring.jl Project.StackedAnaphora 'A course of wires does not.' reason
} > "$waivers_dir/missing.toml"
waived "$waivers_dir/missing.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -ne 0
test ! -s "$waivers_dir/out.txt"
grep -Fq 'missing.toml: waiver 2 (Project.StackedAnaphora in docstring.jl) has no key `reason`' "$waivers_dir/err.txt"
waiver docstring.jl Project.StackedAnaphora 'A course of wires does not.' | sed 's/"misfire"/"style"/' \
    > "$waivers_dir/kind.toml"
waived "$waivers_dir/kind.toml" docstring.jl
test "$(cat "$waivers_dir/status.txt")" -ne 0
grep -Fq 'kind.toml: waiver 1 (Project.StackedAnaphora in docstring.jl): kind "style" is none of misfire, exception' \
    "$waivers_dir/err.txt"

# waivers-added.jl prints a warning of GitHub Actions for each entry that a change adds to the
# waiver file, and nothing when it adds none.
added() { julia --startup-file=no "$root/.github/prose/waivers-added.jl" "$@"; }
waiver docstring.jl Project.StackedAnaphora 'A course of wires does not.' > "$waivers_dir/base.toml"
test -z "$(added "$waivers_dir/base.toml" "$waivers_dir/base.toml")"
{
    cat "$waivers_dir/base.toml"
    waiver clean.md Project.BannedTerms 'The result matches.'
    waiver docstring.jl Project.StackedAnaphora 'A centered circle'
} > "$waivers_dir/change.toml"
test "$(added "$waivers_dir/base.toml" "$waivers_dir/change.toml")" = '::warning file=.github/waivers.toml,title=Waiver added::vale Project.BannedTerms in clean.md: Two sentences of one subject.
::warning file=.github/waivers.toml,title=Waiver added::vale Project.StackedAnaphora in docstring.jl: Two sentences of one subject.'
test -z "$(added "$waivers_dir/change.toml" "$waivers_dir/base.toml")"
test -z "$(added "$waivers_dir/change.toml" "$waivers_dir/none.toml")"
test "$(added "$waivers_dir/none.toml" "$waivers_dir/change.toml" | wc -l)" -eq 3
grep -Fq 'julia --startup-file=no .github/prose/waivers-added.jl "$base" .github/waivers.toml' \
    "$root/.github/workflows/Docs.yml"

# Known misspellings fail; unfamiliar names and identifiers are accepted.
printf '"""Read and recieve the result."""\nf() = 1\n' > "$scratch/unpublished.jl"
if cspell "${cspell_args[@]}" "$scratch/unpublished.jl" > "$scratch/spelling.log" 2>&1; then
    echo 'cspell missed an unpublished docstring.' >&2
    exit 1
else
    test "$?" -eq 1
fi
grep -Fq 'Unknown word (recieve)' "$scratch/spelling.log"
grep -Fq 'receive' "$scratch/spelling.log"
printf '# Compute the admittance with GetDP.\n' > "$scratch/science.jl"
cspell "${cspell_args[@]}" "$scratch/science.jl"

cat > "$scratch/names.md" <<'MARKDOWN'
Fatou and Quorvexium check source files.
The names jolars, fatou, kwarg, badconfig, numchildren, cconvert and relint are accepted.
An unknown word such as prosezztypo has no known correction.
MARKDOWN
cat > "$scratch/names.jl" <<'JULIA'
using Fatou
badconfig = kwarg(numchildren(node), cconvert(value))
relint(badconfig)
JULIA
cat > "$scratch/names.yml" <<'YAML'
- name: Install Fatou
  uses: jolars/fatou-action
YAML
cat > "$scratch/names.toml" <<'TOML'
[lint]
select = ["kwarg-default-mismatch"]
TOML
cspell "${cspell_args[@]}" "$scratch/names.md" "$scratch/names.jl" \
    "$scratch/names.yml" "$scratch/names.toml"

# GitHub places this repository under directories ending in .jl. The bundled
# Julia override must not replace the language inferred from each filename.
checkout="$scratch/LineCableModels.jl/LineCableModels.jl"
mkdir -p "$checkout"
cat > "$checkout/example.sh" <<'SHELL'
#!/usr/bin/env bash
case value in
    value) ;;
esac
SHELL
printf 'document.addEventListener("mouseout", () => {});\n' > "$checkout/example.js"
printf 'Read the [execution report](../local/validation-refoundation/report.md).\n' > "$checkout/example.md"
cspell "${cspell_args[@]}" "$checkout/example.sh" "$checkout/example.js" "$checkout/example.md"

# Language dictionaries and Markdown link handling must preserve prose checks.
printf '# Read and recieve the result.\n' >> "$checkout/example.sh"
printf '// Read and recieve the result.\n' >> "$checkout/example.js"
printf '\nRead and recieve the result.\n' >> "$checkout/example.md"
cp "$scratch/unpublished.jl" "$checkout/unpublished.jl"
if cspell "${cspell_args[@]}" "$checkout/example.sh" "$checkout/example.js" \
    "$checkout/example.md" "$checkout/unpublished.jl" > "$scratch/languages.log" 2>&1; then
    echo 'cspell skipped prose under a Julia checkout directory.' >&2
    exit 1
else
    test "$?" -eq 1
fi
test "$(grep -c 'Unknown word (recieve)' "$scratch/languages.log")" -eq 4

# A tracked README remains checked even when Git ignores its directory.
git init --quiet "$scratch/repository"
mkdir -p "$scratch/repository/test/fixtures/reference" "$scratch/repository/docs/src/examples" "$scratch/repository/docs/build"
printf 'test/fixtures/reference/\n' > "$scratch/repository/.gitignore"
printf 'Read and recieve the result.\n' > "$scratch/repository/test/fixtures/reference/README.md"
printf 'License CONTRACT\n' > "$scratch/repository/LICENSE"
printf 'Generated prose.\n' > "$scratch/repository/docs/src/examples/example.md"
printf '<p>Generated prose.</p>\n' > "$scratch/repository/docs/build/index.html"
printf 'Maintained prose.\n' > "$scratch/repository/index.qmd"
printf 'New prose.\n' > "$scratch/repository/new.md"
git -C "$scratch/repository" add .gitignore LICENSE index.qmd
git -C "$scratch/repository" add --force test/fixtures/reference/README.md
(cd "$scratch/repository" && bash "$root/.github/prose/files.sh" "$scratch/selection")
grep -Fxq test/fixtures/reference/README.md "$scratch/selection/vale-files.txt"
grep -Fxq index.qmd "$scratch/selection/vale-files.txt"
grep -Fxq new.md "$scratch/selection/vale-files.txt"
grep -Fxq index.qmd "$scratch/selection/cspell-files.txt"
grep -Fxq docs/src/examples/example.md "$scratch/selection/cspell-files.txt"
grep -Fxq docs/build/index.html "$scratch/selection/vale-files.txt"
if grep -Fxq LICENSE "$scratch/selection/vale-files.txt"; then
    echo 'Input selection listed LICENSE.' >&2
    exit 1
fi
if cspell "${cspell_args[@]}" "$scratch/repository/test/fixtures/reference/README.md" > "$scratch/ignored.log" 2>&1; then
    echo 'cspell skipped a tracked file under an ignored directory.' >&2
    exit 1
fi
grep -Fq 'Unknown word (recieve)' "$scratch/ignored.log"

# Both native reports remain readable after independent checker failures.
test -s "$scratch/invalid.json"
test -s "$scratch/spelling.log"
grep -Fq 'if: ${{ success()' "$root/.github/workflows/Docs.yml"
grep -Fq 'steps.docs_build.outcome' "$root/.github/workflows/Docs.yml"

if vale --no-global --config="$scratch/missing.ini" "$scratch/advisory.md" > "$scratch/bad-config.log" 2>&1; then
    echo 'Vale accepted a missing configuration.' >&2
    exit 1
fi
if cspell "${cspell_args[@]}" --config="$scratch/missing.json" "$scratch/science.jl" >> "$scratch/bad-config.log" 2>&1; then
    echo 'cspell accepted a missing configuration.' >&2
    exit 1
fi
grep -Fq 'Configuration Error' "$scratch/bad-config.log"
printf '{broken json\n' > "$scratch/malformed.json"
if cspell "${cspell_args[@]}" --config="$scratch/malformed.json" "$scratch/science.jl" > "$scratch/malformed.log" 2>&1; then
    echo 'cspell accepted a malformed configuration.' >&2
    exit 1
fi
grep -Fq 'Configuration Error' "$scratch/malformed.log"
if cspell "${cspell_args[@]}" "$scratch/missing.md" > "$scratch/missing-input.log" 2>&1; then
    echo 'cspell accepted a missing input.' >&2
    exit 1
fi

rm "$scratch/repository/test/fixtures/reference/README.md"
if (cd "$scratch/repository" && bash "$root/.github/prose/files.sh" "$scratch/deleted"); then
    echo 'Input selection accepted a missing tracked file.' >&2
    exit 1
fi
printf 'Maintained prose.\n' > "$scratch/repository/test/fixtures/reference/README.md"
rm "$scratch/repository/docs/build/index.html"
if (cd "$scratch/repository" && bash "$root/.github/prose/files.sh" "$scratch/missing"); then
    echo 'Input selection accepted a missing documentation build.' >&2
    exit 1
fi
echo 'Writing checks passed.'
