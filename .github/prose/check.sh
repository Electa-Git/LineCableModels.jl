#!/usr/bin/env bash
# Run the writing checks, here and in CI: the tests of the rules, then Vale and cspell on each
# source file and on each page of the built documentation.
#
# Usage: `bash .github/prose/check.sh <reports>`. The logs go to the folder `<reports>`, and the
# output gives the errors alone. Vale, cspell and Julia must be in the PATH.
#
# In CI the workflow has built the documentation. Elsewhere this script builds it with
# `CI=true`, since Documenter then writes `theory/matrix/index.html` in place of
# `theory/matrix.html`. A section of `vale.ini` for only one of the two paths would pass
# here and fail in CI.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
mkdir -p "${1:?Provide the report directory}"
reports=$(realpath "$1")
config=.github/prose/vale.ini

# Git holds the rules of the project alone. A new clone or worktree lacks the two packages.
if [[ ! -d .github/prose/styles/ai-tells || ! -d .github/prose/styles/STE ]]; then
    vale sync --no-global --config="$config"
fi
if [[ "${GITHUB_ACTIONS:-}" != true ]]; then
    echo "Build of the documentation, log in $reports/docs.log"
    # An earlier `docs/Manifest.toml` lacks the dependencies that the package took since.
    julia --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()' > "$reports/docs.log" 2>&1 &&
        CI=true julia --project=docs docs/make.jl >> "$reports/docs.log" 2>&1 ||
        { tail -n 30 "$reports/docs.log"; exit 1; }
fi
bash .github/prose/files.sh "$reports"

{
    vale test --no-global --config="$config" --coverage .github/prose/styles/Project .github/prose/fixtures
    bash .github/prose/fixtures/check.sh
} > "$reports/rules.log" 2>&1 &
rules=$!
# Vale reads its inputs one after the other, so shares of them run in parallel.
tr '\n' '\0' < "$reports/vale-files.txt" |
    xargs -0 -P 8 -n 25 julia --startup-file=no .github/prose/vale-unwrapped.jl --no-global \
        --config="$config" --no-color > "$reports/vale.log" 2> "$reports/vale-runs.log" &
prose=$!
tr '\n' '\0' < "$reports/cspell-files.txt" |
    xargs -0 cspell lint --config=.github/prose/cspell.json --no-progress --no-cache \
        > "$reports/cspell.log" 2>&1 &
spelling=$!

failed=0
wait "$rules" || { failed=1; echo "The tests of the rules fail:"; tail -n 20 "$reports/rules.log"; }
wait "$prose" || {
    failed=1
    echo "Vale:"
    grep ':error:' "$reports/vale.log" || true
    # The runs also write their counts there. The rest is an error of Vale or of the script.
    grep -vE '^(waived: |[0-9]+ errors?, )' "$reports/vale-runs.log" || true
}
wait "$spelling" || { failed=1; echo "cspell:"; grep 'Unknown word' "$reports/cspell.log" || tail -n 20 "$reports/cspell.log"; }
[[ "$failed" -eq 0 ]] && echo "Writing checks passed on $(wc -l < "$reports/vale-files.txt") files."
exit "$failed"
