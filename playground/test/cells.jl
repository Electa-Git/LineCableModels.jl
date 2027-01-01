# Runs the cells of one presentation in order, in the presentation's environment. An error in a cell ends the run.
#
# Usage:
# `julia --project=playground/presentations/<name> playground/test/cells.jl playground/presentations/<name>`.
using REPL

cd(ARGS[1])
cells = eachmatch(r"^```\{\.julia \.lcm-cell[^\n]*\n(.*?)^```$"ms, read("index.qmd", String))
for (index, cell) in enumerate(cells)
    include_string(REPL.softscope, Main, cell[1], "cell $index")
end
