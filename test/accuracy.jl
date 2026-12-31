# The errors of the package against references that it cannot meet: a reference with other
# assumptions, or an approximation against the solution that it approximates. The file
# `references/accuracy.tsv` has one row for each, with the case, the quantity, the reference
# and the error in percent. A test of this kind has no tolerance of its own.
#
# With the environment variable LINECABLEMODELS_ACCURACY, `Pkg.test()` runs the tests with a row
# alone and writes the file. Its value `record` writes the new rows and the smaller errors. It
# prints a larger error and leaves the row as it is. `accept` writes the larger errors too.

# How well each kind of reference is known, in percent.
const KNOWN = (
    finite_elements = 1.0, # the accuracy that `references/README.md` gives
    outlines = 0.1,        # the charges on the outlines, `references/outlines.jl`
    sections = 0.5)        # the current resolved in the sections, `references/sections.jl`

const ACCURACY = joinpath(@__DIR__, "references", "accuracy.tsv")
const ERRORS = Dict{NTuple{3, String}, Float64}(Tuple(String.(row[1:3])) => parse(Float64, row[4])
for row in split.(readlines(ACCURACY)[2:end], '\t'))
const MEASURED = Dict{NTuple{3, String}, Float64}()

# Whether the largest relative error of `value` is at most the one of its row, and what the
# reference is known to.
function accurate(case, quantity, value, reference; by)
    row = (case, quantity, string(by))
    error = round(100 * maximum(abs.(value .- reference) ./ abs.(reference)); sigdigits = 2)
    # Two pairs of conductors can have one row, as the cores of three cables have.
    MEASURED[row] = max(error, get(MEASURED, row, 0.0))
    mode = get(ENV, "LINECABLEMODELS_ACCURACY", "")
    mode == "accept" && return true
    haskey(ERRORS, row) || mode == "record" && return true
    passes = error <= get(ERRORS, row, -Inf) + KNOWN[by]
    passes || println(join(row, ", "), ": the error is ", error, " %, and the row has ",
        get(ERRORS, row, "no value"))
    return passes
end

# Writes the measured errors. With `record`, a row with a smaller error keeps it.
function write_accuracy()
    accept = ENV["LINECABLEMODELS_ACCURACY"] == "accept"
    open(ACCURACY, "w") do io
        println(io, "case\tquantity\treference\terror_percent")
        for (row, error) in sort!(collect(MEASURED))
            println(io, join(row, '\t'), '\t',
                accept ? error : min(error, get(ERRORS, row, Inf)))
        end
    end
end
