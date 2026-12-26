# The problem `two_bare_wires` of `test/references/problems.jl`: two bare copper wires of
# radius 42.5 mm, 1 m apart and 1 m deep in an earth of 0.1 Ω·m. The script computes its
# line parameters with the coaxial formulation under two relations of the earth's
# properties. The relation `:constant` keeps the static values of the earth, and the soil
# relation `:longmire1975` varies them with the frequency. Both run at the frequencies of
# the problem that lie in the domain of `:longmire1975`. The script writes both to
# `matrices.csv` in the format of `test/references/`, and draws R, X, G and B of the first
# wire against the frequency in `entries.png`.
#
# Run from the repository root:
#     `julia --project=docs test/manual/cases/two_bare_wires_longmire1975.jl`
# Results: `.linecablemodels/cases/two_bare_wires_longmire1975/<yyyymmdd-HHMMSS>/`

using LineCableModels, CairoMakie, Dates, Printf

case = "two_bare_wires_longmire1975"
description = "Two bare copper wires 1 m deep in an earth of 0.1 Ω·m, " *
              "under the relations :constant and :longmire1975 of the earth's properties"
include(joinpath(@__DIR__, "..", "..", "references", "problems.jl"))
reference = Dict(REFERENCES)["two_bare_wires"]

relations = [relation => CoaxialFormulation(earth_properties = relation, bundle = false,
                 kron = false, transposition = false)
             for relation in (:constant, :longmire1975)]
band = LineCableModels.Engine.domain(last(last(relations)).earth_properties).frequencies
problem = LineParametersProblem(reference.system, reference.earth;
    temperature = reference.temperature,
    frequencies = filter(in(band), reference.frequencies))
results = [relation => compute(problem, formulation)
           for (relation, formulation) in relations]

folder = joinpath(pwd(), ".linecablemodels", "cases", case,
    Dates.format(now(), "yyyymmdd-HHMMSS"))
mkpath(folder)
open(joinpath(folder, "matrices.csv"), "w") do io
    println(io, "# Case: ", description, " (", case, ")")
    println(io, "# Conductors in row/column order: ",
        join(("$i = $label" for (i, label) in enumerate(last(first(results)).terminals)), ", "))
    println(io, "# Units: frequency in Hz; Z in ohm/m and Y in S/m, per unit length")
    println(io, "# Sources: CoaxialFormulation(earth_properties = <source>, ",
        "bundle = false, kron = false, transposition = false)")
    println(io, "#          ", length(problem.frequencies), " frequencies")
    println(io, "source,frequency_hz,quantity,row,column,real,imaginary")
    for (relation, result) in results, k in eachindex(result.frequencies),
        (quantity, matrices) in (("Z", result.Z), ("Y", result.Y)),
        row in axes(matrices, 1), column in axes(matrices, 2)
        value = matrices[row, column, k]
        @printf(io, "%s,%.17g,%s,%d,%d,%.17g,%.17g\n", relation, result.frequencies[k],
            quantity, row, column, real(value), imag(value))
    end
end

figure = Figure(size = (900, 600))
for (index, (label, part, matrices)) in enumerate((
    ("R [Ω/km]", real, :Z), ("X [Ω/km]", imag, :Z),
    ("G [S/km]", real, :Y), ("B [S/km]", imag, :Y)))
    axis = Axis(figure[fldmod1(index, 2)...]; xscale = log10, xlabel = "f [Hz]",
        ylabel = label)
    for (relation, result) in results
        lines!(axis, result.frequencies,
            1e3 .* part.(getproperty(result, matrices)[1, 1, :]); label = string(relation))
    end
    index == 1 && axislegend(axis; position = :lt)
end
save(joinpath(folder, "entries.png"), figure)
println("Results: ", folder)
