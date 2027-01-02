# The cables of the example `examples/cable_30kv_630mm2_trefoil.jl`, computed with FEM at
# the 50 frequencies of the example. The script grounds the screens and transposes the phases
# in the line model, and writes the FEM matrices of the three cores per metre to `matrices.csv`
# in the format of `test/references/`. It prints the deviations of the coaxial matrices and of
# the positive-sequence parameters.
#
# Run from the repository root:
#     `julia --project=docs test/manual/cases/cable_30kv_630mm2_trefoil.jl`
# Results: `matrices.csv` in
#     `.linecablemodels/cases/cable_30kv_630mm2_trefoil/<yyyymmdd-HHMMSS>/`

using LineCableModels, Gmsh, GetDP_jll, Dates, LinearAlgebra, Printf

include(joinpath(@__DIR__, "..", "..", "..", "examples", "cable_30kv_630mm2_trefoil.jl"))
include(joinpath(@__DIR__, "..", "..", "references", "problems.jl"))
case = "cable_30kv_630mm2_trefoil"
description = "Three 18/30 kV cables of 630 mm² in a touching trefoil, the lower two 1 m " *
              "deep, the screens grounded, the phases transposed"

# The matrices of the three cores per metre, with the screens grounded and the phases transposed.
coaxial = grounded_cores(result; transposed = true)
fem = grounded_cores(
    compute(problem, FEM(); keep_run_directory = true); transposed = true)

folder = joinpath(pwd(), ".linecablemodels", "cases", case,
    Dates.format(now(), "yyyymmdd-HHMMSS"))
mkpath(folder)
open(joinpath(folder, "matrices.csv"), "w") do io
    println(io, "# Case: ", description, " (", case, ")")
    println(io, "# Conductors in row/column order: ",
        join(("$i = $label" for (i, label) in enumerate(coaxial.terminals)), ", "))
    println(io, "# Units: frequency in Hz; Z in ohm/m and Y in S/m, per unit length")
    println(io, "# Source: fem = FEM(), 50 frequencies")
    println(io, "source,frequency_hz,quantity,row,column,real,imaginary")
    for k in eachindex(fem.frequencies),
        (quantity, matrices) in (("Z", fem.Z), ("Y", fem.Y)),
        row in axes(matrices, 1), column in axes(matrices, 2)
        value = matrices[row, column, k]
        @printf(io, "fem,%.17g,%s,%d,%d,%.17g,%.17g\n", fem.frequencies[k], quantity,
            row, column, real(value), imag(value))
    end
end

# FEM against the coaxial formulation. The comparison scales the matrices by their largest
# diagonal entry, and takes the positive-sequence resistance, reactance and susceptance
# relative to the coaxial.
z1_fem = fem.Z[1, 1, :] .- fem.Z[1, 2, :]
y1_fem = fem.Y[1, 1, :] .- fem.Y[1, 2, :]
for k in eachindex(coaxial.frequencies)
    e_Z = maximum(abs, fem.Z[:, :, k] - coaxial.Z[:, :, k]) /
          maximum(abs, diag(coaxial.Z[:, :, k]))
    e_Y = maximum(abs, fem.Y[:, :, k] - coaxial.Y[:, :, k]) /
          maximum(abs, diag(coaxial.Y[:, :, k]))
    @printf("%7.1f Hz  e_Z %7.4f %%  e_Y %7.4f %%  R1 %+8.4f %%  X1 %+8.4f %%  B1 %+8.4f %%\n",
        coaxial.frequencies[k], 100e_Z, 100e_Y,
        100(real(z1_fem[k]) / real(z1[k]) - 1), 100(imag(z1_fem[k]) / imag(z1[k]) - 1),
        100(imag(y1_fem[k]) / imag(y1[k]) - 1))
end
println("Results: ", folder)
