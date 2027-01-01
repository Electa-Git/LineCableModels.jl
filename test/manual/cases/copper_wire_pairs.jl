# A pair of solid copper wires 1 m apart over a homogeneous earth, at 71 frequencies: three
# placements, four radii and four earths, with the default coaxial formulation and with four
# combinations of published earth-return formulas, and with FEM.
#
# Run from the repository root:
#     `julia --project=docs test/manual/cases/copper_wire_pairs.jl [file]`
# Results: `<file>`, by default `copper_wire_pairs.csv`.

using LineCableModels, Gmsh, GetDP_jll

copper = Material(:conductor;
    electric = (; rho = 1.7241e-8, mu_r = 0.999994, alpha = 0.00393)) # [Ω·m], [1/°C]

problem = @parametric begin
    # Overhead, underground and mixed.
    (y1, y2) in [(1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] # [m]
    wire = @design "wire" begin
        @terminal :core begin
            core(copper; r in [0.1e-2, 1.0e-2, 4.25e-2, 8.5e-2]) # [m]
        end
    end
    system = @system "copper_wire_pair" line_length = 1000.0 begin # [m]
        @at wire (0.0, y1) core = 1 # [m]
        @at wire (1.0, y2) core = 2 # [m]
    end
    earth = homogeneous(electric = (;
        (rho, eps_r) in [(0.1, 80.0), (1.0, 80.0), (100.0, 15.0), (1000.0, 5.0)])) # [Ω·m]
    LineParametersProblem(system, earth; temperature = 20.0, # [°C]
        frequencies = 10.0 .^ range(-1.0, 6.0; length = 71)) # [Hz]
end

# The impedance and the admittance of each choice: the default, then Wise or Pettersson in the
# air with Xue or Papadopoulos in the earth.
formulas = [
    (:martins2026, :martins2026),
    ((air = :wise1934, earth = :xue2018, mixed = :martins2024),
        (air = :wise1948, earth = :xue2018, mixed = :martins2024)),
    ((air = :pettersson1999, earth = :xue2018, mixed = :martins2024),
        (air = :pettersson1999, earth = :xue2018, mixed = :martins2024)),
    ((air = :wise1934, earth = :papadopoulos2010, mixed = :martins2024),
        (air = :wise1948, earth = :papadopoulos2010, mixed = :martins2024)),
    ((air = :pettersson1999, earth = :papadopoulos2010, mixed = :martins2024),
        (air = :pettersson1999, earth = :papadopoulos2010, mixed = :martins2024))
]
formulation = @formulation begin
    (earth_impedance, earth_admittance) in formulas
end

results = compute(problem, formulation) # placement × radius × earth × formulas

# FEM at the same points. For a wire in air, the side and top absorbing layers are thicker, and
# above the two most conductive earths they resolve the change of sign of the self conductance.
function absorbing((; y1, rho))
    y1 < 0 && return (;)
    rho > 1 && return (PmlSideLayers = 150, PmlTopLayers = 150)
    return (PmlSideLayers = 64, PmlTopLayers = 64,
        PmlSideThicknessFactor = 1000.0, PmlTopThicknessFactor = 1000.0)
end
fem = compute(problem, FEM(); overrides = absorbing) # placement × radius × earth

# One row per entry of Z [Ω/m] and Y [S/m].
label(formula) = formula isa Symbol ? formula : join(values(formula), "-")
function write_rows(io, point, source, result)
    for (quantity, M) in ("Z" => result.Z, "Y" => result.Y), k in CartesianIndices(M)

        println(io,
            join(
                (point..., source, result.frequencies[k[3]], quantity, k[1], k[2],
                    real(M[k]), imag(M[k])),
                ","))
    end
end
open(get(ARGS, 1, "copper_wire_pairs.csv"), "w") do io
    println(io, "y1,y2,r,rho,eps_r,source,frequency,quantity,row,column,real,imaginary")
    for i in CartesianIndices(fem)
        for (k, (; earth_impedance)) in pairs(results.formulas)
            write_rows(io, results.inputs[i], label(earth_impedance), results[i, k])
        end
        write_rows(io, results.inputs[i], "fem", fem[i])
    end
end
