# The capacitances between the conductors of a cable, by charges on the outlines of its regions.
# The data model gives the regions, and nothing of the engine enters. A charge is constant on
# each straight piece of an outline, and the potential of a conductor is met at its middle.
using LineCableModels.BaseGeometry: Contour, perimeter

# The potential at `p` of a charge of one unit per length on the segment from `a` to `b`, and its
# field, both times 2πε₀.
function segment_potential(a, b, p)
    L = abs(b - a)
    x, y = reim((p - a) * conj(b - a) / L)
    F(t) = (iszero(t) ? 0.0 : t * log(hypot(t, y))) - t +
           (iszero(y) ? 0.0 : y * atan(t / y))
    return F(x - L) - F(x)
end
function segment_field(a, b, p)
    L = abs(b - a)
    x, y = reim((p - a) * conj(b - a) / L)
    return complex(log(hypot(x, y) / hypot(x - L, y)),
        iszero(y) ? 0.0 : atan(x / y) - atan((x - L) / y)) * (b - a) / L
end

# The capacitances in pF/m of the terminals in `parts`, from the inside out, where the outline
# of the last part is at zero. The pieces of the outlines are at most `1/n` of that outline.
function outline_capacitances(parts...; n = 400)
    design = build(CableDesign, "outlines", parts...)
    listed, metals = regions(design), regions.(terminals(design))
    contours = [Contour(region.shape) for region in listed]
    owner = [something(findfirst(metal -> region in metal, metals), 0) for region in listed]
    ε = [region.material.electric.εᵣ for region in listed]
    outermost = length(metals) + 1
    # Each piece runs from `a` to `b` through `c`, with its region on the left. It belongs to a
    # conductor, or to 0 where two dielectrics meet. The permittivity beside a conductor is `outside`.
    pieces = @NamedTuple{a::ComplexF64, b::ComplexF64, c::ComplexF64, owner::Int,
        inside::Float64, outside::Float64}[]
    longest = perimeter(Contour(boundary(design))) / n
    for (k, contour) in enumerate(contours), (j, path) in enumerate(contour.paths),
        curve in path
        # The holes of a dielectric are the outlines of what lies in them.
        owner[k] == 0 && j > 1 && continue
        length_of_curve = perimeter(curve)
        length_of_curve > 1.0e-9 || continue
        m = max(32, ceil(Int, length_of_curve / longest))
        # The charge is densest at the corners, where the pieces are shortest.
        t(i) = (1 - cospi(i / m)) / 2
        for i in 0:(m - 1)
            a, b, c = curve(t(i)), curve(t(i + 1)), curve((t(i) + t(i + 1)) / 2)
            beside = c - 1.0e-3im * (b - a)
            other = findfirst(contour -> beside in contour, contours)
            if isnothing(other)
                push!(pieces, (; a, b, c, owner = outermost, inside = 0.0, outside = ε[k]))
            elseif owner[k] > 0 ? owner[other] != owner[k] :
                   owner[other] == 0 && ε[k] != ε[other]
                push!(pieces, (;
                    a, b, c, owner = owner[k], inside = ε[k], outside = ε[other]))
            end
        end
    end
    N = length(pieces)
    A, V = zeros(N + 1, N + 1), zeros(N + 1, outermost)
    lengths = [abs(piece.b - piece.a) for piece in pieces]
    for (i, row) in enumerate(pieces)
        p = (row.a + row.b) / 2
        if row.owner > 0
            for (j, source) in enumerate(pieces)
                A[i, j] = segment_potential(source.a, source.b, p)
            end
            # One constant for all potentials, since the sum of the charges is zero.
            A[i, N + 1] = 1
            V[i, row.owner] = 1
        else
            # The displacement across the outline is continuous.
            outward = -im * (row.b - row.a) / lengths[i]
            for (j, source) in enumerate(pieces)
                A[i, j] = (row.outside - row.inside) *
                          real(conj(outward) * segment_field(source.a, source.b, p))
            end
            # An arc of the length `L` and the radius `r` has the field `L / 2r` at its own middle.
            bulge = real(conj(outward) * (row.c - p))
            A[i, i] = π * (row.inside + row.outside) +
                      (row.outside - row.inside) * 4 * bulge / lengths[i]
        end
    end
    A[N + 1, 1:N] = lengths
    charges = (A \ V)[1:N, :] .* lengths .* [piece.outside for piece in pieces]
    belongs = [piece.owner == k for k in 1:length(metals), piece in pieces]
    return 2π * 1e12 * LineCableModels.ε₀ .* (belongs * charges)[:, 1:length(metals)]
end
