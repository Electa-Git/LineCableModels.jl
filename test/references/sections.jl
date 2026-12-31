# The impedances of conductors in free space, by the current resolved in their sections. The data
# model gives the outlines of the sections, and nothing of the engine enters. The current is
# constant in each cell of a grid over a section.
using LineCableModels.BaseGeometry: Contour, area

# The integral of `ln r` over the rectangle from the origin to `(x, y)`.
function rectangle_potential(x, y)
    (iszero(x) || iszero(y)) && return 0.0
    return (x * y * (log(x^2 + y^2) - 3) + x^2 * atan(y / x) + y^2 * atan(x / y)) / 2
end

# The impedances in Ω/m of conductors of the resistivity `ρ` at the frequency `f`, where only
# those of currents that add to zero have a meaning. The box around each of the `shapes` has
# `n[1]` by `n[2]` cells, each `growth` times as wide as its neighbor on the side of the edge.
function section_impedances(shapes, ρ, f; n, growth = 1.0)
    function edges(low, high, n)
        widths = [growth^min(i, n - 1 - i) for i in 0:(n - 1)]
        return low .+ (high - low) .* [0; cumsum(widths)] ./ sum(widths)
    end
    cells = @NamedTuple{
        x::NTuple{2, Float64}, y::NTuple{2, Float64}, A::Float64, owner::Int}[]
    for (k, shape) in enumerate(shapes)
        contour = Contour(shape)
        points = [curve(t) for curve in only(contour.paths)
                  for t in range(0, 1; length = 100)]
        x = edges(extrema(real, points)..., n[1])
        y = edges(extrema(imag, points)..., n[2])
        # The part of a cell that lies in the section, from 8 by 8 points.
        inside = [count(complex(x[i] + (x[i + 1] - x[i]) * (p - 0.5) / 8,
                            y[j] + (y[j + 1] - y[j]) * (q - 0.5) / 8) in contour
                  for p in 1:8, q in 1:8) / 64 * (x[i + 1] - x[i]) * (y[j + 1] - y[j])
                  for i in 1:n[1], j in 1:n[2]]
        inside .*= area(contour) / sum(inside)
        for i in 1:n[1], j in 1:n[2]

            inside[i, j] > 0 || continue
            push!(cells, (;
                x = (x[i], x[i + 1]), y = (y[j], y[j + 1]), A = inside[i, j], owner = k))
        end
    end
    M = zeros(ComplexF64, length(cells), length(cells))
    for (j, source) in enumerate(cells), (i, target) in enumerate(cells)

        x, y = source.x .- sum(target.x) / 2, source.y .- sum(target.y) / 2
        potential = rectangle_potential(x[2], y[2]) - rectangle_potential(x[1], y[2]) -
                    rectangle_potential(x[2], y[1]) + rectangle_potential(x[1], y[1])
        M[i, j] = -im * f * LineCableModels.μ₀ * potential /
                  ((x[2] - x[1]) * (y[2] - y[1]))
    end
    for (i, cell) in enumerate(cells)
        M[i, i] += ρ / cell.A
    end
    belongs = [Float64(cell.owner == k) for cell in cells, k in eachindex(shapes)]
    return inv(transpose(belongs) * (M \ belongs))
end
