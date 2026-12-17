# The walls of tubes with a hole, and m·D from the centers and tube radii of buried cables.
function domain(input::NamedTuple, problem::LineParametersProblem{T}) where {T <: Real}
    (; data, cables) = input
    N = typeof(nominal(zero(T)))
    none = (typemax(N), typemin(N))
    wall = extrema(
        nominal((row.r_ex - row.r_in) / (row.r_ex + row.r_in))
        for row in data.conductors if !iszero(row.r_in); init = none)
    (; earth, frequencies) = problem
    deepest = last(earth.layers)
    buried = findall(cable -> nominal(cable.y) < 0, cables)
    reach = extrema(
        (i == j ? nominal(cables[i].radius) :
         nominal(hypot(cables[i].x - cables[j].x, cables[i].y - cables[j].y))
        for i in buried, j in buried); init = none)
    m = map(f -> nominal(sqrt(2π * f * μ₀ * deepest.mu_r / deepest.rho)),
        (first(frequencies), last(frequencies)))
    return (wall = ClosedInterval(wall...),
        mD = isempty(buried) ? ClosedInterval(none...) :
             ClosedInterval(first(m) * first(reach), last(m) * last(reach)))
end
