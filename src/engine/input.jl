# The thickness of the conductors with a hole over the sum of their radii, as the interval from
# the least to the largest.
function domain(data::CableData{T}) where {T <: Real}
    N = typeof(nominal(zero(T)))
    wall = (typemax(N), typemin(N))
    for (; r_in, r_ex, material) in data.tubes
        material isa CONDUCTOR && !iszero(r_in) || continue
        t = nominal((r_ex - r_in) / (r_ex + r_in))
        wall = (min(first(wall), t), max(last(wall), t))
    end
    for member in data.members
        inside = domain(member).wall
        wall = (min(first(wall), inside.left), max(last(wall), inside.right))
    end
    return (wall = ClosedInterval{N}(wall...),)
end

# The walls of the conductors, and m·D from the centers and the radii of buried cables.
function domain(input::NamedTuple, problem::LineParametersProblem{T}) where {T <: Real}
    (; data, cables) = input
    N = typeof(nominal(zero(T)))
    none = (typemax(N), typemin(N))
    (; earth, frequencies) = problem
    deepest = last(earth.layers)
    buried = findall(cable -> nominal(cable.y) < 0, cables)
    reach = extrema(
        (i == j ? nominal(cables[i].radius) :
         nominal(hypot(cables[i].x - cables[j].x, cables[i].y - cables[j].y))
        for i in buried, j in buried); init = none)
    m = map(f -> nominal(sqrt(2π * f * μ₀ * deepest.mu_r / deepest.rho)),
        (first(frequencies), last(frequencies)))
    return (; domain(data)...,
        mD = isempty(buried) ? ClosedInterval(none...) :
             ClosedInterval(first(m) * first(reach), last(m) * last(reach)))
end
