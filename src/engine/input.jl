# The thickness of the conductors with a hole over the sum of their radii, as the interval from
# the least to the largest.
function domain(data::CableData{T}) where {T <: Real}
    N = typeof(nominal(zero(T)))
    wall = (typemax(N), typemin(N))
    for (; shape, material) in data.tubes
        material isa CONDUCTOR && shape isa Tubular || continue
        t = nominal((shape.ro - shape.ri) / (shape.ro + shape.ri))
        wall = (min(first(wall), t), max(last(wall), t))
    end
    for member in data.members
        inside = domain(member).wall
        wall = (min(first(wall), inside.left), max(last(wall), inside.right))
    end
    return (wall = ClosedInterval{N}(wall...),)
end

# The walls of the conductors, and m·D of the buried cables, from the radius of each and from the
# distances between the outermost metals of two.
function domain(input::NamedTuple, problem::LineParametersProblem{T}) where {T <: Real}
    (; data, cables, metals, rows) = input
    N = typeof(nominal(zero(T)))
    reach = (typemax(N), typemin(N))
    (; earth, frequencies) = problem
    deepest = last(earth.layers).electric
    buried = findall(cable -> nominal(cable.y) < 0, cables)
    for k in buried, l in buried, i in rows[k], j in rows[l]
        D = nominal(k == l ? cables[k].radius :
                    hypot(metals[i].x - metals[j].x, metals[i].y - metals[j].y))
        reach = (min(first(reach), D), max(last(reach), D))
    end
    m = map(f -> nominal(sqrt(2T(π) * f * μ₀ * deepest.μᵣ / deepest.ρ)),
        (first(frequencies), last(frequencies)))
    return (; domain(data)...,
        mD = isempty(buried) ? ClosedInterval(reach...) :
             ClosedInterval(first(m) * first(reach), last(m) * last(reach)))
end
