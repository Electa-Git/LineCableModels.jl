"""
$(TYPEDEF)

Study of random values of the inputs with limits. Each input is uniform between its limits on
its scale and independent of the others.

$(TYPEDFIELDS)
"""
struct MonteCarlo{R <: AbstractRNG} <: AbstractStudy
    "Number of random draws."
    n::Int
    "Random number generator."
    rng::R
end

"""
$(TYPEDSIGNATURES)

Build the study with `n` random draws.

# Keywords

- `rng`: random number generator. `Xoshiro(1)` of the standard library Random gives the same
  draws in each session. Default: the generator of the task.
"""
MonteCarlo(n::Integer; rng::AbstractRNG = default_rng()) = MonteCarlo(Int(n), rng)

"""
$(TYPEDSIGNATURES)

Return the points of the random draws. The array has one axis per list and the draws as its
last axis. The draws are the same for each combination of the lists.
"""
function points(space::Gridspace, study::MonteCarlo)
    return points(space) do bounded
        return [map(grid -> point(grid, 2rand(study.rng) - 1), bounded)
                for _ in 1:(study.n)]
    end
end
