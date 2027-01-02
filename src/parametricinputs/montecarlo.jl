"""
$(TYPEDEF)

Study of random values of the inputs with limits. In each draw, every input is uniform between its
limits on its scale and independent of the others. A draw with which the wires of a cable do not fit
on their circle can be rejected, and all inputs are then drawn again. The accepted draws have the
distribution of the inputs under the condition that the wires fit, in which the inputs can depend on
each other.

$(TYPEDFIELDS)
"""
struct MonteCarlo{R <: AbstractRNG} <: AbstractStudy
    "Number of accepted draws."
    n::Int
    "Random number generator."
    rng::R
    "Number of rejected draws at which the study stops."
    max_rejections::Int
end

"""
$(TYPEDSIGNATURES)

Build the study with `n` accepted draws.

# Keywords

- `rng`: random number generator. `Xoshiro(1)` of the standard library Random gives the same
  draws in each session. Default: the generator of the task.
- `max_rejections`: number of rejected draws at which the study stops with the error of the last one.
  Default: 0, with which the first draw that cannot be built stops the study.
"""
function MonteCarlo(n::Integer; rng::AbstractRNG = default_rng(), max_rejections::Integer = 0)
    return MonteCarlo(Int(n), rng, Int(max_rejections))
end

"""
$(TYPEDSIGNATURES)

Return the points of `n` random draws, none of them rejected, because no cable is built here. The
array has one axis per list and the draws as its last axis. The draws are the same for each
combination of the lists.
"""
function points(space::Gridspace, study::MonteCarlo)
    return points(space) do bounded
        return [map(grid -> point(grid, 2rand(study.rng) - 1), bounded)
                for _ in 1:(study.n)]
    end
end
