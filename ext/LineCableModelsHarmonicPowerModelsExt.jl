"""
    LineCableModelsHarmonicPowerModelsExt

Compute the lines and cables of a harmonic study in HarmonicPowerModels from their design, laying
and bonding. The constructor `UncertainLines(branches, formulation, box)` returns the uncertain
branches of a case, each with the exact π circuit of its route at each harmonic order.
"""
module LineCableModelsHarmonicPowerModelsExt

import HarmonicPowerModels: RobustSetup, UncertainLines, line_parameters
using HarmonicPowerModels: AbstractLineModel, AngleUncertainty, FundamentalPoint,
                           NegativeSequence, NetworkData, ParameterBox, PositiveSequence,
                           ZeroSequence, nominal_point
using LineCableModels: AbstractFormulation, ExactPi, FEM, LineParameters, admittance,
                       compute,
                       fortescue, impedance

"""
    LineFormulation{F}

The line parameters of one problem by one formulation, stored by the point of the problem and the
frequency. The call `stored(point, f)` takes a point of the whole parameter box, computes the line
parameters the first time and returns the stored ones after. The branches of one design share one
`LineFormulation`, and several threads can call it at once.
"""
struct LineFormulation{F <: AbstractFormulation}
    "Function `problem(point, f)` that returns the problem at a frequency \\[Hz\\]."
    problem::Any
    "Formulation of each computation."
    formulation::F
    "Names of the parameters of the box in the `point` of `problem`."
    coordinates::Tuple{Vararg{Symbol}}
    "Line parameters by the arguments of `problem`, with the lock that a thread holds to read them."
    lines::Base.Lockable{Dict{Any, LineParameters}, ReentrantLock}
end

function (stored::LineFormulation)(point, f)
    key = (NamedTuple{stored.coordinates}(point), f)
    line = @lock stored.lines get(stored.lines[], key, nothing)
    isnothing(line) || return line
    # Outside the lock, because the other threads compute at other points meanwhile.
    line = compute(stored.problem(key...), stored.formulation)
    return @lock stored.lines get!(stored.lines[], key, line)
end

"""
    LineModel

The line model of a branch with a route, at one point of the parameter box.
"""
struct LineModel <: AbstractLineModel
    "Line parameters of the cable or the line."
    stored::LineFormulation
    "Point of the parameter box."
    point::NamedTuple
    "Function `route(line, point)` that returns the route from the `fbus` to the `tbus`."
    route::Any
    "Impedance base \\[Ω\\]."
    zbase::Float64
    "Fundamental frequency \\[Hz\\]."
    f1::Float64
end

"""
    RoutedLines{F}

The branches of a case that have a route, with line parameters by a formulation of type `F`. The call
`lines(point)` returns the `LineModel` of each branch at a point of the parameter box.
"""
struct RoutedLines{F <: AbstractFormulation}
    "Line parameters, route and impedance base \\[Ω\\] of each branch, by its number in the case."
    branches::Dict{Int, @NamedTuple{stored::LineFormulation{F}, route, zbase::Float64}}
    "Fundamental frequency \\[Hz\\]."
    f1::Float64
end

function (lines::RoutedLines)(point)
    return Dict(b => LineModel(branch.stored, point, branch.route, branch.zbase, lines.f1)
    for (b, branch) in lines.branches)
end

# The rows of `fortescue` for three phases.
row(::ZeroSequence) = 1
row(::PositiveSequence) = 2
row(::NegativeSequence) = 3

"""
    line_parameters(model::LineModel, _, h, sequence)

Return `(r, x, g, b)` in per unit: the series resistance and reactance and the total shunt
conductance and susceptance of the exact π circuit of the route, at the harmonic order `h` and in
one `sequence`.

HarmonicPowerModels has one series impedance per branch, and one half of the shunt admittance at
each end. The series impedance is that of the last end of the route, the `tbus`, and the shunt
admittance is the sum of those of the two ends. The couplings between the sequences are left out.
"""
function line_parameters(model::LineModel, ::Dict{String, Any}, h::Integer, sequence)
    line = model.stored(model.point, h * model.f1)
    circuit = ExactPi(model.route(line, model.point))
    length(circuit.terminals) == 3 || throw(ArgumentError(
        "a branch has three phases, and its route has the conductors " *
        "$(join(circuit.terminals, ", ")) at both ends. Ground the sheaths in the route, as in " *
        "bothends(line, line_length, :sheath)"))
    sequences = fortescue(circuit)
    i = row(sequence)
    z = impedance(sequences).last[i, i, 1] / model.zbase
    y = sum(Y -> Y[i, i, 1], admittance(sequences)) * model.zbase
    return real(z), imag(z), real(y), imag(y)
end

"""
    UncertainLines(branches, formulation, box; f1 = 50.0)

Return the uncertain lines of a case whose parameters are computed from the design of each cable
or line. `branches` is a dictionary from the number of a branch in the case to a named tuple:

- `problem`: a function `problem(point, f)` that returns the `LineParametersProblem` at the frequency
  `f` \\[Hz\\]. Its `point` contains the parameters of the `box` that `coordinates` names.
- `route`: a function `route(line, point)` that returns the route of the branch from its `fbus` to
  its `tbus`, by `bothends`, `singlepoint`, `crossbonded`, `transposed` or a vector of `Section`.
  Three conductors are connected at its two ends, the phases. Its `point` contains all the
  parameters of the `box`.
- `zbase`: the impedance base \\[Ω\\].
- `coordinates`: the names of the parameters in the `point` of `problem`. The default is all those of
  the `box`.

The line parameters are computed once for each `problem`, frequency and value of its `coordinates`,
and the branches with the same `problem` share them. `f1` is the fundamental frequency \\[Hz\\].

For `solve_rhhc`, give a `CoaxialFormulation`. With `FEM` it throws an `ArgumentError`, because it
computes several points of the box at once and the finite-element backend computes one at a time.
`harmonic_data` takes the line models of both.

# Examples

Two cables of one design, the first with cross-bonded sheaths and the second with sheaths grounded
at both ends:

```julia
major(line, point) = repeat(crossbonded(line, (500, 500, 500), :sheath), 8)
solid(line, point) = bothends(line, 3.5e3, :sheath)
lines = UncertainLines(
    Dict(7 => (problem = cable, route = major, zbase = 10.89),
        8 => (problem = cable, route = solid, zbase = 10.89)),
    CoaxialFormulation(), box)
```
"""
function UncertainLines(branches::AbstractDict{Int, <:NamedTuple},
        formulation::AbstractFormulation, box::ParameterBox; f1::Real = 50.0)
    F = typeof(formulation)
    designs = Dict{Any, LineFormulation{F}}()
    lines = RoutedLines{F}(Dict(), f1)
    for (b, branch) in branches
        coordinates = get(branch, :coordinates, keys(nominal_point(box)))
        stored = get!(designs, (branch.problem, coordinates)) do
            LineFormulation(branch.problem, formulation, coordinates,
                Base.Lockable(Dict{Any, LineParameters}()))
        end
        lines.branches[b] = (; stored, branch.route, branch.zbase)
    end
    return UncertainLines(box, lines)
end

# Both forms of `solve_rhhc` start here. Gmsh has one session per process, so the points that
# HarmonicPowerModels computes at once would use one session together.
function RobustSetup(::NetworkData, ::FundamentalPoint, ::AngleUncertainty,
        ::UncertainLines{<:RoutedLines{<:FEM}}; kwargs...)
    throw(ArgumentError(
        "a robust study computes several points of the box at once, and the finite-element " *
        "backend computes one at a time. Give `UncertainLines` a `CoaxialFormulation`"))
end

end
