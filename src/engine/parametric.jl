"""
$(TYPEDEF)

Store the results of a study as an array, with the inputs and the formulas of each result. The
first axes are those of `inputs` and the last axes are those of `formulas`. A study without axes
has one result, `results[]`.

$(TYPEDFIELDS)
"""
struct ParametricResults{
    S <: AbstractStudy, T, N, G <: Gridspace, P <: AbstractArray, Q <: AbstractArray} <:
       AbstractArray{T, N}
    "Results, such as [`LineParameters`](@ref), one per point and formulation."
    results::Array{T, N}
    "Study that gave the values of the inputs with limits."
    study::S
    "Inputs, with their lists and their limits."
    space::G
    "Point of each problem, a named tuple with one value per input."
    inputs::P
    "Formulas of each formulation, a named tuple with one value per input of the formulation."
    formulas::Q
    "Number of draws of [`MonteCarlo`](@ref) that were rejected, zero in another study."
    rejections::Int
end

Base.size(study::ParametricResults) = size(study.results)
Base.getindex(study::ParametricResults, k::Int...) = study.results[k...]

"""
$(TYPEDSIGNATURES)

Show the size of a study and the values of its inputs and formulas. Those that change together
are on one line, and a line is cut at the width of the display.
"""
function Base.show(io::IO, ::MIME"text/plain", study::ParametricResults)
    count = ndims(study) == 0 ? 1 : join(size(study), "×")
    print(io, "ParametricResults with ", count, " ", nameof(eltype(study)))
    width = displaysize(io)[2]
    # A formulation is printed by the name of its type, because its parameters fill a page.
    short(value) = value isa AbstractFormulation ? nameof(typeof(value)) : value
    function row(label, values)
        text = "  $label: " *
               sprint(show, values; context = (:compact => true, :limit => true))
        print(io, "\n", textwidth(text) > width ? first(text, width - 1) * "…" : text)
    end
    for points in (study.inputs, study.formulas)
        fixed = collect(keys(first(points)))
        for axis in 1:ndims(points)
            line = points[ntuple(k -> k == axis ? Colon() : 1, ndims(points))...]
            names = filter(name -> !allequal(point[name] for point in line), fixed)
            isempty(names) && continue
            setdiff!(fixed, names)
            if length(names) == 1
                row(only(names), [short(point[only(names)]) for point in line])
            else
                row("($(join(names, ", ")))",
                    [Tuple(short(point[name]) for name in names) for point in line])
            end
        end
        foreach(name -> row(name, short(first(points)[name])), fixed)
    end
    study.rejections > 0 && row("rejected draws", study.rejections)
    return nothing
end

"""
    @parametric begin
        lines...
    end
    @parametric f(arguments...)

Return the value of a block of code, or of one call. When inputs are declared in it by `in`,
return a [`ParametricBuilder`](@ref) that [`compute`](@ref) takes in place of a problem:

- `name = value in limits(lower, upper)`, or with
  [`percent`](@ref LineCableModels.ParametricInputs.percent), is an input with a nominal value
  and its limits, on a line of the block, in a keyword of a call, in an argument of a macro or
  after the semicolon of a named tuple, as `electric = (; rho = 100.0 in limits(10, 1000))`.
- `name in list` is an input that takes each value of the list, on a line of the block, after the
  semicolon of a call or of a named tuple, or as an argument of a function or a macro of this
  package, as `spacing in [0.1, 0.2]` in
  [`@trefoil`](@ref LineCableModels.DataModel.@trefoil). In `@parametric f(arguments...)`, it is an
  input among the arguments of `f` too. In any other place, as in `@assert name in list`, it is
  the test of membership of Julia.
- `(a, b) in list` gives two inputs that change together, one tuple of the list at each point, as
  `electric = (; (rho, eps_r) in [(10.0, 30.0), (100.0, 10.0)])`.

# Arguments

- `lines`: code whose last line returns the problem.
- `f(arguments...)`: call of a function that returns the problem.

# Returns

- The value of the last line or of the call, or a `ParametricBuilder`.

# Notes

The lines are evaluated again at each point of a study. A cable that does not depend on the
inputs is built once when it is declared before the block. The variables set in the block are
local to it.

# Errors

- Throws `ArgumentError` when two inputs have the same name.
- Throws `ArgumentError` when the values or the limits of an input use a variable that is set
  by another line of the block.

# Examples

```jldoctest
copper = Material(:conductor; electric = (; rho = 1.7241e-8))
xlpe = Material(:insulator; electric = (; rho = 1e14, eps_r = 2.3))
problem = @parametric begin
    cable = @design "core" begin
        @terminal :core begin
            core(copper; r = 10.0e-3)
        end
        insulation(below, xlpe; t = 5.0e-3 in percent(-5, 10))
    end
    system = @system "one" begin
        @at cable (0.0, -1.0) core = 1
    end
    LineParametersProblem(system, homogeneous(electric = (; rho in [10.0, 100.0]));
        frequencies = [50.0])
end
results = compute(problem, CoaxialFormulation(), Combinatorial(t = 3))
@assert size(results) == (4, 2)
@assert results.inputs[2, 1] == (t = 5.0e-3, rho = 10.0)
# output
```
"""
macro parametric(block)
    return parametric(__module__, block)
end

"""
$(TYPEDSIGNATURES)

Compute the points of a study. Each problem is built once and computed with each formulation.

# Arguments

- `problem`: builder from [`@parametric`](@ref).
- `formulation`: builder from [`@formulation`](@ref). Each of its inputs is a list.
- `study`: values of the inputs with limits, by [`Combinatorial`](@ref),
  [`MonteCarlo`](@ref LineCableModels.ParametricInputs.MonteCarlo) or
  [`LinearError`](@ref LineCableModels.ParametricInputs.LinearError). Default: their nominal
  values.

# Keywords

- `kw...`: computation options of the default backend. An option given as a function has at each
  point the value that the function returns for the point, a named tuple with one value per input.

# Returns

- A [`ParametricResults`](@ref), with one axis per list, per input with evenly spaced values and
  for the draws. Without any of them it has one result, `results[]`.

# Errors

- Throws `ArgumentError` when an option of the formulation has limits.
- Throws the error of the first point whose problem cannot be built or computed, after a log
  message with the point. `MonteCarlo` with `max_rejections` rejects the draws with which the wires
  of a cable do not fit, and stops at that number of them.
"""
function compute(problem::ParametricBuilder, formulation::ParametricBuilder,
        study::AbstractStudy = Combinatorial(); kw...)
    for (; names, values) in formulation.inputs.grids
        values isa Bounded || continue
        name = only(names)
        throw(ArgumentError("the option `$name` of the formulation has limits, which a study " *
                            "varies in a problem alone; give its values as a list, `$name in [...]`"))
    end
    formulas = points(formulation.inputs, Combinatorial())
    formulations = map(formulation.build, formulas)
    function solve(build, point)
        try
            built = build(point)
            options = map(value -> value isa Function ? value(point) : value, values(kw))
            map(formulation -> compute(built, formulation; options...), formulations)
        catch
            @error "the study stops at the point $point"
            rethrow()
        end
    end
    (; inputs, computed, rejections) = sweep(solve, problem, study)
    results = [computed[i][k]
               for i in CartesianIndices(inputs), k in CartesianIndices(formulas)]
    return ParametricResults(results, study, problem.inputs, inputs, formulas, rejections)
end

"""
$(TYPEDSIGNATURES)

Return the points of a study as `inputs`, the values of `solve(build, point)` at them as `computed`,
and the number of rejected draws as `rejections`. The function `build` returns the problem at a
point.
"""
function sweep(solve, problem::ParametricBuilder, study::AbstractStudy)
    inputs = points(problem.inputs, study)
    return (; inputs, computed = map(point -> solve(problem.build, point), inputs),
        rejections = 0)
end

"""
$(TYPEDSIGNATURES)

Draw all inputs until `study.n` draws are accepted. A draw is rejected when the problem throws an
[`OverlapError`](@ref LineCableModels.DataModel.OverlapError) at one combination of the lists, because the
draws are the same for each of them. The problems of a draw are all built before one is computed.
"""
function sweep(solve, problem::ParametricBuilder, study::MonteCarlo)
    accepted, rejections = [], 0
    while length(accepted) < study.n
        draw = points(problem.inputs, MonteCarlo(1; study.rng))
        inputs = dropdims(draw; dims = ndims(draw)) # the axis of its one draw
        problems = similar(inputs, Any)
        local k
        try
            for outer k in eachindex(inputs)
                problems[k] = problem.build(inputs[k])
            end
        catch error
            overlaps = error isa OverlapError
            rejections += overlaps
            overlaps && rejections < study.max_rejections && continue
            @error "the study stops at the point $(inputs[k]); accepted draws: " *
                   "$(length(accepted)), rejected draws: $rejections"
            rethrow()
        end
        # The problem of each point is built already.
        computed = map((built, point) -> solve(Returns(built), point), problems, inputs)
        push!(accepted, (inputs, computed))
    end
    return (; inputs = stack(first, accepted), computed = stack(last, accepted), rejections)
end

"""
$(TYPEDSIGNATURES)

Compute the points of a study with one formulation.
"""
function compute(problem::ParametricBuilder, formulation::AbstractFormulation,
        study::AbstractStudy = Combinatorial(); kw...)
    return compute(problem, ParametricBuilder(_ -> formulation, Gridspace()), study; kw...)
end

"""
$(TYPEDSIGNATURES)

Compute the points of a study with each formulation of a list. In the field `formulas` of the
results, the formulation has the name `formulation`.
"""
function compute(problem::ParametricBuilder, list::AbstractVector{<:AbstractFormulation},
        study::AbstractStudy = Combinatorial(); kw...)
    inputs = Gridspace(Grid((:formulation,), list))
    return compute(problem, ParametricBuilder(point -> point.formulation, inputs), study; kw...)
end

"""
$(TYPEDSIGNATURES)

Compute one problem with each formulation of a builder or of a list.
"""
function compute(problem::LineParametersProblem,
        formulation::Union{ParametricBuilder, AbstractVector{<:AbstractFormulation}}; kw...)
    return compute(ParametricBuilder(_ -> problem, Gridspace()), formulation; kw...)
end
