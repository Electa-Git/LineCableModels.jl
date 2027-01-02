"""
    LineCableModelsPowerDynamicsExt

Convert the π circuit of a cable or an overhead line to a line of PowerDynamics. The component
`PiLine(circuit; name, Vbase)` is a branch to combine with others, and
`compile_line(circuit; Vbase, src, dst)` returns the line between two buses. With a vector of
circuits, `compile_line` returns a line that depends on the frequency, with one section per circuit.
"""
module LineCableModelsPowerDynamicsExt

import PowerDynamics: compile_line
import PowerDynamics.Library: PiLine
using LineCableModels: PiModel, admittance, fortescue, impedance
using LinearAlgebra: norm
using PowerDynamics: Terminal, Zbase, get_Sbase, get_fbase, set_pfmodel!
using PowerDynamics.ModelingToolkitBase: @parameters, @variables
using PowerDynamics.ModelingToolkitBase: D_nounits, Equation, System, t_nounits

"""
    positive(circuit)

Return the elements of a π circuit of three phases in the positive sequence, by frequency: the series
impedance of the last end \\[Ω\\], and the shunt admittances of the first and of the last end \\[S\\].
It throws an `ArgumentError` when the circuit does not have three phases.
"""
function positive(sequences::PiModel{K, T, :sequences}) where {K, T}
    Y = admittance(sequences)
    return impedance(sequences).last[2, 2, :], Y.first[2, 2, :], Y.last[2, 2, :]
end

function positive(circuit::PiModel{K, T, :conductors}) where {K, T}
    length(circuit.terminals) == 3 || throw(ArgumentError(
        "a line of PowerDynamics has three phases, and the circuit has the rows " *
        "$(join(circuit.terminals, ", ")). Give the circuit of one cable system, with its " *
        "sheaths grounded in the route, as in bothends(line, line_length, :sheath)"))
    return positive(fortescue(circuit))
end

"""
    fundamental(frequencies)

Return the index of the frequency `get_fbase()` of PowerDynamics among the `frequencies` of a circuit
\\[Hz\\]. It throws an `ArgumentError` when the circuit does not have this frequency.
"""
function fundamental(frequencies)
    # `get_fbase()` is 59.99999999999999 after `set_fbase!(60)`, because it is stored in rad/s.
    k = findfirst(≈(get_fbase()), frequencies)
    isnothing(k) && throw(ArgumentError(
        "the circuit has no frequency of $(round(get_fbase(); digits = 6)) Hz, that of " *
        "PowerDynamics. Add it to the `frequencies` of the LineParametersProblem, or set that of " *
        "PowerDynamics by `set_fbase!`"))
    return k
end

"""
    PiLine(circuit::PiModel; name, Vbase, kwargs...)

Return the `PiLine` of PowerDynamics for the positive sequence of a π circuit. The first end of the
circuit is the `src` end of the line. The `circuit` has three phases, or it is the result of
`fortescue` for them. `PiLine` has one series impedance, that of the last end of the circuit.

`Vbase` is that of the bus at the `src` end, between lines \\[kV\\]. The power base is `get_Sbase()` of
PowerDynamics. The other keywords are those of `PiLine` in PowerDynamics.

The circuit is read at the frequency `get_fbase()` of PowerDynamics. The method throws an
`ArgumentError` when the circuit does not have this frequency or three phases.

# Examples

A cable between two buses with the bases 380 kV and 400 kV:

```julia
cable = Library.PiLine(circuit; name = :cable, Vbase = 380.0, r_dst = 400 / 380)
```
"""
function PiLine(circuit::PiModel; name, Vbase, kwargs...)
    k = fundamental(circuit.frequencies)
    base = Zbase(get_Sbase(), Vbase)
    z, y1, y2 = getindex.(positive(circuit), k)
    return PiLine(; name, parameters(z / base, y1 * base, y2 * base)..., kwargs...)
end

"""
    parameters(z, y1, y2)

Return the parameters of `PiLine` in PowerDynamics for a series impedance and the shunt admittances at the
`src` and the `dst` end, per unit.
"""
function parameters(z, y1, y2)
    return (R = real(z), X = imag(z), G_src = real(y1), B_src = imag(y1), G_dst = real(y2),
        B_dst = imag(y2))
end

"""
    compile_line(circuit::PiModel; Vbase, src, dst, kwargs...)

Return the line of a PowerDynamics network between the buses `src` and `dst`, with the positive
sequence of a π circuit. Its only branch is `PiLine(circuit; name = :piline, Vbase)`. The other keywords
are those of `compile_line` in PowerDynamics.

`Vbase` is that of the two buses, between lines \\[kV\\]. PowerDynamics also uses it for the voltages in
kV and the currents in kA at the ends of the line.

# Examples

A cable of 12 km with cross-bonded sheaths, between two buses of 30 kV:

```julia
circuit = ExactPi(repeat(crossbonded(line, (500, 500, 500), :sheath), 8))
source = pfSlack(V = 1.0; vidx = 1, Vbase = 30.0)
load = pfPQ(P = -0.2, Q = -0.05; vidx = 2, Vbase = 30.0)
cable = compile_line(circuit; Vbase = 30.0, src = 1, dst = 2)
solve_powerflow(Network([source, load], [cable]))
```
"""
function compile_line(circuit::PiModel; Vbase, kwargs...)
    return compile_line(PiLine(circuit; name = :piline, Vbase);
        src₊Vbase = Vbase, dst₊Vbase = Vbase, kwargs...)
end

"""
    branches(z, frequencies, k)

Return the resistances and the reactances of series RL branches in parallel, whose impedance is `z` over
the `frequencies` \\[Hz\\]. They have the unit of `z`, and the reactances are those at the frequency `k`.

The admittance of the branches is ``\\sum_m g_m / (1 + \\mathrm{j} f / f_m)``, with the resistance
``1 / g_m`` and the corner frequency ``f_m`` of the branch ``m``. The corner frequencies are given: ten
per decade from a tenth of the lowest frequency to ten times the highest, and that of `z` at each
frequency. The ``g_m`` are the non-negative least-squares solution for the relative error of the
impedance, and most of them are zero. For one frequency, the result is one branch.
"""
function branches(z, frequencies, k)
    low, high = extrema(frequencies)
    corners = [exp10.(range(log10(low) - 1, log10(high) + 1; step = 0.1));
               filter(>(0), @. frequencies * real(z) / imag(z))]
    # The weight makes the impedance at the frequency `k` that of the circuit, because the power flow
    # of the cable is then the one of `compile_line(circuit)`.
    weights = ifelse.(eachindex(frequencies) .== k, 1000.0, 1.0)
    A = @. weights * z / (1 + im * frequencies / corners')
    g = nonnegative([real(A); imag(A)], [weights; zero(weights)])
    m = findall(>(0), g)
    return 1 ./ g[m], frequencies[k] ./ (corners[m] .* g[m])
end

"""
    nonnegative(A, b)

Return the vector `x` without negative entries that minimizes the norm of `A * x - b`, by the active-set
algorithm of Lawson and Hanson (Solving Least Squares Problems, SIAM 1995, chapter 23).
"""
function nonnegative(A, b)
    x = zeros(size(A, 2))
    free = falses(length(x))
    limit = length(b) * eps() * norm(b) .* norm.(eachcol(A))
    gradient = A' * b
    while any(.!free .& (gradient .> limit))
        free[argmax(ifelse.(free, -Inf, gradient ./ limit))] = true
        y = zero(x)
        y[free] = A[:, free] \ b
        while any(y[free] .<= 0)
            blocked = findall(free .& (y .<= 0))
            x += minimum(x[blocked] ./ (x[blocked] - y[blocked])) * (y - x)
            free[blocked[x[blocked] .<= eps() * maximum(x)]] .= false
            x[.!free] .= 0
            y = zero(x)
            y[free] = A[:, free] \ b
        end
        x = y
        gradient = A' * (b - A * x)
    end
    return x
end

"""
    compile_line(circuits::AbstractVector{<:PiModel}; Vbase, src, dst, kwargs...)

Return the line of a PowerDynamics network between the buses `src` and `dst`, with the positive sequence
of a cable or an overhead line over the frequencies of its π circuits. Each circuit is that of one
section, in order from `src` to `dst`.

The line has the shunt admittance of each section at the middle of the section, and a series impedance
between two of them and at each end. The shunt is a capacitance and a conductance, those at the
frequency `get_fbase()`. The series impedance is that of RL branches in parallel, which follow the
resistance and the inductance of the circuits over their frequencies. The voltages of the shunts and the
currents of the branches are states of the line. For the power flow, the line has the `PiLine` with the
same currents at `get_fbase()`.

`Vbase` is that of the two buses, between lines \\[kV\\]. The other keywords are those of `compile_line` in
PowerDynamics.

The method throws an `ArgumentError` when a circuit does not have three phases, when the circuits have
unlike frequencies, or when the frequency `get_fbase()` is not one of them.

# Examples

A cable of 12 km with cross-bonded sheaths, in eight sections of 1.5 km. The `frequencies` of its line
parameters are from 1 Hz to 5 kHz, and 50 Hz is one of them:

```julia
section = NominalPi(crossbonded(line, (500, 500, 500), :sheath))
cable = compile_line(fill(section, 8); Vbase = 30.0, src = 1, dst = 2)
```
"""
function compile_line(circuits::AbstractVector{<:PiModel}; Vbase, kwargs...)
    (; frequencies) = first(circuits)
    all(circuit -> circuit.frequencies == frequencies, circuits) || throw(ArgumentError(
        "the sections of a line must have the same frequencies"))
    k = fundamental(frequencies)
    base = Zbase(get_Sbase(), Vbase)
    elements = positive.(circuits)
    halves = [z / 2base for (z, _, _) in elements]
    shunts = [(y1[k] + y2[k]) * base for (_, y1, y2) in elements]
    series = map(z -> branches(z, frequencies, k),
        [[first(halves)]; halves[1:(end - 1)] + halves[2:end]; [last(halves)]])
    bases = (; src₊Vbase = Vbase, dst₊Vbase = Vbase)
    line = compile_line(sections(series, shunts; name = :sections); bases..., kwargs...)
    steady = PiLine(; name = :piline, parameters(equivalent(series, shunts)...)...)
    set_pfmodel!(line, compile_line(steady; bases...))
    return line
end

"""
    sections(series, shunts; name)

Return the component of a line in sections, from the resistances and the reactances of the `series`
branches and the admittances of the `shunts` between them, per unit at the frequency `get_fbase()`.

The states are the voltages `u_r_n`, `u_i_n` of the shunt `n` and the currents `i_r_n_m`, `i_i_n_m` of the
branch `m` of the series impedance `n`, in the rotating frame of PowerDynamics.
"""
function sections(series, shunts; name)
    src, dst = Terminal(; name = :src), Terminal(; name = :dst)
    t = t_nounits
    @parameters ωbase [bound_to = :systembase₊ωbase] ωframe [bound_to = :systembase₊ωframe]
    state(x, n) = [only(@variables $(Symbol(x, axis, n))(t) [guess = 0])
                   for axis in (:_r_, :_i_)]
    u = [[[src.u_r, src.u_i]]; [state(:u, n) for n in eachindex(shunts)];
         [[dst.u_r, dst.u_i]]]
    i = [[state(:i, "$(n)_$m") for m in eachindex(R)] for (n, (R, X)) in enumerate(series)]

    # The derivative of `x` is zero in the rotating frame for a phasor at the network frequency.
    derivative(x, rate) = D_nounits.(x) .~ ωbase * (rate + ωframe * [x[2], -x[1]])
    equations = Equation[]
    for (n, (R, X)) in enumerate(series), m in eachindex(R)

        append!(equations, derivative(i[n][m], (u[n] - u[n + 1] - R[m] * i[n][m]) / X[m]))
    end
    for (n, Y) in enumerate(shunts)
        current = sum(i[n]) - sum(i[n + 1]) - real(Y) * u[n + 1]
        append!(equations, derivative(u[n + 1], current / imag(Y)))
    end
    append!(equations, [src.i_r, src.i_i] .~ -sum(first(i)), [dst.i_r, dst.i_i] .~
                                                             sum(last(i)))
    states = [reduce(vcat, u[2:(end - 1)]); reduce(vcat, reduce(vcat, i))]
    return System(equations, t, states, [ωbase, ωframe]; systems = [src, dst], name)
end

"""
    equivalent(series, shunts)

Return the series impedance and the two shunt admittances of the π circuit with the same currents at
its two ends as the line of [`sections`](@ref), at the frequency of the reactances.
"""
function equivalent(series, shunts)
    impedances = [inv(sum(inv.(complex.(R, X)))) for (R, X) in series]
    chain = [1 first(impedances); 0 1]
    for (y, z) in zip(shunts, impedances[2:end])
        chain *= [1 0; y 1] * [1 z; 0 1]
    end
    z = chain[1, 2]
    return z, (chain[2, 2] - 1) / z, (chain[1, 1] - 1) / z
end

end
