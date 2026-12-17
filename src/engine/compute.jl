"""
$(TYPEDSIGNATURES)

Return the admittivity of a medium from its resistivity and its relative permittivity at a
complex frequency:

```math
\\hat{y} = \\frac{1}{\\rho} + s \\varepsilon_0 \\varepsilon_r,
```

where ``\\hat{y}`` is the admittivity \\[S/m\\], ``\\rho`` the resistivity
\\[Ω·m\\], ``\\varepsilon_r`` the relative permittivity \\[dimensionless\\] and
``\\varepsilon_0`` the vacuum permittivity \\[F/m\\]. The complex frequency is
``s = \\mathrm{j} 2 \\pi f`` \\[1/s\\] at the frequency ``f`` \\[Hz\\].

# Arguments

- `rho`: resistivity \\[Ω·m\\].
- `eps_r`: relative permittivity \\[dimensionless\\].
- `s`: complex frequency \\[1/s\\].

# Returns

- Admittivity \\[S/m\\].
"""
function admittivity(rho::Real, eps_r::Real, s::Complex)
    return inv(rho) + s * (ε₀ * eps_r)
end

# An earth layer takes the admittivity of its resistivity and its relative permittivity.
function admittivity(layer::EarthLayer, s::Complex)
    return admittivity(layer.rho, layer.eps_r, s)
end

Γx(::Tuple{}, s::Complex) = zero(s)
Γx(Γ::Number, ::Complex) = Γ
function Γx(medium::EarthLayer, s::Complex)
    sqrt(s * (μ₀ * medium.mu_r) * admittivity(medium, s))
end

# At a sample, the coaxial formulation writes the constants of each of its formulas at the
# point.
function evaluate!(formulation::CoaxialFormulation, buffers, cables, sample::NamedTuple,
        s::Complex)
    map(formula -> evaluate!(formula, buffers, cables, sample, s), formulation.formulas)
    return buffers
end

# A conductor takes its resistivity at the temperature by the resistivity law of the
# formulation.
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :conductor}, f, θ) where {T <: Real}
    return admittivity(formulation.resistivity(material, θ), material.eps_r,
        Complex{T}(im * (2 * π * f)))
end

"""
$(TYPEDSIGNATURES)

Evaluate the admittivity law of insulators in the formulation, which depends on the
frequency and not on the temperature.

# Arguments

- `formulation`: coaxial or finite-element formulation with the material laws.
- `material`: insulator material.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- Admittivity \\[S/m\\].
"""
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :insulator}, f, θ) where {T <: Real}
    return formulation.insulation_admittance(material, f)
end

# A semicon layer takes the semicon admittivity law, which does not depend on the temperature.
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :semicon}, f, θ) where {T <: Real}
    return formulation.semicon_admittance(material, f)
end

"""
$(TYPEDSIGNATURES)

Accept a problem for a formula without a condition on the problem.

# Arguments

- `problem`: line-parameters problem.
- `AbstractFormulation`: formulation or formula without a more specific validation method.

# Returns

- `problem`, unchanged.
"""
validate(problem::LineParametersProblem, ::AbstractFormulation) = problem

"""
$(TYPEDSIGNATURES)

Allocate the coaxial computation arrays, with those of each distinct formula of the
formulation.

# Arguments

- `formulation`: formulas and reduction controls.
- `problem`: line-parameters problem.
- `input`: numerical input, with the [`CableData`](@ref) of the system in `data`, the
  `cables` as the earth formulas take them, and the `cable` of each conductor.

# Returns

- A named tuple with the records `conductor`, `insulation` and `dielectric`. A record has the
  admittivity `ŷ` \\[S/m\\] and the impedivity `ẑ` \\[Ω/m\\] of its regions.
- The record `insulation` has the impedivity alone, of the dielectric interval of each conductor.
- The same tuple contains `Zin`, `Zg` \\[Ω/m\\], `Pin`, `Pg` \\[m/F\\], the reductions
  `bundle` and `kron` with the arrays of the inversions after them, and formula-specific
  arrays.
- The same tuple contains `Z` \\[Ω/m\\] and `P` \\[m/F\\], the conductor matrices before the
  reductions.
- The same tuple contains `M` \\[Ω/m\\] and `∂M` \\[Ω\\], the modal matrix of the kept
  conductors and its derivative in ``\\Gamma_x``.
- The same tuple contains `Y`, where [`modal!`](@ref) writes the shunt admittance \\[S/m\\]
  of the kept conductors at a point, then its inverse.
- The same tuple contains `Mg` \\[Ω/m\\], the earth-return term of the modal equation of the
  cables (see [`modal!`](@ref)).
- The same tuple contains `proximity`, with a [`Proximity`](@ref) per stack in `Z`, at the
  order of the insulation impedance, and in `P`, at the order of the shunt.

# Notes

These terms are read by the formulas, and every other term is derived within each formula:

| Term | Where it is read | When it is computed |
| --- | --- | --- |
| `s` | the argument | the loop |
| geometry and layer map | `cables[i]`, with `x`, `y`, `radius` and `earth_layer`, and `data`, with the tubes and the dielectric layers | once, in `init` |
| `ŷ_i = 1/ρ_i + s ε₀ ε_r,i`, the admittivity of conductor `i`, with its resistivity at the operating temperature by the resistivity law, and `ẑ_i = s μ₀ μ_r,i`, its impedivity | `buffers.conductor.ŷ[i]`, `buffers.conductor.ẑ[i]` | per frequency, by [`stepfrequency!`](@ref) |
| `ẑ_i = s μ₀ μ_r,i`, the impedivity of the dielectric interval of conductor `i` | `buffers.insulation.ẑ[i]` | per frequency, by [`stepfrequency!`](@ref) |
| `ŷ_l`, the admittivity of dielectric layer `l`, by its law, and `ẑ_l = s μ₀ μ_r,l` | `buffers.dielectric.ŷ[l]`, `buffers.dielectric.ẑ[l]` | per frequency, by [`stepfrequency!`](@ref) |
| media, as described by the law and reduced by the model | `sample.media[t]`, a [`Medium`](@ref) with `rho`, `eps_r`, `mu_r` | per frequency, by the model of the slot `equivalent_earth` |
| `ŷ_t = 1/ρ_t + s ε₀ ε_r,t`, the admittivity of medium `t`, `ẑ_t = s μ₀ μ_r,t`, its impedivity, and `γ_t² = ẑ_t ŷ_t` | `sample.media[t].ŷ`, `sample.media[t].ẑ`, `sample.media[t].γ²` | with the medium |
| `Γ_x`, the longitudinal wavenumber | `sample.Γ` | per sample. At the prescribed wave, from the option `Γ` of the earth formulas |
| `κ_t = sqrt(γ_t² − Γ_x²)`, the transverse wavenumber of medium `t`. At the prescribed wave it is the root with a positive real part. At a point of the loop of the modes it is the root that continues the mode's | `sample.κ[t]` | per sample |
"""
function initialize_buffers(
        formulation::CoaxialFormulation, problem::LineParametersProblem{T},
        input::NamedTuple) where {T <: Real}
    (; data, cables) = input
    n = length(data.conductors)
    l = length(data.layers)
    c = length(cables)
    # The proximity effect in each stack, for each field at the order of its formula.
    (; insulation_impedance, shunt) = formulation
    proximity = map(
        formula -> [Proximity{T}(data, a, formula.options.order)
                    for a in eachindex(data.stacks)],
        (Z = insulation_impedance, P = shunt))
    reductions = initialize_buffers(T, problem.system, formulation.options)
    m = length(reductions.kron.kept)
    base = merge(
        (conductor = (ŷ = Vector{Complex{T}}(undef, n), ẑ = Vector{Complex{T}}(undef, n)),
            insulation = (ẑ = Vector{Complex{T}}(undef, n),),
            dielectric = (
                ŷ = Vector{Complex{T}}(undef, l), ẑ = Vector{Complex{T}}(undef, l)),
            Zin = Matrix{Complex{T}}(undef, n, n),
            Pin = Matrix{Complex{T}}(undef, n, n),
            Zg = Matrix{Complex{T}}(undef, c, c),
            Pg = Matrix{Complex{T}}(undef, c, c),
            Z = Matrix{Complex{T}}(undef, n, n),
            P = Matrix{Complex{T}}(undef, n, n),
            M = Matrix{Complex{T}}(undef, m, m),
            ∂M = Matrix{Complex{T}}(undef, m, m),
            Y = Matrix{Complex{T}}(undef, m, m),
            Mg = Matrix{Complex{T}}(undef, c, c),
            proximity),
        reductions)
    return foldl(
        (buffers, formula) -> initialize_buffers(formula, cables, buffers),
        formulation.formulas; init = base)
end

"""
$(TYPEDSIGNATURES)

Return the impedance that a dielectric layer presents to a harmonic field at one radius
with a load at the other radius:

```math
Z' = z \\frac{Z + z \\tau}{z + Z \\tau}, \\qquad
\\tau = \\tanh\\left(n \\ln\\frac{r_\\mathrm{ex}}{r_\\mathrm{in}}\\right).
```

For the magnetic field, ``z = \\hat{z} / (2\\pi n)`` \\[Ω/m\\] is the medium's
impedance from Schelkunoff 1934, equation (127) [Schelkunoff1934](@cite).
For the electric field, ``z = s / (2\\pi n \\hat{y})`` \\[m/F\\] is its potential coefficient.
Here ``s`` is complex frequency \\[1/s\\], ``\\hat{z}`` the impedivity of the layer \\[Ω/m\\],
and ``\\hat{y}`` its admittivity \\[S/m\\].

# Arguments

- `n`: positive harmonic order \\[dimensionless\\].
- `r_in`: positive inner radius \\[m\\].
- `r_ex`: positive outer radius \\[m\\].
- `z`: medium impedance \\[Ω/m\\] or potential coefficient \\[m/F\\] at order `n`.
- `Z`: load at the opposite radius, in the same units as `z`.

# Returns

- Impedance or potential coefficient at the layer's opposite radius, in the same
  units as `z`.

# Notes

The layer may be traversed in either direction, inward or outward. At zero width it returns
the load, with outer-radius derivative ``n(z^2 - Z^2)/(zr)`` at the common radius ``r``
\\[m\\]. In the continuous limit of zero order, the magnetic result approaches
``Z + \\hat{z} \\ln(r_\\mathrm{ex}/r_\\mathrm{in})/(2\\pi)``.
"""
function (::Union{AbstractInsulationImpedance, AbstractShunt})(
        n::Int, r_in::T, r_ex::T, z::Complex{T}, Z::Complex{T}) where {T <: Real}
    τ = tanh(n * log1p((r_ex - r_in) / r_in))
    return z * (Z + z * τ) / (z + Z * τ)
end

"""
$(TYPEDEF)

The state of a computation of line parameters, from [`init`](@ref) to the record that
[`solve!`](@ref) returns. It holds the problem with its numerical input, the formulation with
the options of the computation, the buffers, and the destinations of the record. It is at one
frequency, `f` with its media, whose terms [`stepfrequency!`](@ref) computes into the buffers.
[`step!`](@ref) computes the next frequency of the problem.

Called with two destinations and a sample, `state(Z, Y, sample)`, the state writes the series
impedances and the shunt admittances at the sample.

$(TYPEDFIELDS)
"""
mutable struct Computation{
    F <: AbstractFormulation, T <: Real, P, O, I, B, A, R, Q, V, C, M}
    "Formulation of the computation."
    const formulation::F
    "Cable system, earth, temperature, and frequencies."
    const problem::P
    "Backend controls."
    const options::O
    "Numerical input of the formulation: the cable geometry or the field model."
    const input::I
    "Preallocated arrays of the formulation."
    const buffers::B
    "Series impedances of the record \\[Ω/m\\], by row, column, and frequency."
    const Z::A
    "Shunt admittances of the record \\[S/m\\], in the same order."
    const Y::A
    "Arrays of the trace of the record, empty where the option `trace` is not set."
    const trace::R
    "Roots `Γ` \\[1/m\\] and current vectors `Ti` of the modes by frequency, `()` without modes."
    const roots::Q
    "Whether the modes form the pair at each frequency, `()` without modes."
    const valid::V
    """
    The tracking of the modes from one frequency to the next, `()` without modes: the
    eigenpairs of `Y Z`, each mode's at its last accepted point, the last accepted points of
    each mode, and the basis of the vectors of a transposed line.
    """
    const eigentracking::C
    "Index of the last frequency of the problem computed, 0 before the first."
    k::Int
    "Frequency of the terms in the buffers \\[Hz\\], zero before the first."
    f::T
    "The air and the equivalent earth at `f`."
    media::M
end

"""
$(TYPEDSIGNATURES)

Fill the admittivity and the impedivity of every region of the cables at one frequency, the
terms available to every formula. The admittivity of a conductor or a dielectric layer is
that of [`admittivity`](@ref), by the laws of the formulation. Their impedivity is
``\\hat{z} = s \\mu_0 \\mu_r``, and the permeability of the dielectric interval of a
conductor includes the helical correction. The complex frequency is
``s = \\mathrm{j} 2 \\pi f`` \\[1/s\\]. The terms of the air and the equivalent earth are
those of `media`.

Then write the matrices inside the cables, `Zin` by [`impedance!`](@ref) of the internal and
insulation impedances and `Pin` by [`potential!`](@ref) of the shunt.

The materials are at the temperature of the problem.

# Arguments

- `state`: computation of the coaxial formulation, with the records `conductor`,
  `insulation` and `dielectric`, and `proximity`, in its buffers.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at the frequency.

# Returns

- `state`, at the frequency `f` and the `media`. Its buffers have the admittivity \\[S/m\\]
  and the impedivity \\[Ω/m\\] of every record, `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
"""
function stepfrequency!(state::Computation{<:CoaxialFormulation, T}, f::Real,
        media::NTuple{2, Medium}) where {T <: Real}
    (; formulation, buffers, input) = state
    (; conductor, insulation, dielectric) = buffers
    (; data) = input
    (; conductors, layers) = data
    θ = state.problem.temperature
    state.f = f
    state.media = media
    s = Complex{T}(im * (2 * π * f))
    for i in eachindex(conductor.ŷ)
        conductor.ŷ[i] = admittivity(formulation, conductors[i].material, f, θ)
        conductor.ẑ[i] = s * (μ₀ * conductors[i].material.mu_r)
        insulation.ẑ[i] = s * (μ₀ * conductors[i].mu_r_ins)
    end
    for l in eachindex(dielectric.ŷ)
        dielectric.ŷ[l] = admittivity(formulation, layers[l].material, f, θ)
        dielectric.ẑ[l] = s * (μ₀ * layers[l].material.mu_r)
    end
    (; internal_impedance, insulation_impedance, shunt) = formulation
    # The matrices inside the cables at the frequency.
    impedance!(internal_impedance, insulation_impedance, buffers.Zin, buffers, data, s)
    potential!(shunt, buffers.Pin, buffers, data, s)
    return state
end

"""
$(TYPEDSIGNATURES)

Compute the next frequency of the problem: write the series impedances and the shunt
admittances at the sample of the prescribed wave into the arrays of the record, and under the
option `trace` the intermediate matrices. The sample has the frequency, its media, the
longitudinal wavenumber prescribed by the formulation or its earth formulas, zero where none
is prescribed, and no transverse wavenumbers, so that each medium takes its principal root.

# Arguments

- `state`: computation of the coaxial formulation without modes.

# Returns

- `state`, with `k` the index of the frequency.
"""
function step!(state::Computation{<:CoaxialFormulation{Tuple{}}, T}) where {T <: Real}
    (; problem, formulation, input, buffers, Z, Y, trace, options) = state
    (; Zin, Pin, Zg, Pg) = buffers
    k = state.k += 1
    f = problem.frequencies[k]
    state(view(Z,:,:,k), view(Y,:,:,k),
        (; f,
            media = formulation.equivalent_earth(
                problem.earth, formulation.earth_properties, f),
            Γ = Complex{T}(Γx(Γx(formulation), Complex{T}(im * (2 * π * f)))), κ = ()))
    if options.trace
        copyto!(view(trace.Zin,:,:,k), Zin)
        copyto!(view(trace.Pin,:,:,k), Pin)
        copyto!(view(trace.Zg,:,:,k), Zg)
        copyto!(view(trace.Pg,:,:,k), Pg)
        # The conductor matrices before the reductions, which overwrite them in the buffers.
        (; cable) = input
        for j in eachindex(cable), i in eachindex(cable)

            trace.Z[i, j, k] = Zin[i, j] + Zg[cable[i], cable[j]]
            trace.P[i, j, k] = Pin[i, j] + Pg[cable[i], cable[j]]
        end
    end
    return state
end

"""
    (state::Computation)(Z, Y, sample)

Write the series impedances and shunt admittances at a sample: the frequency `f` with its
`media`, the longitudinal wavenumber `Γ` and the transverse wavenumbers `κ` of the two media.
Where the frequency of the sample is not that of `state`, compute the terms of the frequency
first by [`stepfrequency!`](@ref). A sample without transverse wavenumbers, `κ = ()`, takes for
each medium the root with a positive real part,

```math
\\kappa_t = \\sqrt{\\gamma_t^2 - \\Gamma_x^2}.
```

Write the constants of each formula at the sample into its block, and write the earth-return
matrices. The conductor matrices are their sums with the matrices inside the cables,

```math
Z_{ij} = Z_{\\mathrm{in}, ij} + Z_{g, c_i c_j}, \\qquad
P_{ij} = P_{\\mathrm{in}, ij} + P_{g, c_i c_j},
```

where ``c_i`` is the cable of conductor ``i``. Apply the bundle and Kron reductions. The
admittance is

```math
Y = s P_{\\mathrm{r}}^{-1},
```

where ``P_{\\mathrm{r}}`` is the reduced potential matrix \\[m/F\\] and
``s = \\mathrm{j} 2 \\pi f`` the complex frequency \\[1/s\\]. Apply the ideal transposition
after reduction when selected.

At a sample of the frequency of `state`, the method does not change `Zin` and `Pin`, which
depend on the frequency alone. The frequency of a sample need not be one of the problem.

# Arguments

- `state`: computation of the coaxial formulation.
- `Z`: destination series-impedance matrix \\[Ω/m\\].
- `Y`: destination shunt-admittance matrix \\[S/m\\].
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point, with its longitudinal
  wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\]. With `κ = ()`, the
  method takes the principal roots.

# Returns

- `Z`, with computed entries \\[Ω/m\\]. The method also fills `Y`.
"""
function (state::Computation{<:CoaxialFormulation, T})(Z::AbstractMatrix{Complex{T}},
        Y::AbstractMatrix{Complex{T}}, sample::NamedTuple) where {T <: Real}
    sample.f == state.f || stepfrequency!(state, sample.f, sample.media)
    (; formulation, buffers, input) = state
    (; Zin, Pin, Zg, Pg, bundle, kron, identity, pivots) = buffers
    (; media, Γ) = sample
    κ = sample.κ === () ? map(medium -> sqrt(medium.γ² - Γ^2), media) : sample.κ
    sample = merge(sample, (; κ))
    s = Complex{T}(im * (2 * π * sample.f))
    (; cables, cable) = input
    evaluate!(formulation, buffers, cables, sample, s)
    impedance!(formulation, Zg, buffers, cables, sample, s)
    potential!(formulation, Pg, buffers, cables, sample, s)
    for j in eachindex(cable), i in eachindex(cable)

        buffers.Z[i, j] = Zin[i, j] + Zg[cable[i], cable[j]]
        buffers.P[i, j] = Pin[i, j] + Pg[cable[i], cable[j]]
    end
    # The reduced matrix is a view of the reduction, so Z is copied before P reduces.
    copyto!(Z, evaluate!(kron, evaluate!(bundle, buffers.Z)))
    P_r = evaluate!(kron, evaluate!(bundle, buffers.P))
    ldiv!(Y, factorize!(P_r, pivots), identity)
    Y .*= s
    if formulation.options.transposition
        transposition!(Z)
        transposition!(Y)
    end
    return Z
end

"""
$(TYPEDSIGNATURES)

Validate the problem for the coaxial formulation and its formulas, and return its computation
before the first frequency, with its numerical input, its buffers and the destinations of its
record. Before it, warn once for each quantity whose values in the computation lie outside
the [`domain`](@ref) of a formula of the formulation.

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: coaxial formulas and formulation controls.
- `options`: backend controls.

# Returns

- A [`Computation`](@ref).

# Errors

- Throws the errors of [`validate(options, formulation)`](@ref validate) on the controls of
  the loop of the modes, [`validate(problem, formulation)`](@ref validate),
  the [`CableData`](@ref) constructor, [`validate(cables, formulation)`](@ref validate) and
  [`validate(data, formulation, problem)`](@ref validate).
"""
function init(problem::LineParametersProblem, formulation::CoaxialFormulation,
        options::ComputationOptions{LCMBackend})
    validate(options, formulation)
    validate(problem, formulation)
    T = typeof(problem.temperature)
    data = CableData(problem.system)
    data isa CableData{T} || (data = map(Base.Fix1(convert, T), data))
    # The cables as the earth formulas take them: the circle of each, the layer of the earth
    # at its center, 1 for the air. `cable` is the cable of each conductor.
    depths = cumsum([layer.thickness for layer in Base.tail(problem.earth.layers)])
    (; conductors, stacks) = data
    cables = map(first(stacks).members) do m
        x, y = stacks[m].axis
        return (; x, y, radius = conductors[last(stacks[m].conductors)].r_ins_ex,
            earth_layer = y > 0 ? 1 : 1 + searchsortedfirst(depths, -y))
    end
    cable = [k for (k, m) in enumerate(first(stacks).members) for _ in stacks[m].enclosed]
    input = (; data, cables, cable)
    validate(cables, formulation)
    validate(data, formulation, problem)
    validate(merge(domain(problem, formulation.options), domain(input, problem)), formulation)
    buffers = initialize_buffers(formulation, problem, input)
    media = [formulation.equivalent_earth(problem.earth, formulation.earth_properties, f)
             for f in problem.frequencies]
    validate(media, formulation.equivalent_earth, problem.frequencies)
    return Computation(problem, input, formulation, buffers, options)
end

"""
$(TYPEDSIGNATURES)

Return the line parameters of `problem` by the coaxial formulas: the record of
[`solve!`](@ref) on the computation of [`init`](@ref).

# Arguments

- `LCMBackend`: backend by which the coaxial formulas are evaluated.
- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: coaxial formulas and formulation controls.
- `options`: backend controls. With the option `trace` set to `true`, the intermediate
  matrices are retained.

# Returns

- A [`LineParameters`](@ref) record, or with a formula of [`Modes`](@ref) in the slot `modes`
  a [`PropagationParameters`](@ref) record.

# Errors

- Throws the errors of [`init`](@ref) and [`solve!`](@ref).
"""
function compute(::LCMBackend, problem::LineParametersProblem,
        formulation::CoaxialFormulation, options::ComputationOptions{LCMBackend})
    return solve!(init(problem, formulation, options))
end

"""
$(TYPEDSIGNATURES)

Return the computation of `problem` before its first frequency, with the destinations of its
record allocated: the arrays of `Z` and `Y`, and those of the trace. The trace has the
conductor matrices before the reductions, the matrices inside the cables and those of the
earth return, or six empty arrays.

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `input`: numerical input, with the [`CableData`](@ref) of the system in `data`, the
  `cables` as the earth formulas take them, and the `cable` of each conductor.
- `formulation`: coaxial formulas and formulation controls, without modes.
- `buffers`: preallocated material, matrix, and formula arrays.
- `options`: backend controls. With the option `trace` set to `true`, the intermediate
  matrices are retained.

# Returns

- A [`Computation`](@ref) with `k = 0`.
"""
function Computation(problem::LineParametersProblem{T}, input::NamedTuple,
        formulation::CoaxialFormulation{Tuple{}}, buffers,
        options::ComputationOptions{LCMBackend}) where {T <: Real}
    n = length(input.data.conductors)
    c = length(input.cables)
    m = length(buffers.kron.kept)
    nf = length(problem.frequencies)
    Z = Array{Complex{T}, 3}(undef, m, m, nf)
    Y = Array{Complex{T}, 3}(undef, m, m, nf)
    sizes = options.trace ? (n, n, n, n, c, c) : (0, 0, 0, 0, 0, 0)
    trace = NamedTuple{(:Z, :P, :Zin, :Pin, :Zg, :Pg)}(map(
        order -> Array{Complex{T}, 3}(undef, order, order, options.trace ? nf : 0), sizes))
    return Computation(
        formulation, problem, options, input, buffers, Z, Y, trace, (), (), (), 0,
        zero(T), formulation.equivalent_earth(problem.earth, formulation.earth_properties,
            first(problem.frequencies)))
end

"""
$(TYPEDSIGNATURES)

Compute the frequencies of the problem that remain by [`step!`](@ref), and return the record
of the computation.

# Arguments

- `state`: computation of the coaxial formulation without modes.

# Returns

- A [`LineParameters`](@ref) record with series impedances in \\[Ω/m\\], shunt admittances
  in \\[S/m\\], conductor labels, and the selected trace arrays.
"""
function solve!(state::Computation{<:CoaxialFormulation{Tuple{}}, T}) where {T <: Real}
    (; problem, buffers, formulation, Z, Y, trace) = state
    while state.k < length(problem.frequencies)
        step!(state)
    end
    return LineParameters{T}(Z, Y, problem.frequencies, buffers.kron.terminals,
        convert(T, problem.system.line_length), formulation, trace)
end
