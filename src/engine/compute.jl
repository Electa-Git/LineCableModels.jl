"""
$(TYPEDSIGNATURES)

Return the admittivity [Harrington2001](@cite) of a medium from its resistivity and its
relative permittivity at a complex frequency:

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

# The admittivity of a layer has its conduction, its polarization loss and its displacement
# current. A layer that a relation of the soil describes has its loss in the resistivity.
function admittivity(layer::EarthLayer, s::Complex)
    (; ρ, εᵣ, tanδ) = layer.electric
    return admittivity(ρ, εᵣ, s) + abs(s) * (ε₀ * εᵣ * tanδ)
end

Γx(::Tuple{}, s::Complex) = zero(s)
Γx(Γ::Number, ::Complex) = Γ
function Γx(medium::EarthLayer, s::Complex)
    sqrt(s * (μ₀ * medium.electric.μᵣ) * admittivity(medium, s))
end

# At a sample, the coaxial formulation writes the constants of each of its formulas at the
# point.
function evaluate!(formulation::CoaxialFormulation, buffers, cables, sample::NamedTuple,
        s::Complex)
    map(formula -> evaluate!(formula, buffers, cables, sample, s), formulation.formulas)
    return buffers
end

# A conductor takes its resistivity at the temperature by the resistivity relation of the
# formulation.
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :conductor}, f, θ) where {T <: Real}
    return admittivity(resistivity(formulation.resistivity, material.electric, θ),
        material.electric.εᵣ, Complex{T}(im * (2T(π) * f)))
end

"""
$(TYPEDSIGNATURES)

Evaluate the admittivity relation of insulators in the formulation, which depends on the
frequency and not on the temperature.

# Arguments

- `formulation`: coaxial or finite-element formulation with the constitutive relations.
- `material`: insulator material.
- `f`: frequency \\[Hz\\].
- `θ`: temperature \\[°C\\].

# Returns

- Admittivity \\[S/m\\].
"""
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :insulator}, f, θ) where {T <: Real}
    return formulation.insulation_admittance(material.electric, f)
end

# A semicon layer takes the semicon admittivity relation, which does not depend on the
# temperature.
function admittivity(formulation::Union{CoaxialFormulation, FEM},
        material::Material{T, :semicon}, f, θ) where {T <: Real}
    return formulation.semicon_admittance(material.electric, f)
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
- `input`: numerical input of [`init`](@ref).

# Returns

- A named tuple with `solenoid`, the matrix of the axial fields of the conductors, from
  [`solenoid_correction`](@ref LineCableModels.DataModel.solenoid_correction).
- The same tuple contains the [`SurfaceCurrent`](@ref) and the [`BoundaryCharge`](@ref) of each cable, in
  `current` and in `charge`. Its `filler` has the `matrix` of the largest filler of a cable, the part
  `returned` by each order at its bore and the `pivots` of its LU decomposition, in which one
  filler is solved at a time.
- The same tuple contains `Zin`, `Zg` \\[Ω/m\\], `Pin`, `Pg` \\[m/F\\], the reductions
  `bundle` and `kron` with the arrays of the inversions after them, and the arrays of the
  earth formulas for the `cables`. The arrays of these formulas for the `metals` are in
  `metals`, the same arrays where the two lists are one.
- The same tuple contains `Z` \\[Ω/m\\] and `P` \\[m/F\\], the conductor matrices before the
  reductions.
- The same tuple contains `M` \\[Ω/m\\] and `∂M` \\[Ω\\], the modal matrix of the kept
  conductors and its derivative in ``\\Gamma_x``.
- The same tuple contains `Y`, where [`modal!`](@ref) writes the shunt admittance \\[S/m\\]
  of the kept conductors at a point, then its inverse.
- The same tuple contains `Mg` \\[Ω/m\\], the earth-return term of the modal equation of the
  cables (see [`modal!`](@ref)).

# Notes

These terms are read by the formulas, and every other term is derived within each formula:

| Term | Where it is read | When it is computed |
| --- | --- | --- |
| `s` | the argument | the loop |
| geometry and layer map | `cables[i]`, the cables for the potential coefficients and the metals for the impedances, with `x`, `y`, `radius` and `earth_layer`, and `data`, the [`CableData`](@ref) of the system | once, in `init` |
| `ŷ`, the admittivity of a tube by the relation of its material, and `ẑ = s μ₀ μ_r`, its impedivity | the arguments of the formulas of the interior | per frequency and tube, by [`assemble!`](@ref) |
| media, as described by the relation and reduced by the model | `sample.media[t]`, a [`Medium`](@ref) with `ρ`, `εᵣ`, `μᵣ` | per frequency, by the model of the slot `equivalent_earth` |
| `ŷ_t = 1/ρ_t + s ε₀ ε_r,t`, the admittivity of medium `t`, `ẑ_t = s μ₀ μ_r,t`, its impedivity, and `γ_t² = ẑ_t ŷ_t` | `sample.media[t].ŷ`, `sample.media[t].ẑ`, `sample.media[t].γ²` | with the medium |
| `Γ_x`, the longitudinal wavenumber | `sample.Γ` | per sample. At the prescribed wave, from the option `Γ` of the earth formulas |
| `κ_t = sqrt(γ_t² − Γ_x²)`, the transverse wavenumber of medium `t`. At the prescribed wave it is the root with a positive real part. At a point of the loop of the modes it is the root that continues the mode's | `sample.κ[t]` | per sample |
"""
function initialize_buffers(
        formulation::CoaxialFormulation, problem::LineParametersProblem{T},
        input::NamedTuple) where {T <: Real}
    (; data, magnetic, cables, metals) = input
    (; internal_impedance, shunt) = formulation
    # A formula without the option `order` has the surface impedances of the order 0 alone.
    (; options) = internal_impedance
    order = hasproperty(options, :order) ? options.order : 0
    current = [SurfaceCurrent(cable, order) for cable in magnetic.members]
    charge = [BoundaryCharge(cable, shunt.options.order) for cable in data.members]
    rows, columns = max.(unknowns(current), unknowns(charge))
    n, c, l = length(data), length(cables), length(metals)
    reductions = initialize_buffers(T, problem.system, formulation.options)
    m = length(reductions.kron.kept)
    base = merge(
        (; solenoid = solenoid_correction(data),
            current, charge,
            filler = (matrix = Matrix{Complex{T}}(undef, rows, columns),
                returned = Vector{Complex{T}}(undef, columns),
                pivots = Vector{BlasInt}(undef, columns)),
            Zin = Matrix{Complex{T}}(undef, n, n),
            Pin = Matrix{Complex{T}}(undef, n, n),
            Zg = Matrix{Complex{T}}(undef, l, l),
            Pg = Matrix{Complex{T}}(undef, c, c),
            Z = Matrix{Complex{T}}(undef, n, n),
            P = Matrix{Complex{T}}(undef, n, n),
            M = Matrix{Complex{T}}(undef, m, m),
            ∂M = Matrix{Complex{T}}(undef, m, m),
            Y = Matrix{Complex{T}}(undef, m, m),
            Mg = Matrix{Complex{T}}(undef, c, c)),
        reductions)
    arrays(list) = foldl(
        (buffers, formula) -> initialize_buffers(formula, list, buffers),
        formulation.formulas; init = (;))
    own = arrays(cables)
    return merge(base, own, (; metals = metals === cables ? own : arrays(metals)))
end

"""
$(TYPEDSIGNATURES)

Return the impedance ``Z'`` that a dielectric layer presents to a harmonic field at one radius
with a load at the other radius, and the part ``J`` of the current or of the charge that passes to the load:

```math
Z' = z \\frac{Z + z \\tanh\\theta}{z + Z \\tanh\\theta}, \\qquad
J = \\frac{z \\, \\mathrm{sech}\\, \\theta}{z + Z \\tanh\\theta}, \\qquad
\\theta = n \\ln\\frac{r_\\mathrm{ex}}{r_\\mathrm{in}}.
```

For the magnetic field, ``z = \\hat{z} / (2\\pi n)`` \\[Ω/m\\] is the medium's
impedance from Schelkunoff 1934, equation (127) [Schelkunoff1934](@cite).
For the electric field, ``z = s / (2\\pi n \\hat{y})`` \\[m/F\\] is its potential coefficient.
Here ``s`` is complex frequency \\[1/s\\], ``\\hat{z}`` the impedivity of the layer \\[Ω/m\\],
and ``\\hat{y}`` its admittivity \\[S/m\\].

# Arguments

- `n`: positive harmonic order \\[dimensionless\\].
- `shape`: cross-section of the layer, with its radii in \\[m\\].
- `z`: medium impedance \\[Ω/m\\] or potential coefficient \\[m/F\\] at order `n`.
- `Z`: load at the opposite radius, in the same units as `z`.

# Returns

- Impedance or potential coefficient at the layer's opposite radius, in the same
  units as `z`, and the part of the current or of the charge in the load \\[dimensionless\\].

# Notes

The layer may be traversed in either direction, inward or outward. At zero width it returns
the load, with outer-radius derivative ``n(z^2 - Z^2)/(zr)`` at the common radius ``r``
\\[m\\]. In the continuous limit of zero order, the magnetic result approaches
``Z + \\hat{z} \\ln(r_\\mathrm{ex}/r_\\mathrm{in})/(2\\pi)``.
"""
function (::Union{InsulationImpedance.Formula, Shunt.Formula})(
        n::Int, shape::Tubular{T}, z::Complex{T}, Z::Complex{T}) where {T <: Real}
    θ = n * log1p((shape.ro - shape.ri) / shape.ri)
    τ = tanh(θ)
    return z * (Z + z * τ) / (z + Z * τ), z * sech(θ) / (z + Z * τ)
end

# The constant of a medium at the order `n`, by which a layer transforms its load: `z` above.
function (::InsulationImpedance.Formula)(n::Int, ŷ::Complex, ẑ::Complex, s::Complex{T}) where {T}
    return ẑ / (2T(π) * n)
end
function (::Shunt.Formula)(n::Int, ŷ::Complex, ẑ::Complex, s::Complex{T}) where {T}
    return s / (2T(π) * n * ŷ)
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

Set the computation at one frequency and write the matrices inside the cables, `Zin` by
[`impedance!`](@ref) of the internal and insulation impedances and `Pin` by
[`potential!`](@ref) of the shunt. The materials are at the temperature of the problem.

The charges of a cable with metal around its members do not depend on the medium around the cable. If all the cables have such metal and
the admittivities are lossless, `Pin` is the same at every frequency, and is computed at the first one alone.

# Arguments

- `state`: computation of the coaxial formulation.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at the frequency.

# Returns

- `state`, at the frequency `f` and the `media`, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\]
  in its buffers.
"""
function stepfrequency!(state::Computation{<:CoaxialFormulation}, f::Real,
        media::NTuple{2, Medium})
    (; formulation, buffers, input) = state
    (; internal_impedance, insulation_impedance, shunt) = formulation
    known = !iszero(state.f) && all(hasconductor, input.data.members) &&
            formulation.insulation_admittance isa InsulationAdmittance.Formula{:lossless} &&
            formulation.semicon_admittance isa SemiconAdmittance.Formula{:lossless}
    state.f = f
    state.media = media
    impedance!(internal_impedance, insulation_impedance, buffers.Zin, state)
    known || potential!(shunt, buffers.Pin, state)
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
            Γ = Complex{T}(Γx(Γx(formulation), Complex{T}(im * (2T(π) * f)))), κ = ()))
    if options.trace
        copyto!(view(trace.Zin,:,:,k), Zin)
        copyto!(view(trace.Pin,:,:,k), Pin)
        copyto!(view(trace.Zg,:,:,k), Zg)
        copyto!(view(trace.Pg,:,:,k), Pg)
        # The conductor matrices before the reductions, which overwrite them in the buffers.
        (; cable, metal) = input
        for j in eachindex(cable), i in eachindex(cable)

            trace.Z[i, j, k] = Zin[i, j] + Zg[metal[i], metal[j]]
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
Z_{ij} = Z_{\\mathrm{in}, ij} + Z_{g, m_i m_j}, \\qquad
P_{ij} = P_{\\mathrm{in}, ij} + P_{g, c_i c_j},
```

where ``m_i`` is the outermost metal around conductor ``i`` and ``c_i`` its cable. Apply the
bundle and Kron reductions. The admittance is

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
    s = Complex{T}(im * (2T(π) * sample.f))
    (; cables, cable, metals, metal) = input
    evaluate!(formulation, buffers, cables, sample, s)
    metals === cables || evaluate!(formulation, buffers.metals, metals, sample, s)
    impedance!(formulation, Zg, buffers, input, sample, s)
    potential!(formulation, Pg, buffers, cables, sample, s)
    for j in eachindex(cable), i in eachindex(cable)

        buffers.Z[i, j] = Zin[i, j] + Zg[metal[i], metal[j]]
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

The numerical input has the [`CableData`](@ref) of the system in `data`. In `cables` and
`metals` it has the circles that the earth formulas take: each cable of the system for the
potential coefficients, and each outermost metal for the impedances. The outermost metal is the
cable itself where it has metal around its members, and each member where it has none. `cable`
and `metal` are the indices of the two for each conductor.

# Arguments

- `problem`: cable system, earth, temperature, and frequencies.
- `formulation`: coaxial formulas and formulation controls.
- `options`: backend controls.

# Returns

- A [`Computation`](@ref).

# Errors

- Throws the errors of [`validate(problem, formulation)`](@ref validate), the
  [`CableData`](@ref) constructor and [`validate(cables, formulation)`](@ref validate).
"""
function init(problem::LineParametersProblem, formulation::CoaxialFormulation,
        options::ComputationOptions{LCMBackend})
    validate(problem, formulation)
    T = typeof(problem.temperature)
    data = CableData(problem.system)
    data isa CableData{T} || (data = map(Base.Fix1(convert, T), data))
    field = magnetic(data)
    # The circles that the earth formulas take, each with the layer of the earth at its center,
    # 1 for the air.
    depths = cumsum([layer.thickness for layer in Base.tail(problem.earth.layers)])
    function circle(member)
        x, y = reim(centroid(member))
        return (; x, y, radius = r_ex(last(member.tubes).shape),
            earth_layer = y > 0 ? 1 : 1 + searchsortedfirst(depths, -y))
    end
    # The outermost metals of each cable: the cable, or its members where it has no metal around
    # them.
    outermost = [hasconductor(cable) ? [cable] : cable.members for cable in field.members]
    cables = map(circle, data.members)
    metals = all(hasconductor, field.members) ? cables :
             map(circle, reduce(vcat, outermost))
    owner(list) = [k for (k, member) in pairs(list) for _ in 1:length(member)]
    cable, metal = owner(field.members), owner(reduce(vcat, outermost))
    # The rows of the metals of each cable.
    ends = cumsum(length.(outermost))
    rows = [(stop - length(list) + 1):stop for (stop, list) in zip(ends, outermost)]
    input = (; data, magnetic = field, cables, cable, metals, metal, rows)
    validate(cables, formulation)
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
- `input`: numerical input of [`init`](@ref).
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
    n, c, l = length(input.data), length(input.cables), length(input.metals)
    m = length(buffers.kron.kept)
    nf = length(problem.frequencies)
    Z = Array{Complex{T}, 3}(undef, m, m, nf)
    Y = Array{Complex{T}, 3}(undef, m, m, nf)
    sizes = options.trace ? (n, n, n, n, l, c) : (0, 0, 0, 0, 0, 0)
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
