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

# An earth layer, declared or equivalent, takes the admittivity of its resistivity and its
# relative permittivity.
function admittivity(layer::Union{EarthLayer, EquivalentEarthLayer}, s::Complex)
    return admittivity(layer.rho, layer.eps_r, s)
end

Γx(::Tuple{}, s::Complex) = zero(s)
Γx(Γ::Number, ::Complex) = Γ
function Γx(medium::EarthLayer, s::Complex)
    sqrt(s * (μ₀ * medium.mu_r) * admittivity(medium, s))
end

"""
$(TYPEDSIGNATURES)

Write the constants of the two media at one frequency into the record `earth` of the
buffers, and then those of each formula of the formulation at the frequency. The constants
of medium ``t`` of `media` are

```math
\\hat{y}_t = \\frac{1}{\\rho_t} + s \\varepsilon_0 \\varepsilon_{r,t}, \\qquad
\\hat{z}_t = s \\mu_0 \\mu_{r,t}, \\qquad
\\gamma_t^2 = \\hat{z}_t \\hat{y}_t,
```

where ``\\rho_t`` is the resistivity \\[Ω·m\\], and ``\\varepsilon_{r,t}`` and
``\\mu_{r,t}`` are the relative permittivity and permeability \\[dimensionless\\] of medium
``t``.

# Arguments

- `formulation`: coaxial or finite-element formulation.
- `buffers`: computation arrays with the record `earth`.
- `input`: numerical input of the formulation.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `buffers`, with `earth.ŷ` \\[S/m\\], `earth.ẑ` \\[Ω/m\\] and `earth.γ²` \\[1/m²\\] set.
"""
function evaluate!(formulation::Union{CoaxialFormulation, FEM}, buffers, input,
        media::Tuple, s::Complex)
    (; earth) = buffers
    # The air and the equivalent earth are of two types: the map compiles each medium's call.
    earth.ŷ .= map(medium -> admittivity(medium, s), media)
    earth.ẑ .= map(medium -> s * (μ₀ * medium.mu_r), media)
    earth.γ² .= earth.ẑ .* earth.ŷ
    # The map compiles each call over the tuple of formulas, where foreach's fold dispatches
    # at run time.
    map(formula -> evaluate!(formula, buffers, input, media, s), formulation.formulas)
    return buffers
end

# At a sample, the coaxial formulation writes the constants of each of its formulas at the
# point.
function evaluate!(formulation::CoaxialFormulation, buffers, input, sample::NamedTuple,
        s::Complex)
    map(formula -> evaluate!(formula, buffers, input, sample, s), formulation.formulas)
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

Allocate the coaxial computation arrays, and fill the equivalent earth at each frequency. Add
the arrays of each distinct formula of the formulation.

# Arguments

- `formulation`: formulas and reduction controls.
- `problem`: line-parameters problem.
- `input`: numerical cable geometry and reduction indices.

# Returns

- A named tuple with the records `conductor`, `insulation`, `dielectric` and `earth`. A record
  has the admittivity `ŷ` \\[S/m\\] and the impedivity `ẑ` \\[Ω/m\\] of its regions.
- The record `insulation` has the impedivity alone, of the dielectric interval of each conductor.
- The record `earth` also contains `γ²`, the square of the propagation constant of each medium
  \\[1/m²\\].
- The record `earth` also contains `equivalent`, the [`EquivalentEarthLayer`](@ref) of each
  frequency by the formulation's laws.
- The same tuple contains `Zin`, `Zg` \\[Ω/m\\], `Pin`, `Pg` \\[m/F\\], reduction arrays, an
  identity matrix, and formula-specific arrays.
- The same tuple contains `Z` \\[Ω/m\\] and `P` \\[m/F\\], the conductor matrices before the
  reductions.
- The same tuple contains `M` \\[Ω/m\\] and `∂M` \\[Ω\\], the modal matrix of the kept
  conductors and its derivative in ``\\Gamma_x``.
- The same tuple contains `Y`, where [`modal!`](@ref) writes the shunt admittance \\[S/m\\]
  of the kept conductors at a point, then its inverse.
- The same tuple contains `Mg` \\[Ω/m\\], the earth-return term of the modal equation of the
  cables (see [`modal!`](@ref)).
- The same tuple contains `interiors`, the record of each stack's interior.

A record of `interiors` is empty where a stack has no members. Otherwise, it holds the
arrays for the translations, sources, observations, reflections and returned fields. The
last axis of `reflections` holds the fields: 1 for the impedances, 2 for the potentials. It
also holds the factorization and its pivots, and the impedance and potential image matrices.
The key `d` holds the radius in \\[m\\] of each gap term of [`impedance!`](@ref). The
returned fields are given in closed form by the translations, sources and observations.

# Notes

These terms are read by the formulas, and every other term is derived within each formula:

| Term | Where it is read | When it is computed |
| --- | --- | --- |
| `s` | the argument | the loop |
| geometry and layer map | `input`, with `x`, `y`, `radius`, `earth_layer`, the tubes and the dielectric layers | once, in `CoaxialInput` |
| `ŷ_i = 1/ρ_i + s ε₀ ε_r,i`, the admittivity of conductor `i`, with its resistivity at the operating temperature by the resistivity law, and `ẑ_i = s μ₀ μ_r,i`, its impedivity | `buffers.conductor.ŷ[i]`, `buffers.conductor.ẑ[i]` | per frequency, by [`stepfrequency!`](@ref) |
| `ẑ_i = s μ₀ μ_r,i`, the impedivity of the dielectric interval of conductor `i`, with the helical correction of its permeability | `buffers.insulation.ẑ[i]` | per frequency, by [`stepfrequency!`](@ref) |
| `ŷ_l`, the admittivity of dielectric layer `l`, by its law, and `ẑ_l = s μ₀ μ_r,l` | `buffers.dielectric.ŷ[l]`, `buffers.dielectric.ẑ[l]` | per frequency, by [`stepfrequency!`](@ref) |
| media, as described by the law and reduced by the model | `sample.media[t]`, with `rho`, `eps_r`, `mu_r` | once, in `initialize_buffers` |
| `ŷ_t = 1/ρ_t + s ε₀ ε_r,t`, the admittivity of medium `t`, `ẑ_t = s μ₀ μ_r,t`, its impedivity, and `γ_t² = ẑ_t ŷ_t` | `buffers.earth.ŷ[t]`, `buffers.earth.ẑ[t]`, `buffers.earth.γ²[t]` | per frequency, by [`evaluate!`](@ref) of the formulation |
| `Γ_x`, the longitudinal wavenumber | `sample.Γ` | per sample. At the prescribed wave, from the option `Γ` of the earth formulas |
| `κ_t = sqrt(γ_t² − Γ_x²)`, the transverse wavenumber of medium `t`. At the prescribed wave it is the root with a positive real part. At a point of the loop of the modes it is the root that continues the mode's | `sample.κ[t]` | per sample |
"""
function initialize_buffers(
        formulation::CoaxialFormulation, problem::LineParametersProblem,
        input::CoaxialInput{T}) where {T <: Real}
    n = length(input.cable)
    l = length(input.dielectric_material)
    c = length(input.radius)
    # Each interior sizes its arrays for the larger of two orders. The impedances take the order
    # of the insulation-impedance formula, the potentials that of the shunt.
    N = max(formulation.insulation_impedance.options.order, formulation.shunt.options.order)
    # Each interior has its members and its bore as bodies. A stack where no conductor
    # holds members has none.
    bodies = [isempty(input.members[a]) ? 0 : length(input.members[a]) + 1
              for a in eachindex(input.stacks)]
    interiors = [(translations = zeros(T, 2N * B, 2N * B),
                     sources = zeros(T, 2N * B, max(B - 1, 0)),
                     observations = zeros(T, 2N * B, max(B - 1, 0)),
                     reflections = Array{Complex{T}, 4}(undef, 2, N, B, 2),
                     factor = Matrix{Complex{T}}(undef, 2N * B, 2N * B),
                     pivots = Vector{BlasInt}(undef, 2N * B),
                     returned = Matrix{Complex{T}}(undef, 2N * B, max(B - 1, 0)),
                     impedance = zeros(Complex{T}, max(B - 1, 0), max(B - 1, 0)),
                     potential = zeros(Complex{T}, max(B - 1, 0), max(B - 1, 0)),
                     d = zeros(T, max(B - 1, 0), max(B - 1, 0)))
                 for B in bodies]
    # The translations, sources and observations of the fields of the members and the bore,
    # in closed form. Each is a 2 × 2 block that acts on the cos and sin amplitudes of an order.
    # A binomial coefficient has the type of the nominal values of the radii.
    for (a, interior) in enumerate(interiors)
        isempty(input.members[a]) && continue
        (; translations, sources, observations, d) = interior
        P = bodies[a] - 1
        c_f = input.dielectric_r_ex[first(input.interior_ranges[a])]
        q = [complex(input.positions[m][1] - input.positions[a][1],
                 input.positions[m][2] - input.positions[a][2]) for m in input.members[a]]
        b = [input.r_ins_ex[last(input.stacks[m])] for m in input.members[a]]
        # The radius of each gap term: a member's outer radius, or the distance between two axes.
        for (κ, n) in enumerate(input.members[a]), (β, m) in enumerate(input.members[a])

            d[β, κ] = m == n ? b[β] :
                      hypot(input.positions[m][1] - input.positions[n][1],
                input.positions[m][2] - input.positions[n][2])
        end
        for β in 1:bodies[a], ν in 1:N

            column = ((β - 1) * N + (ν - 1)) * 2 + 1
            for κ in 1:bodies[a], μ in 1:N

                row = ((κ - 1) * N + (μ - 1)) * 2 + 1
                if β == κ
                    continue
                elseif β <= P && κ <= P
                    δ = q[β] - q[κ]
                    t = binomial(oftype(nominal(c_f), ν + μ - 1), μ) * (b[β] / -δ)^ν *
                        (b[κ] / δ)^μ
                    translations[row:(row + 1), column:(column + 1)] .= [real(t) -imag(t);
                                                                         -imag(t) -real(t)]
                elseif β <= P && μ >= ν
                    t = binomial(oftype(nominal(c_f), μ - 1), ν - 1) * (b[β] / c_f)^ν *
                        (q[β] / c_f)^(μ - ν)
                    translations[row:(row + 1), column:(column + 1)] .= [real(t) -imag(t);
                                                                         imag(t) real(t)]
                elseif β > P && μ <= ν
                    t = binomial(oftype(nominal(c_f), ν), μ) * (q[κ] / c_f)^(ν - μ) *
                        (b[κ] / c_f)^μ
                    translations[row:(row + 1), column:(column + 1)] .= [real(t) imag(t);
                                                                         -imag(t) real(t)]
                end
            end
            for j in 1:P
                j == β && continue
                ζ = β <= P ? conj((b[β] / (q[j] - q[β]))^ν) : (q[j] / c_f)^ν
                observations[column:(column + 1), j] .= (real(ζ), imag(ζ))
                sources[column:(column + 1), j] .= (real(ζ) / ν, imag(ζ) / ν)
            end
        end
    end
    base = merge(
        (conductor = (ŷ = Vector{Complex{T}}(undef, n), ẑ = Vector{Complex{T}}(undef, n)),
            insulation = (ẑ = Vector{Complex{T}}(undef, n),),
            dielectric = (
                ŷ = Vector{Complex{T}}(undef, l), ẑ = Vector{Complex{T}}(undef, l)),
            earth = (ŷ = Vector{Complex{T}}(undef, 2), ẑ = Vector{Complex{T}}(undef, 2),
                γ² = Vector{Complex{T}}(undef, 2),
                equivalent = formulation.equivalent_earth(problem, formulation.earth_properties)),
            Zin = Matrix{Complex{T}}(undef, n, n),
            Pin = Matrix{Complex{T}}(undef, n, n),
            Zg = Matrix{Complex{T}}(undef, c, c),
            Pg = Matrix{Complex{T}}(undef, c, c),
            Z = Matrix{Complex{T}}(undef, n, n),
            P = Matrix{Complex{T}}(undef, n, n),
            M = Matrix{Complex{T}}(undef, length(input.kept), length(input.kept)),
            ∂M = Matrix{Complex{T}}(undef, length(input.kept), length(input.kept)),
            Y = Matrix{Complex{T}}(undef, length(input.kept), length(input.kept)),
            Mg = Matrix{Complex{T}}(undef, c, c),
            interiors),
        initialize_buffers(eliminate!, T, input.kept, input.eliminated))
    return foldl(
        (buffers, formula) -> initialize_buffers(formula, input, buffers),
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

Fill the admittivity and the impedivity of every region at one frequency, the terms
available to every formula. The admittivity of a conductor or a dielectric layer is that of
[`admittivity`](@ref), by the laws of the formulation. Their impedivity is
``\\hat{z} = s \\mu_0 \\mu_r``, and the permeability of the dielectric interval of a
conductor includes the helical correction. The complex frequency is
``s = \\mathrm{j} 2 \\pi f`` \\[1/s\\]. The method of [`evaluate!`](@ref) on the media writes
the terms of the air and the equivalent earth, and those of each formula at the frequency.

Above order 0, solve the image matrices of each interior, for the impedances and for the
potentials, as defined in [`impedance!`](@ref). The image matrices of the impedances include
the orders 1 to the option `order` of the insulation-impedance formula. Those of the
potentials include the orders 1 to that of the shunt formula.

For the magnetic field, the impedance of each member is folded outward through the surface
impedances of each conductor and through each dielectric layer as a line. The impedance of
the bore is folded inward from the medium around the stack in the same way. A conductor
presents zero to the electric field. For that field, the outer dielectric layers of each
member are folded outward, and the interior layers of the bore inward. The image matrix of
each field is the result of one solve.

Then write the matrices inside the cables, `Zin` by [`impedance!`](@ref) of the internal and
insulation impedances and `Pin` by [`potential!`](@ref) of the shunt.

The materials are at the temperature of the problem.

# Arguments

- `state`: computation of the coaxial formulation, with the records `conductor`,
  `insulation`, `dielectric` and `earth` and the interiors in its buffers.
- `f`: frequency \\[Hz\\].
- `media`: the air and the equivalent earth at the frequency.

# Returns

- `state`, at the frequency `f` and the `media`. Its buffers have the admittivity \\[S/m\\]
  and the impedivity \\[Ω/m\\] of every record, the image matrices of the interiors, and
  `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled.
"""
function stepfrequency!(state::Computation{<:CoaxialFormulation, T}, f::Real,
        media::Tuple) where {T <: Real}
    (; formulation, buffers, input) = state
    (; conductor, insulation, dielectric) = buffers
    θ = state.problem.temperature
    state.f = f
    state.media = media
    s = Complex{T}(im * (2 * π * f))
    for i in eachindex(conductor.ŷ)
        conductor.ŷ[i] = admittivity(formulation, input.material[i], f, θ)
        conductor.ẑ[i] = s * (μ₀ * input.material[i].mu_r)
        insulation.ẑ[i] = s * (μ₀ * input.mu_r_ins[i])
    end
    for l in eachindex(dielectric.ŷ)
        dielectric.ŷ[l] = admittivity(formulation, input.dielectric_material[l], f, θ)
        dielectric.ẑ[l] = s * (μ₀ * input.dielectric_material[l].mu_r)
    end
    evaluate!(formulation, buffers, input, media, s)
    (; internal_impedance, insulation_impedance, shunt) = formulation
    # The impedances take the order of the insulation-impedance formula, equal to that of the
    # internal-impedance formula. The potentials take the order of the shunt.
    orders = (insulation_impedance.options.order, shunt.options.order)
    for (a, interior) in enumerate(buffers.interiors)
        (; translations, sources, observations,
            reflections, factor, pivots, returned) = interior
        # The arrays of the interior have room for the orders 1 to N of each body, with N the
        # larger of the two.
        N = size(reflections, 2)
        (N == 0 || isempty(input.members[a])) && continue
        bodies = length(input.members[a]) + 1
        # The filler of the interior, the region around its members.
        ẑ_f = dielectric.ẑ[first(input.interior_ranges[a])]
        ŷ_f = dielectric.ŷ[first(input.interior_ranges[a])]
        # Beyond the stack lies the filler of the interior around it, or free space.
        around = input.exterior_ranges[a]
        # The magnetic field reflects each member outward and the bore inward.
        for n in 1:first(orders)
            z_n = ẑ_f / (2π * n)
            for (β, m) in enumerate(input.members[a])
                inner = input.interior_ranges[m]
                Z = (isempty(inner) ? s * μ₀ : dielectric.ẑ[first(inner)]) / (2π * n)
                for l in inner[2:end]
                    Z = insulation_impedance(
                        n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                        dielectric.ẑ[l] / (2π * n), Z)
                end
                for i in input.stacks[m]
                    surfaces = internal_impedance(n, input.r_in[i], input.r_ex[i],
                        conductor.ŷ[i], conductor.ẑ[i])
                    Z = surfaces.outer - surfaces.transfer^2 / (surfaces.inner + Z)
                    for l in input.dielectric_ranges[i]
                        Z = insulation_impedance(
                            n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                            dielectric.ẑ[l] / (2π * n), Z)
                    end
                end
                reflections[1, n, β, 1] = reflections[2, n, β, 1] = (Z - z_n) / (Z + z_n)
            end
            Z = (isempty(around) ? s * μ₀ : dielectric.ẑ[first(around)]) / (2π * n)
            for i in reverse(input.stacks[a])
                for l in reverse(input.dielectric_ranges[i])
                    Z = insulation_impedance(
                        n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                        dielectric.ẑ[l] / (2π * n), Z)
                end
                surfaces = internal_impedance(n, input.r_in[i], input.r_ex[i],
                    conductor.ŷ[i], conductor.ẑ[i])
                Z = surfaces.inner - surfaces.transfer^2 / (surfaces.outer + Z)
            end
            for l in reverse(input.interior_ranges[a][2:end])
                Z = insulation_impedance(
                    n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                    dielectric.ẑ[l] / (2π * n), Z)
            end
            reflections[1, n, bodies, 1] = reflections[2, n, bodies, 1] = (Z - z_n) /
                                                                          (Z + z_n)
        end
        # The electric load is zero at a conductor. The fold applies its dielectric layers.
        for n in 1:last(orders)
            p_n = s / (2π * n * ŷ_f)
            for (β, m) in enumerate(input.members[a])
                P = zero(s)
                for l in input.dielectric_ranges[last(input.stacks[m])]
                    P = shunt(n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                        s / (2π * n * dielectric.ŷ[l]), P)
                end
                reflections[1, n, β, 2] = reflections[2, n, β, 2] = (P - p_n) / (P + p_n)
            end
            P = zero(s)
            for l in reverse(input.interior_ranges[a][2:end])
                P = shunt(n, input.dielectric_r_in[l], input.dielectric_r_ex[l],
                    s / (2π * n * dielectric.ŷ[l]), P)
            end
            reflections[1, n, bodies, 2] = reflections[2, n, bodies, 2] = (P - p_n) /
                                                                          (P + p_n)
        end
        # Each field solves at its own order, on the amplitudes of the orders 1 to it of each
        # body. Row (κ - 1) 2order + k of its problem is row (κ - 1) 2N + k of the arrays. At
        # order 0 its image matrix is zero.
        for (reflection, image, order) in zip(eachslice(reflections; dims = 4),
            (interior.impedance, interior.potential), orders)
            order == 0 && continue
            U = 2order * bodies
            # The returned fields solve (I − R K) x = R t, one column per source member.
            for β in 1:bodies, l in 1:(2order), κ in 1:bodies, k in 1:(2order)
                row, column = (κ - 1) * 2order + k, (β - 1) * 2order + l
                factor[row, column] = (row == column) -
                                      reflection[(κ - 1) * 2N + k] *
                                      translations[(κ - 1) * 2N + k, (β - 1) * 2N + l]
            end
            for j in axes(returned, 2), κ in 1:bodies, k in 1:(2order)
                returned[(κ - 1) * 2order + k, j] = reflection[(κ - 1) * 2N + k] *
                                                    sources[(κ - 1) * 2N + k, j]
            end
            ldiv!(factorize!(view(factor, 1:U, 1:U), pivots), view(returned, 1:U, :))
            for j in axes(image, 2), i in axes(image, 1)

                image[i, j] = sum(
                    observations[(κ - 1) * 2N + k, i] * returned[(κ - 1) * 2order + k, j]
                for κ in 1:bodies for k in 1:(2order))
            end
        end
    end
    # The matrices inside the cables at the frequency.
    impedance!(internal_impedance, insulation_impedance, buffers.Zin, buffers, input)
    potential!(shunt, buffers.Pin, buffers, input, s)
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
    (; earth, Zin, Pin, Zg, Pg) = buffers
    k = state.k += 1
    f = problem.frequencies[k]
    state(view(Z,:,:,k), view(Y,:,:,k),
        (; f, media = (first(problem.earth.layers), earth.equivalent[k]),
            Γ = Complex{T}(Γx(Γx(formulation), Complex{T}(im * (2 * π * f)))), κ = ()))
    if options.trace
        copyto!(view(trace.Zin,:,:,k), Zin)
        copyto!(view(trace.Pin,:,:,k), Pin)
        copyto!(view(trace.Zg,:,:,k), Zg)
        copyto!(view(trace.Pg,:,:,k), Pg)
        # The conductor matrices before the reductions, which overwrite them in the buffers.
        for j in eachindex(input.cable), i in eachindex(input.cable)

            trace.Z[i, j, k] = Zin[i, j] + Zg[input.cable[i], input.cable[j]]
            trace.P[i, j, k] = Pin[i, j] + Pg[input.cable[i], input.cable[j]]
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
    (; earth, Zin, Pin, Zg, Pg, M_r, M_ee, M_ke, M_ek, identity, pivots) = buffers
    κ = sample.κ === () ?
        (sqrt(earth.γ²[1] - sample.Γ^2), sqrt(earth.γ²[2] - sample.Γ^2)) : sample.κ
    sample = merge(sample, (; κ))
    s = Complex{T}(im * (2 * π * sample.f))
    evaluate!(formulation, buffers, input, sample, s)
    impedance!(formulation, Zg, buffers, input, sample, s)
    potential!(formulation, Pg, buffers, input, sample, s)
    for j in eachindex(input.cable), i in eachindex(input.cable)

        buffers.Z[i, j] = Zin[i, j] + Zg[input.cable[i], input.cable[j]]
        buffers.P[i, j] = Pin[i, j] + Pg[input.cable[i], input.cable[j]]
    end
    bundle!(buffers.Z, input.bundles)
    bundle!(buffers.P, input.bundles)
    eliminate!(Z, buffers.Z, input.kept, input.eliminated, M_ee, M_ke, M_ek, pivots)
    eliminate!(M_r, buffers.P, input.kept, input.eliminated, M_ee, M_ke, M_ek, pivots)
    ldiv!(Y, factorize!(M_r, pivots), identity)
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
  the [`CoaxialInput`](@ref) constructor, [`validate(input, formulation)`](@ref validate) and
  [`validate(input, formulation, problem)`](@ref validate).
"""
function init(problem::LineParametersProblem, formulation::CoaxialFormulation,
        options::ComputationOptions{LCMBackend})
    validate(options, formulation)
    validate(problem, formulation)
    input = CoaxialInput(problem, formulation.options)
    validate(input, formulation)
    validate(input, formulation, problem)
    validate(merge(domain(problem, formulation.options), domain(input, problem)), formulation)
    buffers = initialize_buffers(formulation, problem, input)
    validate(buffers.earth.equivalent, formulation.equivalent_earth, problem.frequencies)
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
- `input`: numerical cable geometry and reduction indices.
- `formulation`: coaxial formulas and formulation controls, without modes.
- `buffers`: preallocated material, matrix, and formula arrays.
- `options`: backend controls. With the option `trace` set to `true`, the intermediate
  matrices are retained.

# Returns

- A [`Computation`](@ref) with `k = 0`.
"""
function Computation(problem::LineParametersProblem{T}, input::CoaxialInput,
        formulation::CoaxialFormulation{Tuple{}}, buffers,
        options::ComputationOptions{LCMBackend}) where {T <: Real}
    n = length(input.cable)
    c = length(input.radius)
    m = length(input.kept)
    nf = length(problem.frequencies)
    Z = Array{Complex{T}, 3}(undef, m, m, nf)
    Y = Array{Complex{T}, 3}(undef, m, m, nf)
    sizes = options.trace ? (n, n, n, n, c, c) : (0, 0, 0, 0, 0, 0)
    trace = NamedTuple{(:Z, :P, :Zin, :Pin, :Zg, :Pg)}(map(
        order -> Array{Complex{T}, 3}(undef, order, order, options.trace ? nf : 0), sizes))
    return Computation(
        formulation, problem, options, input, buffers, Z, Y, trace, (), (), (), 0,
        zero(T), (first(problem.earth.layers), buffers.earth.equivalent[1]))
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
    (; problem, input, formulation, Z, Y, trace) = state
    while state.k < length(problem.frequencies)
        step!(state)
    end
    return LineParameters{T}(Z, Y, problem.frequencies, input.terminals,
        convert(T, problem.system.line_length), formulation, trace)
end
