"""
$(TYPEDSIGNATURES)

Write into `Zin` the series impedances inside the cables, conductor by conductor, by a
recursion over the loops of Ametani's analysis [Ametani1980](@cite). In each cable, the
current of a conductor returns through the conductor outside it, from the outermost conductor
inward. Conductor ``k`` has the loop impedance

```math
z_k = z_{\\mathrm{outer}, k} + z_{\\mathrm{inner}, k + 1} + z_{\\mathrm{insulation}, k},
```

where ``z_{\\mathrm{outer}, k}`` is the outer surface impedance of conductor ``k`` and
``z_{\\mathrm{insulation}, k}`` is the sum of the terms of the dielectric layers between it
and the next conductor outward. The inner surface impedance of the next conductor outward is
``z_{\\mathrm{inner}, k + 1}``, zero for the outermost conductor. With the conductors of the
cable numbered ``1, \\ldots, n`` from the inside out, the entries follow from the loop
impedances and the transfer impedances ``z_{\\mathrm{transfer}, k}``:

```math
Z_{\\mathrm{in}, ij} = \\sum_{k = \\max(i, j)}^{n}
    \\left(z_k - \\left([i < k] + [j < k]\\right) z_{\\mathrm{transfer}, k}\\right),
```

where ``[\\cdot]`` is 1 when its condition holds and 0 otherwise. The impedance terms are in
\\[Ω/m\\].

The current of a conductor whose strands follow helices has an axial field inside them. With
the matrix ``L`` of
[`solenoid_correction`](@ref LineCableModels.DataModel.solenoid_correction), the field adds

```math
\\Delta Z_{\\mathrm{in}, ij} = s \\mu_0 \\pi L_{ij}.
```

The term leaves out the eddy currents of that field in solid metal and the flux along wires of
magnetic metal.

In a cable with members, their loops are added, and each loop of its chain also includes the
currents of the members. Inside such a loop, the conductors begin at the first conductor of the
first member. Between the conductors ``i`` and ``j`` of the members ``m`` and ``m'``, each with
its members' conductors, the entries are increased by

```math
z_{ij} = z_\\mathrm{insulation}(d_{ij}, c) + \\sum_l z_{\\mathrm{insulation}, l}
    + z_{\\mathrm{inner}, \\beta} + A_{ij},
```

where ``c`` is the outer radius of the filler, the region around the members. The radius
``d_{ij}`` is the distance between the axes of the members, or the outer radius of the member
where ``m = m'``. The sum runs over the annuli outside the filler, out to the bore ``\\beta`` of a
conductor of the cable. The inner surface impedance of that conductor at order 0 is
``z_{\\mathrm{inner}, \\beta}``. In a cable without metal around its members, the sum runs out to
the outer surface of the cable, and ``z_{\\mathrm{inner}, \\beta}`` is zero. The members are those
of the data for the magnetic field, from
[`magnetic`](@ref LineCableModels.DataModel.magnetic).

The term ``A`` \\[Ω/m\\] is that of the redistributed currents, the [`Proximity`](@ref) effect of the cable, computed by
[`evaluate!`](@ref) at the harmonic orders above 0 [Hoidalen2025](@cite). At the order 0 it is zero.

# Arguments

- `internal`: formula of the surface impedances of each conductor.
- `insulation`: formula of the term of each dielectric layer.
- `Zin`: destination matrix of internal impedances \\[Ω/m\\].
- `state`: computation at the frequency.

# Returns

- `Zin`, its entries in \\[Ω/m\\].
"""
function impedance!(internal::InternalImpedance.Formula,
        insulation::InsulationImpedance.Formula, Zin::AbstractMatrix{Complex{T}},
        state) where {T}
    (; buffers, input) = state
    s = Complex{T}(im * (2T(π) * state.f))
    Zin .= (s * μ₀ * π) .* buffers.solenoid
    return assemble!(
        Zin, buffers.proximity, (internal, insulation), input.magnetic.members, state)
end

"""
$(TYPEDSIGNATURES)

Write into `Pin` the potential coefficients inside the cables, conductor by conductor, by
the formula `Formula{:series}`, whose equations are in the docstring of
[`Formula(Val(:series))`](@ref LineCableModels.Engine.Shunt.Formula(::Val{:series})).

# Arguments

- `shunt`: annular dielectric series-chain formula.
- `Pin`: destination matrix of potential coefficients \\[m/F\\].
- `state`: computation at the frequency.

# Returns

- `Pin`, its entries in \\[m/F\\].
"""
function potential!(shunt::Shunt.Formula{:series}, Pin::AbstractMatrix, state)
    (; buffers, input) = state
    return assemble!(
        fill!(Pin, zero(eltype(Pin))), buffers.charge, (shunt,), input.data.members, state)
end

"""
    assemble!(M, i, internal, insulation, region, tube, state)
    assemble!(M, i, shunt, region, tube, state)

Add to the matrix `M` the terms of one layer of a cable, a `region` with its equivalent `tube`. It has `i` conductors
inside its outer surface. The method returns the number of conductors inside its inner surface.

In the impedances, metal has the outer, inner and transfer impedances of the formula `internal`: the outer one for the
currents inside its outer surface, its own included, and the inner and the transfer ones for those in its bore. In the
potential coefficients, metal has no term, because it is at one potential. An insulator or a
semicon has one term in both, by the formula `insulation` or `shunt`, for every conductor inside it.
"""
@inline function assemble!(Z::AbstractMatrix, i::Int, internal::InternalImpedance.Formula,
        insulation::InsulationImpedance.Formula, region::Solid, tube, state)
    if tube.material isa CONDUCTOR
        (; inner, outer, transfer) = internal(region, tube, state)
        @views Z[1:i, 1:i] .+= outer
        i -= 1
        @views Z[1:i, i + 1] .-= transfer
        @views Z[i + 1, 1:i] .-= transfer
        @views Z[1:i, 1:i] .+= inner - 2transfer
    else
        @views Z[1:i, 1:i] .+= insulation(region, tube, state)
    end
    return i
end
@inline function assemble!(
        P::AbstractMatrix, i::Int, shunt::Shunt.Formula, region::Solid, tube, state)
    tube.material isa CONDUCTOR && return i - 1
    @views P[1:i, 1:i] .+= shunt(region, tube, state)
    return i
end

# Add the terms of the concentric `layers` of a cable, given by their numbers, to the matrix `M` of the conductors inside
# their outer surface.
function assemble!(M::AbstractMatrix, formulas::Tuple, cable::CableData,
        layers::AbstractUnitRange, state)
    (; regions, tubes) = cable
    i = size(M, 1)
    for l in reverse(layers)
        i = assemble!(M, i, formulas..., regions[l], tubes[l], state)
    end
    return M
end

"""
    formula(region, tube, state)
    formula(n, region, tube, state)

Return the value of a formula for one layer of a cable, at the harmonic order `n` or at 0. This is the adapter of
the cross-section of the layer: the formula is evaluated on the equivalent `tube` of the `region`, with the material of the
tube. A circle and an annulus are their own tubes.

A formula that is known for a sector has a method for the `region` of a sector,
`(::Formula{:schelkunoff1934})(region::Solid{T, SectorShaped{T}, Material{T, :conductor}}, tube, state) where {T}`. It
replaces the tube for the sectors alone. `medium(state, region.material)` returns the admittivity and the impedivity of the
material of the region.

The regions of a cable have different types. The methods here are inlined, because the compiler then selects the method
without an allocation. It does so for a signature with every parameter of the `Solid`, and for three methods of a formula.

# Arguments

- `region`: the layer, with its cross-section and its material.
- `tube`: its equivalent, `(shape, material, helices)`, from
  [`equivalent_tubular`](@ref LineCableModels.DataModel.equivalent_tubular).
- `state`: computation at the frequency.
"""
@inline function (internal::InternalImpedance.Formula)(::Solid, tube, state)
    ŷ, ẑ, _ = medium(state, tube.material)
    return internal(tube.shape, ŷ, ẑ)
end
@inline function (internal::InternalImpedance.Formula)(n::Int, ::Solid, tube, state)
    ŷ, ẑ, _ = medium(state, tube.material)
    return internal(n, tube.shape, ŷ, ẑ)
end
@inline function (dielectric::Union{InsulationImpedance.Formula, Shunt.Formula})(
        ::Solid, tube, state)
    return dielectric(tube.shape, medium(state, tube.material)...)
end

"""
$(TYPEDSIGNATURES)

Add to `M` the terms inside a cable: the impedances \\[Ω/m\\] for the formulas `(internal, insulation)`, or the
potential coefficients \\[m/F\\] for `(shunt,)`. The field in a layer is that of the current or the charge of every
conductor inside it, so its term is added to all their entries. The members of the cable are the first rows of `M`, in
their order, and its own conductors follow from the inside out.

In a cable with members, `evaluate!` then adds the terms of its filler and of the members, by the solution of the
`field`. It writes what they show at the bore into `R` and `S` of the `field`. The layers around the filler change both
by their reflection and transmission, from [`across`](@ref):

```math
R_n = R_{\\mathrm{out}, n} + T_n R_{\\mathrm{bore}, n} T'_n, \\qquad S_n = T'_n S_{\\mathrm{bore}, n}.
```

A cable without members shows the reflection of its layers alone.

# Arguments

- `M`: destination matrix, one row and one column per conductor of the cable.
- `field`: [`Proximity`](@ref) or [`BoundaryCharge`](@ref) of the cable.
- `formulas`: formulas of the quantity.
- `cable`: data of the cable.
- `around`: constant of the medium around the cable at the harmonic order 1, in the unit of `M`.
- `state`: computation at the frequency.

# Returns

- `M`, in the unit of the quantity.
"""
function assemble!(
        M::AbstractMatrix{Complex{T}}, field::Union{Proximity{T}, BoundaryCharge{T}},
        formulas::Tuple, cable::CableData{T}, around::Complex{T}, state) where {T <: Real}
    (; tubes, members) = cable
    (; R, S) = field
    assemble!(M, formulas, cable, eachindex(tubes), state)
    # The medium on the axis: the innermost dielectric, or free space inside a conductor.
    (; material) = first(tubes)
    s = Complex{T}(im * (2T(π) * state.f))
    hollow = material isa CONDUCTOR
    dielectric = last(formulas)
    z = hollow ? dielectric(1, s * ε₀, s * μ₀, s) :
        dielectric(1, medium(state, material)...)
    fill!(R, zero(z))
    fill!(S, zero(z))
    isempty(members) || evaluate!(M, field, formulas, cable, z, around, state)
    layers = (hollow ? 1 : 2):length(tubes)
    for n in 1:(size(R, 1) ÷ 2)
        reflected, passed = across(n, formulas, cable, layers, around, z, true, state)
        for l in (2n - 1, 2n)
            @views S[l, :] .*= passed * around / z
            @views R[l, :] .*= passed * around / z
            @views R[:, l] .*= passed
            R[l, l] += reflected
        end
    end
    return M
end

# The solution of the filler of a cable writes the currents or the charges.
function evaluate!(
        M::AbstractMatrix, field::Proximity, formulas::Tuple, cable::CableData, z::Complex,
        around::Complex, state)
    return evaluate!(
        M, field.solution, field.currents, field, formulas, cable, z, around, state)
end
function evaluate!(M::AbstractMatrix, field::BoundaryCharge,
        formulas::Tuple, cable::CableData, z::Complex,
        around::Complex, state)
    return evaluate!(
        M, field.solution, field.charges, field, formulas, cable, z, around, state)
end

# The terms inside each cable of a system. A cable lies in the air or in the equivalent earth.
function assemble!(M::AbstractMatrix{Complex{T}}, fields::Vector, formulas::Tuple,
        cables::Vector{CableData{T}}, state) where {T <: Real}
    s = Complex{T}(im * (2T(π) * state.f))
    k = 0
    for (place, cable, field) in zip(state.input.cables, cables, fields)
        (; ŷ, ẑ) = state.media[min(place.earth_layer, 2)]
        rows = (k + 1):(k += length(cable))
        assemble!(view(M, rows, rows), field, formulas, cable,
            last(formulas)(1, ŷ, ẑ, s), state)
    end
    return M
end

# The admittivity and the impedivity of a material and the complex frequency, at the frequency and
# the temperature of the computation.
function medium(state::Computation{<:CoaxialFormulation, T}, material::Material) where {T <:
                                                                                        Real}
    s = Complex{T}(im * (2T(π) * state.f))
    ŷ = admittivity(state.formulation, material, state.f, state.problem.temperature)::Complex{T}
    return ŷ, s * (μ₀ * material.electric.μᵣ), s
end

"""
$(TYPEDSIGNATURES)

Write into `Zg` the earth-return impedances of the cables, pair by pair, from the formula of
the slot `earth_impedance` for the media of each pair. The recipe alone writes the matrix.

# Arguments

- `formulation`: coaxial formulation with its earth-return formulas.
- `Zg`: destination matrix of cable impedances \\[Ω/m\\].
- `buffers`: preallocated computation arrays.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Zg`, its entries in \\[Ω/m\\].
"""
function impedance!(formulation::CoaxialFormulation, Zg::AbstractMatrix, buffers,
        cables, sample, s)
    return assemble!(Zg, formulation.earth_impedance, Val(:Z), buffers, cables, sample, s)
end

"""
$(TYPEDSIGNATURES)

Write into `Zg` the earth-return impedances of the outermost metals. The metals of one cable
have the impedance of the cable from its outer surface, because `Zin` contains the layers inside
the cable. The metals of different cables have the impedance between their own places, because the
magnetic field passes a cable without metal around its members.

# Arguments

- `formulation`: coaxial formulation with its earth-return formulas.
- `Zg`: destination matrix, one row and one column per metal \\[Ω/m\\].
- `buffers`: preallocated computation arrays, with those for the metals in `metals`.
- `input`: numerical input of [`init`](@ref).
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Zg`, its entries in \\[Ω/m\\].
"""
function impedance!(formulation::CoaxialFormulation, Zg::AbstractMatrix, buffers,
        input::NamedTuple, sample, s)
    (; cables, metals, rows) = input
    metals === cables && return impedance!(formulation, Zg, buffers, cables, sample, s)
    slot = formulation.earth_impedance
    for (l, sources) in pairs(rows), (k, targets) in pairs(rows)

        if k == l
            Zg[targets, sources] .= earth_return(
                slot, Val(:Z), k, k, buffers, cables, sample, s)
        else
            for j in sources, i in targets

                Zg[i, j] = earth_return(
                    slot, Val(:Z), i, j, buffers.metals, metals, sample, s)
            end
        end
    end
    return Zg
end

"""
$(TYPEDSIGNATURES)

Write into `Pg` the earth-return potential coefficients of the cables, pair by pair, from
the formula of the slot `earth_admittance` for the media of each pair. The recipe alone
writes the matrix.

# Arguments

- `formulation`: coaxial formulation with its earth-return formulas.
- `Pg`: destination matrix of cable potential coefficients \\[m/F\\].
- `buffers`: preallocated computation arrays.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Pg`, its entries in \\[m/F\\].
"""
function potential!(formulation::CoaxialFormulation, Pg::AbstractMatrix, buffers,
        cables, sample, s)
    return assemble!(Pg, formulation.earth_admittance, Val(:P), buffers, cables, sample, s)
end

"""
$(TYPEDSIGNATURES)

Write into `M` the earth-return terms of the cables for the quantity of the tag `quantity`,
pair by pair, with `i` the target conductor and `j` the source. The formula of `slot` for
the media of each pair is applied to it. A pair above the earth is computed by the air
formula and a pair in the earth by the earth formula. Any other pair is computed by the
mixed formula. The diagonal, `i == j`, is the conductor itself, to which the formula for the
medium of its cable is applied.

# Arguments

- `M`: destination matrix of the quantity per unit length.
- `slot`: the air, earth and mixed formulas of one earth slot of the formulation.
- `quantity`: tag of the quantity, `Val(:Z)` for impedances \\[Ω/m\\] or `Val(:P)` for
  potential coefficients \\[m/F\\].
- `buffers`: preallocated computation arrays.
- `cables`: numerical cables, each with its center `x`, `y` and its outer `radius` in
  \\[m\\], and its `earth_layer`.
- `sample`: the frequency `f` \\[Hz\\] and the `media` of the point of the evaluation, with
  its longitudinal wavenumber `Γ` \\[1/m\\] and its transverse wavenumbers `κ` \\[1/m\\].
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `M`, in the unit of the quantity.
"""
function assemble!(M::AbstractMatrix, slot, quantity::Val, buffers, cables,
        sample, s)
    for j in eachindex(cables), i in eachindex(cables)

        M[i, j] = earth_return(slot, quantity, i, j, buffers, cables, sample, s)
    end
    return M
end

# The earth-return term of the target `i` and the source `j`, by the formula of the slot for the
# media of the two.
function earth_return(slot, quantity::Val, i, j, buffers, cables, sample, s)
    (; air, earth, mixed) = slot
    above_i, above_j = cables[i].earth_layer == 1, cables[j].earth_layer == 1
    return if above_i && above_j
        air(quantity, i, j, buffers, cables, sample, s)
    elseif !above_i && !above_j
        earth(quantity, i, j, buffers, cables, sample, s)
    else
        mixed(quantity, i, j, buffers, cables, sample, s)
    end
end
