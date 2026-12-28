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

The image matrix ``A`` \\[Ω/m\\] contains the fields reflected by the members, the bore and the
medium around the cable at the orders 1 to the option `order` of the insulation-impedance
formula [Hoidalen2025](@cite). It is the value of the [`Proximity`](@ref) of the cable, computed
by [`evaluate!`](@ref). At order 0 it is zero.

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
        Zin, internal, insulation, input.magnetic, buffers.proximity.Z, state)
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
    # The surfaces of a conductor are at one potential.
    none = zero(eltype(Pin))
    conductor = Returns((inner = none, outer = none, transfer = none))
    return assemble!(
        fill!(Pin, none), conductor, shunt, input.data, buffers.proximity.P, state)
end

"""
$(TYPEDSIGNATURES)

Add to `M` the terms of the tubes of `cable` and of its members: the impedances \\[Ω/m\\], or
the potential coefficients \\[m/F\\]. The field in a tube is that of the current or the charge
of every conductor inside it, so the term of the tube is added to all their entries. The
members of the cable are the first rows of `M`, in their order, and its own conductors follow
from the inside out. For each cable of the system and each member with metal, the method then
adds the image matrix of its interior.

# Arguments

- `M`: destination matrix, one row and one column per conductor.
- `conductor`: formula of the surface terms of a conductor, the internal impedance, or zeros for
  the potential coefficients.
- `dielectric`: formula of a dielectric layer, the insulation impedance or the shunt.
- `cable`: the cable or the system.
- `proximity`: proximity effect inside the cable.
- `state`: computation at the frequency.

# Returns

- `M`, in the unit of the quantity.
"""
function assemble!(M::AbstractMatrix{Complex{T}}, conductor::F,
        dielectric::Union{InsulationImpedance.Formula, Shunt.Formula}, cable::CableData,
        proximity::Proximity, state) where {F, T}
    (; tubes, members) = cable
    s = Complex{T}(im * (2T(π) * state.f))
    i = size(M, 1)
    for (; r_in, r_ex, material) in Iterators.reverse(tubes)
        ŷ, ẑ = admittivity(state, material), s * (μ₀ * material.electric.μᵣ)
        if material isa CONDUCTOR
            (; inner, outer, transfer) = conductor(r_in, r_ex, ŷ, ẑ)
            @views M[1:i, 1:i] .+= outer
            i -= 1
            @views M[1:i, i + 1] .-= transfer
            @views M[i + 1, 1:i] .-= transfer
            @views M[1:i, 1:i] .+= inner - 2transfer
        else
            @views M[1:i, 1:i] .+= dielectric(r_in, r_ex, ŷ, ẑ, s)
        end
    end
    k = 0
    for (member, inside) in zip(members, proximity.members)
        rows = (k + 1):(k += length(member))
        own = view(M, rows, rows)
        assemble!(own, conductor, dielectric, member, inside, state)
        # The faces inside a member without metal are among those of the cable around it.
        isempty(tubes) || hasconductor(member) || continue
        # A cable of the system lies in the air or in the equivalent earth.
        ŷ, ẑ = if isempty(tubes)
            (; input, media) = state
            medium = media[min(input.cables[input.cable[k]].earth_layer, 2)]
            medium.ŷ, medium.ẑ
        else
            (; material) = first(tubes)
            admittivity(state, material), s * (μ₀ * material.electric.μᵣ)
        end
        own .+= evaluate!(assemble!(
            inside, conductor, dielectric, member, dielectric(1, ŷ, ẑ, s), state))
    end
    (isempty(tubes) || isempty(members)) && return M
    # The gap between each pair of members and the bore.
    (; r_ex, material) = first(tubes)
    ŷ, ẑ = admittivity(state, material), s * (μ₀ * material.electric.μᵣ)
    l = 0
    for (κ, source) in enumerate(members)
        columns = (l + 1):(l += length(source))
        k = 0
        for (β, member) in enumerate(members)
            rows = (k + 1):(k += length(member))
            @views M[rows, columns] .+= dielectric(proximity.d[β, κ], r_ex, ŷ, ẑ, s)
        end
    end
    return M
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
