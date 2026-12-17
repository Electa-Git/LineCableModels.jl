"""
$(TYPEDSIGNATURES)

Write into `Zin` the series impedances inside the cables, conductor by conductor, by the
loop recursion of Ametani. In each cable, the current of a conductor returns
through the conductor outside it, from the outermost conductor inward. Conductor ``k`` has
the loop impedance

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

The axial field of a conductor whose strands follow helices crosses the conductors inside it.
With its turns ``N_i``, its flux ``\\Phi_i`` and its linkage ``\\Lambda_i`` from
[`solenoid_correction`](@ref LineCableModels.DataModel.solenoid_correction), it adds

```math
\\Delta Z_{\\mathrm{in}, ii} = s \\mu_0 \\pi \\Lambda_i, \\qquad
\\Delta Z_{\\mathrm{in}, ij} = \\Delta Z_{\\mathrm{in}, ji} = s \\mu_0 \\pi N_i \\Phi_j
```

for each conductor ``j`` inside ``i``. The term leaves out the eddy currents of that field in
solid metal and the flux along wires of magnetic metal.

In a cable whose bore contains members, their loops are added, and each loop of its chain
also includes the currents of the members. Inside such a loop, the conductors begin at the
first conductor of the first member. Between the conductors of the members ``m`` and ``m'``,
each with its members' conductors, the entries are increased by

```math
z_{mm'} = z_\\mathrm{insulation}(d_{mm'}, c) + \\sum_l z_{\\mathrm{insulation}, l}
    + z_{\\mathrm{inner}, \\beta} + \\frac{\\hat{z}_f}{2 \\pi} A_{mm'},
```

where ``c`` is the outer radius of the filler, the region around the members, and ``\\hat{z}_f``
its impedivity \\[Ω/m\\]. The radius ``d_{mm'}`` is the distance between the axes of two
members, and ``d_{mm}`` is the outer radius of ``m``. The sum runs over the
annuli between the filler and the bore ``\\beta``, whose inner surface impedance at order 0 is
``z_{\\mathrm{inner}, \\beta}``.

The image matrix ``A`` contains the fields reflected by the members and the bore at the
orders 1 to the option `order` of the insulation-impedance formula [Hoidalen2025](@cite). It
is the value of the [`Proximity`](@ref) of the cable, computed by [`evaluate!`](@ref). At order
0 it is zero.

# Arguments

- `internal`: formula of the surface impedances of each conductor.
- `insulation`: formula of the term of each dielectric layer.
- `Zin`: destination matrix of internal impedances \\[Ω/m\\].
- `state`: computation at the frequency.

# Returns

- `Zin`, its entries in \\[Ω/m\\].
"""
function impedance!(internal::InternalImpedance.Formula,
        insulation::InsulationImpedance.Formula, Zin::AbstractMatrix, state)
    (; buffers, input) = state
    s = eltype(Zin)(im * (2 * π * state.f))
    Zin .= (s * μ₀ * π) .* buffers.solenoid
    return assemble!(
        Zin, internal, insulation, input.data, buffers.proximity.Z, s * μ₀, state)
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
    return assemble!(fill!(Pin, none), conductor, shunt, input.data, buffers.proximity.P,
        eltype(Pin)(im * (2 * π * state.f)) * μ₀, state)
end

"""
$(TYPEDSIGNATURES)

Add to `M` the terms of the tubes of `cable` and of its members: the impedances \\[Ω/m\\], or
the potential coefficients \\[m/F\\]. The field in a tube is that of the current or the charge
of every conductor inside it, so the term of the tube is added to all their entries. The
members of the cable are the first rows of `M`, in their order, and its own conductors follow
from the inside out.

# Arguments

- `M`: destination matrix, one row and one column per conductor.
- `conductor`: formula of the surface terms of a conductor, the internal impedance, or zeros for
  the potential coefficients.
- `dielectric`: formula of a dielectric layer, the insulation impedance or the shunt.
- `cable`: the cable or the system.
- `proximity`: proximity effect in the filler of the cable.
- `around`: impedivity of the medium around the cable \\[Ω/m\\].
- `state`: computation at the frequency.

# Returns

- `M`, in the unit of the quantity.
"""
function assemble!(M::AbstractMatrix, conductor::F,
        dielectric::Union{InsulationImpedance.Formula, Shunt.Formula}, cable::CableData,
        proximity::Proximity, around::Complex, state) where {F}
    (; tubes, members) = cable
    s = typeof(around)(im * (2 * π * state.f))
    i = size(M, 1)
    for (; r_in, r_ex, material) in Iterators.reverse(tubes)
        ŷ, ẑ = admittivity(state, material), s * (μ₀ * material.mu_r)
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
    ẑ_f = isempty(tubes) ? around : s * (μ₀ * first(tubes).material.mu_r)
    k = 0
    for (member, inside) in zip(members, proximity.members)
        own = (k + 1):(k += length(member))
        assemble!(view(M, own, own), conductor, dielectric, member, inside, ẑ_f, state)
    end
    (isempty(tubes) || isempty(members)) && return M
    # The gap between each pair of members and the bore, and the fields that the bodies reflect.
    A = evaluate!(proximity, conductor, dielectric, cable, around, state)
    ŷ_f = admittivity(state, first(tubes).material)
    z = dielectric(1, ŷ_f, ẑ_f, s)
    l = 0
    for (κ, source) in enumerate(members)
        columns = (l + 1):(l += length(source))
        k = 0
        for (β, member) in enumerate(members)
            rows = (k + 1):(k += length(member))
            @views M[rows, columns] .+= z * A[β, κ] +
                                        dielectric(
                proximity.d[β, κ], first(tubes).r_ex, ŷ_f, ẑ_f, s)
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
    (; air, earth, mixed) = slot
    for j in eachindex(cables), i in eachindex(cables)

        above_i, above_j = cables[i].earth_layer == 1, cables[j].earth_layer == 1
        M[i, j] = if above_i && above_j
            air(quantity, i, j, buffers, cables, sample, s)
        elseif !above_i && !above_j
            earth(quantity, i, j, buffers, cables, sample, s)
        else
            mixed(quantity, i, j, buffers, cables, sample, s)
        end
    end
    return M
end
