"""
$(TYPEDSIGNATURES)

Write into `Zin` the series impedances inside the cables, conductor by conductor, by the
loop recursion of Ametani. In each concentric stack, the current of a conductor returns
through the conductor outside it, from the outermost conductor inward. Conductor ``k`` has
the loop impedance

```math
z_k = z_{\\mathrm{outer}, k} + z_{\\mathrm{inner}, k + 1} + z_{\\mathrm{insulation}, k},
```

where ``z_{\\mathrm{outer}, k}`` is the outer surface impedance of conductor ``k`` and
``z_{\\mathrm{insulation}, k}`` is the term of its dielectric interval. The inner surface
impedance of the next conductor outward is ``z_{\\mathrm{inner}, k + 1}``, zero for the
outermost conductor. With the conductors of the stack numbered ``1, \\ldots, n`` from the
inside out, the entries follow from the loop impedances and the transfer impedances
``z_{\\mathrm{transfer}, k}``:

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

In a stack whose bore contains members, their loops are added, and each loop of its chain
also includes the currents of the members. Inside such a loop, the conductors begin at the
first conductor of the first member. Between the conductors of the members ``m`` and ``m'``,
each with its members' conductors, the entries are increased by

```math
z_{mm'} = z_\\mathrm{insulation}(d_{mm'}, c) + \\sum_l z_{\\mathrm{insulation}, l}
    + z_{\\mathrm{inner}, \\beta} + \\frac{\\hat{z}_f}{2 \\pi} A_{mm'},
```

where ``c`` is the outer radius of the filler, the region around the members, and ``\\hat{z}_f``
its impedivity \\[Ω/m\\]. The radius ``d_{mm'}`` is the distance between the axes of two
members, and ``d_{mm}`` is the outer radius of the interval of ``m``. The sum runs over the
annuli between the filler and the bore ``\\beta``, whose inner surface impedance at order 0 is
``z_{\\mathrm{inner}, \\beta}``.

The image matrix ``A`` contains the fields reflected by the members and the bore at the
orders 1 to the option `order` of the insulation-impedance formula [Hoidalen2025](@cite). It
is the value of the [`Proximity`](@ref) of the stack, computed by [`evaluate!`](@ref). At order
0 it is zero.

# Arguments

- `internal`: formula of the surface impedances of each conductor.
- `insulation`: formula of the term of each dielectric interval.
- `Zin`: destination matrix of internal impedances \\[Ω/m\\].
- `buffers`: computation arrays, with the admittivity and the impedivity of the cable regions and
  the [`Proximity`](@ref) of each stack.
- `data`: [`CableData`](@ref) of the system.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Zin`, its entries in \\[Ω/m\\].
"""
function impedance!(internal::InternalImpedance.Formula,
        insulation::InsulationImpedance.Formula, Zin::AbstractMatrix{Complex{T}}, buffers,
        data::CableData{T}, s::Complex{T}) where {T <: Real}
    (; conductor, dielectric) = buffers
    (; conductors, layers, stacks) = data
    fill!(Zin, zero(Complex{T}))
    for (a, stack) in enumerate(stacks)
        isempty(stack.conductors) && continue
        # The loops of the chain carry the currents of its members, whose conductors precede
        # the chain's from the first conductor of its first member.
        start = first(stack.enclosed)
        inside = zero(Complex{T})
        for i in reverse(stack.conductors)
            (; r_in, r_ex, r_ins_ex) = conductors[i]
            surfaces = internal(r_in, r_ex, conductor.ŷ[i], conductor.ẑ[i])
            term = insulation(r_ex, r_ins_ex, buffers.insulation.ẑ[i])
            loop = surfaces.outer + inside + term
            for row in start:(i - 1), column in start:(i - 1)

                Zin[row, column] += loop - 2 * surfaces.transfer
            end
            for row in start:(i - 1)
                Zin[i, row] += loop - surfaces.transfer
                Zin[row, i] += loop - surfaces.transfer
            end
            Zin[i, i] += loop + s * μ₀ * π * conductors[i].linkage
            # The axial field of a helix crosses every conductor inside it.
            for row in start:(i - 1)
                axial = s * μ₀ * π * conductors[i].turns * conductors[row].flux
                Zin[i, row] += axial
                Zin[row, i] += axial
            end
            inside = surfaces.inner
        end
        isempty(stack.members) && continue
        # The members' outermost loops and their returned fields, in the bore of the chain.
        f = first(stack.interior)
        c = layers[f].r_ex
        z_1 = dielectric.ẑ[f] / 2π
        shell = inside + sum(
            insulation(layers[l].r_in, layers[l].r_ex, dielectric.ẑ[l])
            for l in stack.interior[2:end]; init = zero(Complex{T}))
        (; d) = buffers.proximity.Z[a]
        A = evaluate!(
            buffers.proximity.Z[a], (internal, insulation), buffers, data, s)
        for (κ, n) in enumerate(stack.members), (β, m) in enumerate(stack.members)

            term = insulation(d[β, κ], c, dielectric.ẑ[f]) + shell + z_1 * A[β, κ]
            for column in stacks[n].enclosed, row in stacks[m].enclosed

                Zin[row, column] += term
            end
        end
    end
    return Zin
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
