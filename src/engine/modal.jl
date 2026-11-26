# The modal matrix at a point of the modal solve. A formula that computes its term directly
# writes that method beside its fill, as `:martins2026` does.

# A formula's term of the modal equation from its two entries, `Z − (Γx²/s) P`.
function modal!(f::EarthReturn.Formula, M, buffers, input::CoaxialInput, media, s)
    to_buffer!(f, buffers, input, media, s)
    for j in eachindex(input.radius), i in eachindex(input.radius)

        M[i, j] = f(Val(:Z), i, j, buffers, input, media, s) -
                  buffers.Γx[]^2 / s * f(Val(:P), i, j, buffers, input, media, s)
    end
    return M
end

"""
$(TYPEDSIGNATURES)

Write the modal matrix of the line at the point in the buffers into `M`:

```math
M = Z - \\Gamma_x^2 Y^{-1}.
```

The matrix of a line can be that of its conductors, untransposed, under one earth formula in
every earth place. It is then the cable-internal term plus the formula's earth-return term by
[`modal!`](@ref):

```math
M_{ij} = Z_{\\mathrm{in},ij} - \\frac{\\Gamma_x^2}{s} P_{\\mathrm{in},ij} + M_{g,c_i c_j},
```

where ``M_g`` is the earth-return term of the cables and ``c_i`` the cable of conductor
``i``. No voltage of the earth enters. Any other line takes `Z` and `Y` of
[`solve!`](@ref) at the point.

# Arguments

- `formulation`: formulas and formulation controls.
- `M`: destination of the order of the kept conductors \\[Ω/m\\].
- `buffers`: computation arrays of the frequency, with `Zin` \\[Ω/m\\] and `Pin` \\[m/F\\] filled
  and the point set.
- `input`: numerical cable geometry and reduction indices.
- `media`: the air and the equivalent earth at the frequency.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `M`, with computed entries \\[Ω/m\\].
"""
function modal!(formulation::CoaxialFormulation, M::AbstractMatrix, buffers,
        input::CoaxialInput, media, s)
    (; Zin, Pin, Zg) = buffers
    w = buffers.Γx[]^2
    places = (Tuple(formulation.earth_impedance)..., Tuple(formulation.earth_admittance)...)
    if isempty(input.bundles) && isempty(input.eliminated) &&
       !formulation.options.transposition && allequal(places)
        modal!(first(places), Zg, buffers, input, media, s)
        for j in eachindex(input.cable), i in eachindex(input.cable)

            M[i, j] = Zin[i, j] - w / s * Pin[i, j] + Zg[input.cable[i], input.cable[j]]
        end
    else
        Y = similar(M)
        solve!(M, Y, formulation, buffers, input, media, s)
        M .-= w .* inv(Y)
    end
    return M
end
