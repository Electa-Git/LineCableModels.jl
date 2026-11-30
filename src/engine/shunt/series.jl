defaults(::Type{Formula{:series}}) = (order = 0,)

# The highest order is a nonnegative integer.
function validate(options::FormulationOptions{<:Formula{:series}})
    options.order >= 0 || throw(DomainError(options.order,
        "the option order must be a nonnegative integer: the highest harmonic order of the field around a member that the recipes keep"))
    return options
end

function (::Formula{:series})(
        r_in::T, r_ex::T, ŷ::Complex{T}, s::Complex{T}) where {T <: Real}
    return iszero(r_in) ? zero(s) : s * log(r_ex / r_in) / (2π * ŷ)
end

"""
$(TYPEDSIGNATURES)

Write into `Pin` the potential coefficients inside the cables, conductor by conductor, by
the formula `Formula{:series}`, whose equations are in the section "Formulas" of
[`Shunt`](@ref).

# Arguments

- `shunt`: annular dielectric series-chain formula.
- `Pin`: destination matrix of potential coefficients \\[m/F\\].
- `buffers`: computation arrays, with the admittivity of each dielectric layer and the image
  matrix of each interior.
- `input`: numerical input of the cables.
- `s`: complex frequency, `j 2π f`, in \\[1/s\\].

# Returns

- `Pin`, its entries in \\[m/F\\].
"""
function potential!(shunt::Formula{:series}, Pin::AbstractMatrix{Complex{T}}, buffers,
        input::CoaxialInput{T}, s::Complex{T}) where {T <: Real}
    (; ŷ) = buffers.dielectric
    fill!(Pin, zero(Complex{T}))
    for (a, conductors) in enumerate(input.stacks)
        # The members' conductors precede the chain's from the first conductor of its first
        # member, and each charge inside a layer adds the layer's coefficient.
        start = first(input.enclosed[a])
        count = length(conductors)
        running = zero(s)
        for position in count:-1:1
            i = conductors[position]
            own = zero(s)
            for l in input.dielectric_ranges[i]
                own += shunt(input.dielectric_r_in[l], input.dielectric_r_ex[l], ŷ[l], s)
            end
            running = position == count ? own : own + running
            for row in start:i
                Pin[row, i] += running
            end
            for column in start:(i - 1)
                Pin[i, column] += running
            end
        end
        isempty(input.members[a]) && continue
        # The gap between the members and the bore, and the returned fields, in the bore.
        f = first(input.interior_ranges[a])
        c = input.dielectric_r_ex[f]
        p_1 = s / (2π * ŷ[f])
        shell = running + sum(
            shunt(input.dielectric_r_in[l], input.dielectric_r_ex[l], ŷ[l], s)
            for l in input.interior_ranges[a][2:end]; init = zero(s))
        (; potential, d) = buffers.interiors[a]
        for (κ, n) in enumerate(input.members[a]), (β, m) in enumerate(input.members[a])

            term = shunt(d[β, κ], c, ŷ[f], s) + shell + p_1 * potential[β, κ]
            for column in input.enclosed[n], row in input.enclosed[m]

                Pin[row, column] += term
            end
        end
    end
    return Pin
end
