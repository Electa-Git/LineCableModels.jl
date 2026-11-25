"""
$(TYPEDSIGNATURES)

Return the declared options of the earth-return formula `Formula{:martins2026}`.

# Arguments

- `Formula{:martins2026}`: earth-return formula type.

# Returns

- `integral`: the default integration selection, `integrate => :quad`.
"""
function defaults(::Type{Formula{:martins2026}})
    return (integral = integrate => :quad,)
end

"""
$(TYPEDSIGNATURES)

Check that each outer cable circumference lies strictly within one medium. The
circumference-current formula requires an outer radius smaller than the distance from the
cable center to the interface.

# Arguments

- `problem`: cable geometry and earth model.
- `formula`: earth-return formula `Formula{:martins2026}` that consumes the problem.

# Returns

- `problem`, unchanged.

# Errors

- Throws `DomainError` for a cable whose outer circumference touches or crosses the
  interface.
"""
function validate(problem::LineParametersProblem, formula::Formula{:martins2026})
    system = problem.system
    for (k, design) in enumerate(system.designs)
        y, R = system.placements[k].y, support(design.outer)
        R < abs(y) || throw(DomainError((y, R),
            "the formula :martins2026 needs the cable $k of $(system.id) in one medium: its " *
            "outer radius $R m reaches the interface $(abs(y)) m from its center"))
    end
    return problem
end

# The formula gives both earth-return quantities.
validate(formula::Formula{:martins2026}, ::typeof(impedance!)) = formula
validate(formula::Formula{:martins2026}, ::typeof(potential!)) = formula
validate(formula::Formula{:martins2026}, ::Int, ::Int) = formula

"""
$(TYPEDSIGNATURES)

Allocate cable matrices and state vectors under `martins2026`, then add the integral arrays for
the selected quadrature method.

# Arguments

- `formula`: earth-return formula `Formula{:martins2026}` with integration controls.
- `input`: numerical cable geometry.
- `buffers`: computation arrays already allocated.

# Returns

- `buffers` extended with the `martins2026` and `integral` blocks. [`to_buffer!`](@ref) fills the
  `martins2026` arrays.
"""
function initialize_buffers(formula::Formula{:martins2026}, input::CoaxialInput{T},
        buffers) where {T}
    c = length(input.radius)
    block = (K̃ = Matrix{Complex{T}}(undef, c, c),
        P̃ = Matrix{Complex{T}}(undef, c, c),
        T = Matrix{Complex{T}}(undef, c, c),
        Zg = Matrix{Complex{T}}(undef, c, c),
        Pg = Matrix{Complex{T}}(undef, c, c),
        factor = Matrix{Complex{T}}(undef, c, c),
        rhs = Matrix{Complex{T}}(undef, c, c),
        pivots = Vector{BlasInt}(undef, c),
        ξ = Vector{Complex{T}}(undef, c),
        W = Vector{Complex{T}}(undef, c),
        F = Vector{Complex{T}}(undef, c),
        i0minus = Vector{Complex{T}}(undef, c),
        scaling = Vector{T}(undef, c))
    return initialize_buffers(SommerfeldIntegral, formula.options.integral.method, T,
        merge(buffers, (martins2026 = block,)))
end

"""
$(TYPEDSIGNATURES)

Compute the earth-return impedances and potential coefficients of the cables at one
frequency by the formula `Formula{:martins2026}`, whose equations are in the
section "Formulas" of [`EarthReturn`](@ref). The longitudinal wavenumber is
`buffers.Γx[]`. The results and the shared state of the two quantities stay in
`buffers.martins2026`, which the pair variants read.

# Arguments

- `f`: earth-return formula `Formula{:martins2026}` with integration controls.
- `buffers`: computation arrays with `Γx`, `integral`, and `martins2026`.
- `input`: cable centers and outer radii.
- `media`: air and earth records with resistivity `rho` in \\[Ω·m\\] and relative `eps_r`,
  `mu_r` \\[dimensionless\\].
- `s`: complex frequency, `j 2π f`, \\[1/s\\].

# Returns

- `buffers`, with `martins2026.Zg` \\[Ω/m\\], `martins2026.Pg` \\[m/F\\], and their shared state
  filled.

# Errors

- Throws `DomainError` for a nonfinite integral, or a spectral path whose geometric weight
  grows.
"""
function to_buffer!(f::Formula{:martins2026}, buffers, input::CoaxialInput, media, s)
    block = from_buffer(f, buffers)
    section = f.options.integral
    Γ = buffers.Γx[]
    # The medium state of the air and of the earth.
    ŷ = (buffers.earth.ŷ[1], buffers.earth.ŷ[2])
    ẑ = (buffers.earth.ẑ[1], buffers.earth.ẑ[2])
    κ = (buffers.earth.κ[1], buffers.earth.κ[2])
    # The forms of the two roots and of the magnetic and electric denominators in the roots.
    a₁, a₂ = (1, 0), (0, 1)
    Δẑ, Δŷ = (ẑ[2], ẑ[1]), (ŷ[2], ŷ[1])
    # The state of each cable.
    for i in eachindex(input.radius)
        t = min(input.earth_layer[i], 2)
        ξ = κ[t] * input.radius[i]
        block.ξ[i] = ξ
        block.scaling[i] = abs(real(ξ))
        block.W[i] = besselix(0, ξ)
        block.F[i] = 2 * (one(s) * π) * ŷ[t] * input.radius[i]^2 *
                     (if abs(nominal(ξ)) < 1e-3
                         begin
                             x2 = ξ * ξ
                             one(ξ) / 2 - x2 / 16 + x2 * x2 / 96 - 11x2^3 / 6144
                         end
                     else
                         besselix(1, ξ) / (ξ * besselix(0, ξ))
                     end)
        # I₀(ξ) − 1 scaled as W, without the cancellation of the difference near ξ = 0.
        block.i0minus[i] = abs(nominal(ξ)) > 0.5 ? block.W[i] - exp(-block.scaling[i]) :
                           i0m1(ξ) * exp(-block.scaling[i])
    end
    πT = one(s) * π
    for j in eachindex(input.radius), i in eachindex(input.radius)

        t = min(input.earth_layer[i], 2)
        u = min(input.earth_layer[j], 2)
        h_i = abs(input.y[i])
        h_j = abs(input.y[j])
        r = input.radius[i]
        y = abs(input.x[i] - input.x[j])
        # The vertical distance of a term in each medium: from the source to the target, and
        # from the source to the interface.
        h_ts = ntuple(m -> (m == t) * h_i + (m == u) * h_j, 2)
        h_s = ntuple(m -> (m == u) * h_j, 2)
        w = block.scaling[i] + block.scaling[j]
        # The direct and image term of two cables in one medium, averaged over the
        # circumference of the receiver and scaled as the source column.
        Λ_ij = if t == u
            D = hypot(input.x[i] - input.x[j], input.y[i] - input.y[j])
            D′ = hypot(input.x[i] - input.x[j], h_i + h_j)
            exp(block.scaling[j]) * Λ(f, κ[t], r, D, D′)
        else
            zero(s)
        end
        # `ẑ₁ ẑ₂ / Δẑ` from the source to the target
        sL̃ = block.W[i] / πT *
              first(integrate(
            SommerfeldIntegral(κ, y, (c = ẑ[1] * ẑ[2], d = (Δẑ,), h = h_ts, w)),
            section.method, section, buffers))
        t == u && (sL̃ += ẑ[t] / (2πT) * Λ_ij)
        Φ̃ = zero(sL̃)
        if !iszero(Γ)
            # `(ẑ₁ a₁ + ẑ₂ a₂) / (Δẑ Δŷ)` from the source to the target
            Φ̃ = s / πT * block.W[i] *
                 first(integrate(
                     SommerfeldIntegral(
                         κ, y, (n = (ẑ[1], ẑ[2]), d = (Δẑ, Δŷ), h = h_ts, w)),
                     section.method, section, buffers))
            t == u && (Φ̃ += s / (2πT * ŷ[t]) * Λ_ij)
        end
        K̃_ij = sL̃ - Γ^2 / s * Φ̃
        P̃_ij = if t == 1
            # The potential of the air receiver to the interface, `a₂ / (a₁ Δŷ)` in three terms.
            # The first has the mean I₀ − 1 at the receiver. The second is the vertical from the
            # interface to the receiver, and the third has the mean J₀ − 1 at the interface.
            s / πT * first(integrate(
                SommerfeldIntegral(κ, y,
                    (c = block.i0minus[i], n = a₂, d = (a₁, Δŷ), h = h_ts, w),
                    (c = -1, n = a₂, d = (a₁, Δŷ), h = h_s, Δh = (h_i, 0),
                        w = block.scaling[j]),
                    (c = -1, n = a₂, d = (a₁, Δŷ), h = h_s, Δr = r, w = block.scaling[j])),
                section.method, section, buffers))
        else
            # `a₁ / (a₂ Δŷ)` from the source to the target
            s / πT * block.W[i] *
            first(integrate(
                SommerfeldIntegral(κ, y, (n = a₁, d = (a₂, Δŷ), h = h_ts, w)),
                section.method, section, buffers))
        end
        t == u && (P̃_ij += s / (2πT * ŷ[t]) * Λ_ij)
        # A receiver in the air adds the voltage of the vertical below it, from infinite depth
        # to the interface: `a₁ / (a₂ Δŷ)` with the mean J₀. Every voltage refers to that depth.
        if t == 1
            P̃_ij += s / πT * first(integrate(
                SommerfeldIntegral(
                    κ, y, (n = a₁, d = (a₂, Δŷ), h = h_s, r, w = block.scaling[j])),
                section.method, section, buffers))
        end
        block.K̃[i, j] = K̃_ij
        block.P̃[i, j] = P̃_ij
        block.T[i, j] = (i == j ? inv(block.W[i]) : zero(K̃_ij)) - block.F[i] * K̃_ij
    end
    # The currents close on the circumferences.
    copyto!(block.factor, transpose(block.T))
    factor = factorize!(block.factor, block.pivots)
    copyto!(block.rhs, transpose(block.P̃))
    ldiv!(factor, block.rhs)
    copyto!(block.Pg, transpose(block.rhs))
    @. block.Zg = block.K̃ + Γ^2 / s * block.P̃
    copyto!(block.rhs, transpose(block.Zg))
    ldiv!(factor, block.rhs)
    copyto!(block.Zg, transpose(block.rhs))
    return buffers
end

function (f::Formula{:martins2026})(::Val{:Z}, i, j, buffers, input, media, s)
    from_buffer(f, buffers).Zg[i, j]
end

function (f::Formula{:martins2026})(::Val{:P}, i, j, buffers, input, media, s)
    from_buffer(f, buffers).Pg[i, j]
end
