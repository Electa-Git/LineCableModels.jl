"""
    LineCableModels.Engine.InternalImpedance

Compute the inner, outer and transfer surface impedances of a tubular conductor of inner
radius ``r_\\mathrm{in}`` and outer radius ``r_\\mathrm{ex}``, a solid conductor when
``r_\\mathrm{in} = 0``. The equations of the formula `:id` and its callables are documented
in the docstring of `Formula(Val(:id))`.
"""
module InternalImpedance

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ...Commons: defaults, validate
using ...Commons: FormulationOptions, nominal
using ..Engine: AbstractFormula, LineParametersProblem, factorize!
using ...Materials: Material
using ...BaseGeometry: Segment, perimeter
using ...DataModel: Circular, Tubular, regions, terminals
import ..Engine: domain
using IntervalSets: (..)
using LinearAlgebra: ldiv!
using SpecialFunctions: besselix, besselkx

export Formula, FORMULAS

"Identifiers of the internal-impedance formulas."
const FORMULAS = (:schelkunoff1934, :wedepohl1973)

"""
$(TYPEDEF)

Represent a formula for the surface impedances of a tubular conductor.
Its options form a record of type `FormulationOptions{Formula{ID}}`, with `ID` the formula
identifier. Formulas of one identifier are equal when their options are equal.

$(TYPEDFIELDS)
"""
struct Formula{ID, O <: FormulationOptions} <: AbstractFormula{ID}
    "Options of the formula."
    options::O
    function Formula{ID}(options::O) where {ID, O <: FormulationOptions{Formula{ID}}}
        return new{ID, O}(options)
    end
end

"""
$(TYPEDSIGNATURES)

Build the formula named by `ID` with its declared defaults and supplied options.

# Arguments

- `Val{ID}`: formula identifier from [`FORMULAS`](@ref).

# Keywords

- `kw...`: options declared by [`defaults`](@ref) for `Formula{ID}`.

# Returns

- A [`Formula`](@ref) with a typed option record.

# Errors

- Throws `ArgumentError` for an unknown identifier or option.
"""
Formula(::Val{ID}; kw...) where {ID} = Formula{ID}(FormulationOptions(Formula{ID}; kw...))

# A computation refuses a terminal whose conductor regions all have infinite resistivity. Its
# tube has no conductance, and a material admits an infinite resistivity.
function validate(problem::LineParametersProblem, formula::Formula)
    for design in problem.system.designs, terminal in terminals(design)

        rho = [region.material.electric.ρ
               for region in regions(terminal)
               if region.material isa Material{eltype(problem.system), :conductor}]
        any(isfinite, rho) || throw(DomainError(rho,
            "the internal-impedance formula :$(nameof(formula)) computes the surfaces of a tube of finite resistivity; the terminal $(terminal.name) of the cable $(design.id) has no region of finite resistivity"))
    end
    return problem
end

"""
    internal(D, V, H, flux, pivots, outline, ŷ, ẑ, ẑ′)

Write into `D` the impedance \\[Ω/m\\] of a solid conductor of any cross-section between the segments of its `outline`: the axial electric field on each segment for
a unit current on each. This current replaces the metal by the medium of the impedivity `ẑ′` around it. Every formula has
this method, because no closed form is known for these cross-sections.

# Equations

The axial field ``E`` in the metal satisfies ``\\nabla^2 E = \\kappa^2 E`` with ``\\kappa^2 = \\hat y \\hat z``. Its Green's function with zero potential at the distance
``a`` from the source is

```math
\\Lambda_\\kappa(d) = K_0(\\kappa d) - \\frac{K_0(\\kappa a)}{I_0(\\kappa a)}\\, I_0(\\kappa d), \\qquad
\\Lambda_0(d) = \\ln \\frac{a}{d},
```

where ``a`` is half the length of the outline, and no point of the cross-section is farther from another. With a source ``\\sigma`` on each segment, the
field on the segments and its derivative along their outward normals are

```math
2 \\pi \\mathbf E = \\mathbf V_\\kappa \\boldsymbol\\sigma, \\qquad
2 \\pi\\, \\partial_n \\mathbf E = \\mathbf H_\\kappa \\boldsymbol\\sigma = \\left( \\pi \\mathbf I + \\partial_n \\mathbf V_\\kappa \\right) \\boldsymbol\\sigma .
```

The tangential magnetic field is ``\\partial_n E / \\hat z``. The surface current is its excess over that in the medium ``\\hat z'`` with the same ``E``
on the outline, where ``\\kappa = 0``. With the lengths ``\\ell`` of the segments,

```math
\\mathbf D = \\left[ \\operatorname{diag}(\\ell) \\left( \\frac{1}{\\hat z} \\mathbf H_\\kappa \\mathbf V_\\kappa^{-1}
    - \\frac{1}{\\hat z'} \\mathbf H_0 \\mathbf V_0^{-1} \\right) \\right]^{-1} .
```

The field is taken at the middle of each segment. ``\\mathbf H_0`` has the diagonal with which no source has a net flux out of the
outline (Gauss's law), and a constant field has no flux in ``\\mathbf H_0 \\mathbf V_0^{-1}``. The terms with ``\\kappa`` have the same two corrections.

# Arguments

- `D`: destination, one row and one column per segment.
- `V`, `H`, `flux`, `pivots`: work arrays, `flux` with two entries per segment.
- `outline`: segments of the outline, counterclockwise.
- `ŷ`, `ẑ`: admittivity \\[S/m\\] and impedivity \\[Ω/m\\] of the metal.
- `ẑ′`: impedivity of the medium around it \\[Ω/m\\].
"""
function (::Formula)(
        D::AbstractMatrix, V::AbstractMatrix, H::AbstractMatrix, flux::AbstractVector,
        pivots::AbstractVector, outline::Vector{Segment{T}}, ŷ::Complex{T}, ẑ::Complex{T},
        ẑ′::Complex{T}) where {T <: Real}
    ℓ(i) = perimeter(outline[i])
    segments, n = eachindex(outline), length(outline)
    whole = sum(ℓ, segments)
    net, uneven = view(flux, 1:n), view(flux, (n + 1):2n)
    fill!(D, zero(ẑ))
    # The matrices are the transposes of those of the equations.
    for (κ, z) in ((zero(ẑ), -ẑ′), (sqrt(ŷ * ẑ), ẑ))
        greens!(V, H, outline, κ, whole / 2)
        for j in segments
            if iszero(κ)
                net[j] = sum(i -> H[j, i] * ℓ(i), segments) / ℓ(j)
            end
            H[j, j] -= net[j]
        end
        ldiv!(factorize!(V, pivots), H)
        for i in segments
            if iszero(κ)
                uneven[i] = sum(j -> H[j, i], segments) / whole
            end
            for j in segments
                D[j, i] += ℓ(i) / z * (H[j, i] - uneven[i] * ℓ(j))
            end
        end
    end
    # The exact matrix is symmetric.
    for j in segments, i in 1:(j - 1)

        D[i, j] = D[j, i] = (D[i, j] + D[j, i]) / 2
    end
    fill!(V, zero(ẑ))
    for i in segments
        V[i, i] = 1
    end
    ldiv!(factorize!(D, pivots), V)
    return copyto!(D, V)
end

# The field `V[j, i]` at the middle of the segment `i`, and its normal derivative `H[j, i]`, for a unit source spread evenly over the
# segment `j`, with the Green's function that is zero at the distance `a`.
function greens!(V::AbstractMatrix, H::AbstractMatrix, outline::Vector{Segment{T}},
        κ::Complex{T}, a::T) where {T <: Real}
    # Gauss's rule of three points on (-1, 1), with weights of the sum 1.
    rule = ((-sqrt(T(3) / 5), T(5) / 18), (zero(T), T(4) / 9), (sqrt(T(3) / 5), T(5) / 18))
    # No field is left at 40 penetration depths from a source.
    reach = iszero(κ) ? T(Inf) : 40 / real(κ)
    image = iszero(κ) || 2a > reach ? zero(κ) :
            exp(-κ * a) * besselkx(0, κ * a) / besselix(0, κ * a)
    # The Green's function and its derivative at the distance `d`.
    function Λ(d)
        iszero(κ) && return complex(log(a / d)), complex(-1 / d)
        d > reach && return zero(κ), zero(κ)
        k = exp(-κ * d)
        k₀, k₁ = k * besselkx(0, κ * d), k * besselkx(1, κ * d)
        iszero(image) && return k₀, -κ * k₁
        i = image * exp(real(κ) * (d - a))
        return k₀ - i * besselix(0, κ * d), -κ * (k₁ + i * besselix(1, κ * d))
    end
    for (i, (; p, q)) in enumerate(outline)
        x, normal = (p + q) / 2, -im * (q - p) / abs(q - p)
        for j in 1:(i - 1)
            source = outline[j]
            δ = x - (source.p + source.q) / 2
            outward, d = -im * (source.q - source.p) / abs(source.q - source.p), abs(δ)
            if d > 4 * max(abs(q - p), abs(source.q - source.p))
                # The mean over a segment so far away is the value at its middle, to about 0.5 %.
                v, ∂v = Λ(d)
                V[j, i] = V[i, j] = v
                H[j, i],
                H[i, j] = ∂v * real(δ * conj(normal)) / d, -∂v * real(δ * conj(outward)) / d
                continue
            end
            V[j, i] = V[i, j] = H[j, i] = H[i, j] = zero(κ)
            for (t, w) in rule
                here, there = δ - t * (source.q - source.p) / 2, -δ - t * (q - p) / 2
                v, ∂v = Λ(abs(here))
                V[j, i] += w * v
                H[j, i] += w * ∂v * real(here * conj(normal)) / abs(here)
                v, ∂v = Λ(abs(there))
                V[i, j] += w * v
                H[i, j] += w * ∂v * real(there * conj(outward)) / abs(there)
            end
        end
        # The mean over the segment itself, on intervals that are halved toward the logarithmic peak in its middle.
        half = abs(q - p) / 2
        h, v = min(half, reach), zero(κ)
        for _ in 1:8
            h /= 2
            for (t, w) in rule
                v += h * w * first(Λ(h * (3 + t) / 2))
            end
        end
        V[i, i], H[i, i] = (v + h * (1 + first(Λ(h)))) / half, complex(T(π))
    end
    return V, H
end

include("schelkunoff1934.jl")
include("wedepohl1973.jl")

end
