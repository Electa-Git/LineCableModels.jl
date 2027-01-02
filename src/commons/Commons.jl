"""
    LineCableModels.Commons

Define the grammar that is extended with methods in the other modules, and the option
records of formulations and backends. Its functions [`validate`](@ref), [`resolve`](@ref),
[`build`](@ref), [`compute`](@ref), [`defaults`](@ref), [`select`](@ref), [`integrate`](@ref)
and [`initialize_buffers`](@ref) are the grammar,
with the supertypes [`AbstractFormulation`](@ref) and [`AbstractBackend`](@ref). A type of
another module is integrated into the package by methods of these functions and of Julia's
own, such as `==`, `map`, `convert`, `in` and `run`.
"""
module Commons

using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

export build, resolve, validate, compute, defaults, select, integrate, initialize_buffers,
       nominal, tolerance
export AbstractFormulation, AbstractBackend, FormulationOptions, ComputationOptions

"""
    validate(subject, context...)

Reject an invalid input before its consumer uses it. Return `subject`, the first positional
argument, unchanged.

`subject` is user input or an input derived from it. The optional context is what the
subject is checked for: its consumer, such as the problem, formulation, physical model or
result being built, or, for the result of a relation or record, the function that produced
it. The data required by the check follow the context. A method can warn on a value that it
can compute but that is questionable, such as one outside a formula's range of validity.

# Errors

- Throws a native exception that identifies the invalid field, value, and required
  condition.
"""
function validate end

"""
    resolve(context, declaration)

Complete `declaration` with what `context` determines. A cross-section is located in a
frame by a placement, and so is a part, with every part inside it and the data of a cable.
"""
function resolve end

"""
    build(T, declarations...)

Construct one completed `T` from its declarations, such as the design of a cable from
its declared parts.
"""
function build end

"""
    compute(problem, formulation; kw...)
    compute(backend, problem, formulation; kw...)

Run one computation of `problem` with `formulation`. A method of `backend` selects the
default backend. Another backend is selected by passing it first.

# Arguments

- `problem`: problem to compute.
- `formulation`: formulas and their controls.

# Keywords

- `kw...`: computation options of the selected backend.

# Returns

- The result of the selected backend.

# Notes

A computation runs with the controls set by its options. Where an error estimate exceeds the
tolerance of its options, as for an integral, it warns and returns the result. The
`validate` of a computed medium or result warns once where it is nonphysical, as for an
equivalent earth whose resistivity is not positive. The computation then returns its result.
"""
function compute end

"""
    defaults(owner)
    defaults(backend, formulation)
    defaults(integrate, method)

Return the declared option keys and default values of an owner. An option whose values lie
in a range is declared with it, as `(default = value, range = values)`.

# Arguments

- `owner`: formula or formulation type.
- `backend` and `formulation`: backend type and formulation type of a computation.
- `method`: tag of an integration method, such as `Val(:quad)`.

# Returns

- A `NamedTuple` whose value types define the option types.
"""
function defaults end

"""
    integrate(integral, method, section, buffers)
    integrate(integral, section, buffers)

Evaluate `integral`, a type that states an integral, by the method of the tag `method`, with
the controls `section` from [`defaults`](@ref) and what [`initialize_buffers`](@ref)
prepared in `buffers`. Without the tag, the method is chosen by the integral itself, where
the choice is no option of a user. `integrate(f, domain..., section)` integrates the
function `f` over a domain by the rule of `section`.
"""
function integrate end

"""
    initialize_buffers(owner, data..., buffers)

Prepare once, before a loop of evaluations, what every evaluation of `owner` reads, and
return it: the arrays of a formula or an integral before the loop over frequencies, or the
data of a region before the loop over its pairs.
"""
function initialize_buffers end

"""
    select(default, value)

Convert an option to its declared type or lift a formula selection into its slot. The
keyword constructor of a formulation lifts the selection of each slot once. The identifier
`:default` selects the default formula. For `CoaxialFormulation` it is that of the declaration
`Family.Formula => :id`, given as `default`. For a slot of `FEM`, the method
`select(FEM, Val(slot), Val(:default))` returns it.

# Arguments

- `default`: default value. For a formula, the type of the formulas of a family, paired with the
  identifier of its default.
- `value`: supplied option value or formula selection. A selection is an identifier, an
  identifier paired with options, or a formula.

# Returns

- The converted option or selected formula.
"""
function select end

"""
$(TYPEDEF)

Represent the common supertype of formulations and formulas.
"""
abstract type AbstractFormulation end

"""
$(TYPEDEF)

Represent the common supertype of backend singletons that execute a formulation. The
computation options of a backend `B` for a formulation type `F` are declared by
`defaults(::Type{B}, ::Type{F})`, and the computation is executed by its method
`compute(::B, problem, formulation, options::ComputationOptions{B})`. For every backend,
`compute(backend, problem, formulation; kw...)` builds the options once and calls that
method.
"""
abstract type AbstractBackend end

"""
$(TYPEDSIGNATURES)

Return a real number unchanged or a complex number with nominal real and imaginary parts.
Nominal values are used for the branches of kernels and the breakpoints of integrations, so
that their selection does not depend on the uncertainty. The method of the Measurements
extension returns the nominal value of a `Measurement`, and that of the ForwardDiff
extension the value of a `Dual`, the innermost value of a nested dual. The method of the
IntervalArithmetic extension returns the midpoint of an `Interval`.

# Arguments

- `value`: numeric quantity.

# Returns

- The nominal value, in the unit of `value`.

# Notes

A branch at a degenerate value tests the nominal value where its branches agree to first
order there. In the internal-impedance formula `:schelkunoff1934`, a tube whose inner radius
is nominally zero is given the surface impedance of a solid conductor. A cusp is a point
where the exact value has no derivative, as the distance from the origin has at the origin.
There the branch tests the nominal value, and the derivative is zero. A branch that drops a
parameter whose derivative is nonzero there tests the exact value. The displaced sides of a
sector are omitted from its contour only where `apex` is exactly zero.
"""
nominal(value::Real) = value
nominal(value::Complex) = complex(nominal(real(value)), nominal(imag(value)))

"""
$(TYPEDSIGNATURES)

Return the absolute tolerance at the scale `x`, in the unit of `x`:
``\\sqrt{\\operatorname{eps}(x)}\\,\\max(1, x)``. Here ``\\operatorname{eps}(x)`` is the
spacing of the `Float64` numbers at the nominal value of `x`.

Two parts of a cable touch when they lie within this length of each other. It is the same in
every number type. The dimensions of a cable are decimal numbers, and `4.5e-3` in `Float64`
differs from three times `1.5e-3` in `BigFloat` by the rounding of `Float64`.

# Arguments

- `x`: scale of the compared quantity.

# Returns

- The tolerance, a `Float64`, in the unit of `x`.
"""
function tolerance(x::Real)
    scale = Float64(nominal(x))
    return sqrt(eps(scale)) * max(1.0, scale)
end

include("options.jl")

end
