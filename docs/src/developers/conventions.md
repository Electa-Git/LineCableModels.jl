# Conventions

## Documentation language

Use US English in docstrings and project documentation. Preserve API identifiers,
file paths, quoted titles, and proper names. State what a calculation does,
define its physical inputs and units, and distinguish implemented behavior from
approximations and literature results. Omit promotional claims and process
terminology when a concrete description suffices.

LineCableModels follows the SciML formatter style. Run:

```julia
using JuliaFormatter
format(".")
```

before committing Julia source.

## Docstrings

DocStringExtensions abbreviations are used in docstrings so that declarations remain
aligned with the implementation.

### Placement and content

- Place a docstring immediately before the documented module, type,
  constructor, function, or constant.
- Use triple double quotes, except for concise field and constant docstrings.
- Describe implemented behavior. Do not infer equations, units, or defaults
  from a name.
- Describe the current API directly. Keep development history, removed APIs,
  and migration notes out of reference documentation and docstrings.
- State each fact once.
- Link related local bindings inline when the relationship helps the reader.

Use `@doc` for an inner constructor written inside a `struct`. An outer
constructor at module scope uses an ordinary preceding docstring.

### Physical quantities and equations

State the SI unit for every physical argument, return value, field, and
constant. In Julia docstring source, escape square brackets and LaTeX commands:

```julia
"Series resistance `\\[Ω/m\\]`."
"Relative permeability `\\[dimensionless\\]`."
```

Comments inside Julia examples use ordinary brackets, such as `# [m]`.

When code directly evaluates a physical law, approximation, or reduction that
matters to the method's meaning, include the equation and define its symbols:

````julia
"""
$(TYPEDSIGNATURES)

Return the series impedance:

```math
Z(f) = R + \\mathrm{j} 2 \\pi f L,
```

where ``R`` is resistance, ``L`` is inductance, and ``f`` is frequency.
"""
````

Accessors, forwarding methods, and bookkeeping functions do not need a
mathematical section unless they evaluate the documented expression.

The equations of a formula of a family, `Formula{:id}`, are given in one docstring, at the
top of the file of the formula and beside its code. The docstring precedes the bare call
`Formula(::Val{:id})`. Julia files it under `Formula` with the key `Tuple{Val{:id}}`, one
key per formula, and the call defines no method. A callable of the formula has no docstring
of its own, because Julia keys such a docstring by the argument types alone and two formulas
of one family would share it. Document a programmatic method of the formula by what it
returns, with a link to that docstring, without repeating the equations.

The docstring of a formula has five parts, in this order:

1. The signature, `Formula(Val(:id); options...)`, or `Formula(Val(:id))` for a formula
   without options.
2. A summary of one sentence, with the citation of the source: the computed quantity, the
   configuration and the method by which it is computed. This sentence is shown in the index
   of the family on the theory pages.
3. The equations, introduced by one sentence. After the display, a list that begins with
   "where" has one item per symbol and its unit. A definition that is itself an equation,
   such as ``w = m r``, belongs to the display.
4. A paragraph on what is neglected in the formula and on the range of validity stated in
   its source, with the warnings of a computation.
5. The sections that apply, in this order: `# Harmonic orders`, `# Evaluation` for the
   numerical method, `# Options` and `# Callables`.

For a formula without a source in the literature, the citation is the section of the theory
pages where it is derived.

````julia
"""
    Formula(Val(:id); options...)

Earth-return impedance of conductors in the air over a homogeneous earth, by the
approximation of its author [Author2000](@cite).

The impedance between conductors ``i`` and ``j`` is

```math
Z_{g,ij} = \\frac{s \\mu_0}{2 \\pi} \\ln\\frac{D'_{ij}}{D_{ij}},
```

where

- ``s`` is the complex frequency \\[1/s\\],
- ``D_{ij}`` is the distance between the conductors \\[m\\], and
- ``D'_{ij}`` is the distance between conductor ``i`` and the image of conductor ``j`` \\[m\\].

The displacement current of the earth is neglected.

# Callables

`formula(Val(:Z), i, j, buffers, input, media, s)` returns an entry of ``\\mathbf Z_g``.
"""
Formula(::Val{:id})

defaults(::Type{Formula{:id}}) = (integral = integrate => :quad,)
````

The docstring of the family module describes the quantity computed by the formulas of the
family and the definitions they share. That docstring is shown on the theory page of the
family, with the index of the formulas of `FORMULAS` and the summary of each. The docstrings
of the formulas follow, in the order of `FORMULAS`.

### DocStringExtensions abbreviations

- `$(TYPEDSIGNATURES)` is the default opening for functions and constructors.
- `$(SIGNATURES)` is suitable when typed signatures obscure the public call.
- `$(FUNCTIONNAME)` inserts the name of the function, so that executable examples follow
  renames.
- `$(TYPEDEF)` inserts a type declaration.
- `$(TYPEDFIELDS)` inserts fields, declared types, and field docstrings.
- `$(FIELDS)` omits declared field types when they would distract from the
  public meaning.
- `$(METHODLIST)` is reserved for a multi-method interface whose purpose is to
  list implementations.
- `$(IMPORTS)` and `$(EXPORTS)` insert the imports and the exports of a module.

Do not repeat generated text by hand.

### Function structure

Use this section order, omitting sections that do not add information:

1. description and any implemented equation.
2. `# Arguments`.
3. `# Keywords`.
4. `# Returns`.
5. `# Notes` for assumptions or limitations.
6. `# Errors` for deliberate exceptions.
7. `# Examples`.

````julia
"""
$(TYPEDSIGNATURES)

Describe the implemented operation.

# Arguments

- `value`: Physical input `\\[unit\\]`.

# Keywords

- `length_prefix`: metric prefix of a per-length denominator. Default: `:kilo`.

# Returns

- Completed value in `\\[unit\\]`.

# Errors

- Throws `ArgumentError` when `length_prefix` is unsupported.

# Examples

```jldoctest
result = $(FUNCTIONNAME)(1.0; length_prefix=:kilo) # [unit]
@assert isfinite(result)
# output
```
"""
````

List arguments in declaration order and document each returned tuple member.
Prefer `jldoctest` for a self-contained public example. Examples requiring an
external executable, graphical interaction, network access, or repository
fixtures belong in the developer guides.

### Type and module structure

Use `$(TYPEDEF)` and `$(TYPEDFIELDS)` for a type. Put a concise docstring above
each field:

````julia
"""
$(TYPEDEF)

Represent a cable section.

$(TYPEDFIELDS)
"""
struct CableSection{T <: Real}
    "Section thickness `\\[m\\]`."
    thickness::T
end
````

Begin a module docstring with the indented module name and its purpose, then use
`$(IMPORTS)` and `$(EXPORTS)` when those lists aid the reader. For a physical constant, use
a concise single-line docstring with its symbol and SI unit.

## Prose checks

Vale and cspell, configured in `.github/prose/`, must pass on every maintained file. A
finding is fixed by rewriting the sentence, never by altering the spelling of a word or by
adding a disable directive. Only the maintainers add a word to the dictionary or change a
rule.

Where a rule of Vale misreads a sentence, or is right in general and wrong for that
sentence, the finding is accepted instead by a waiver in `.github/waivers.toml`. A waiver
contains the rule, the file and a part of the paragraph, and by that text it is tied to the
paragraph, in the file and in the page built from it. Once the rule finds nothing in a
paragraph of the file with that text, the check reports the waiver as stale and fails.

## Tests

Every test calls feature code and checks a feature result. It asserts only what the code
under test can produce. It does not test what a constructor or `validate` already throws
for, and it does not branch to defend against a failure that cannot occur. A test compares
quantities, never the fields of a structure that happens to contain them.

## Symbols and identifiers

A formula's expression is written with the symbols of its docstring and its source, in its
locals, positional arguments, buffer keys and tags. A decorated symbol is a base
letter and a Unicode mark. The symbol `K̃` is U+004B and the tilde U+0303, and `P̃`
and `Z̃` have the same form. A symbol used as the name of a
function, a field or a keyword is a term of the lexicon. Its case counts: `Γ` and
`γ` are two terms. The recipe and programmatic verbs, the slots and the keywords
of a formulation are plain words, because a user types them.

Wherever an equation is given in a docstring, an argument or a local for which the equation
has a symbol is named by that symbol. The arguments `κ`, `r`, `h`, `D` and `D′` of
`Λ` are the symbols of its equation.

Within a module, one letter is one quantity: `p` and `q` are points, `a`, `b`, `r`, `t`,
`w` and `h` are lengths, and `φ` and `span` are angles. Fields use the subscripts of
the mathematics, such as `ri` and `ro` of a `Tubular`. Public functions use the
spelling of the API, such as `r_in` and `r_ex`.

A physical element is named by a physical noun: `CircularPattern`, `Helix`. A primitive
cross-section is named by an adjective of the cable trade: `Circular`, `Tubular`,
`SectorShaped`. An operator on an element is named after its action: `Offset`, `Repeat`,
`Lay`, `Enclosure`. A selector symbol denotes a definite act, law or source, such as
`:martins2026` or `:schelkunoff1934`, and never a vague quality such as `:auto`.
`:default` is not a formula: the formulation's constructor resolves it to the default
formula of the slot.

A formula is named by the short identifier that best says what it is. Plain physics
is named by its plain name: `:lossless`, `:ideal`, `:series`. A formula of the literature
is named `:authorYear`: `:carson1926`, `:martins2026`. To formulas of one author and year,
`a` and `b` are appended. Each identifier is its own formula. A model is selected by its
identifier, not by an option of a formula.

## Numbers

`Real` bounds a numeric type parameter, as in `Circular{T <: Real}`. A constructor
promotes the physical quantities it takes to one type, at least `Float64`: `Circular(r, at)`
has the type that `r` and the coordinates of `at` promote to with `Float64`. An integer
that counts or controls a computation is an integer, such as the number `n` of members
of a `CircularPattern` or the option `order` of `:schelkunoff1934`.

An operation is implemented by the fastest method that solves it for `Float64`. Another
number type, such as a dual, a `Measurement` or an interval, has a method of its own,
selected by dispatch, where that implementation does not apply to it. `factorize!` is the
case: LAPACK's `getrf!` for the BLAS element types, and Julia's generic `lu!` for any other
element type.
