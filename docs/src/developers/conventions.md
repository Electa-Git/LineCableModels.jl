# Conventions

```@meta
CurrentModule = LineCableModels
```

The form in which the code, its docstrings, the documentation pages and the tests are written
is given below, each rule with its reason. A case that a rule does not foresee is settled by
that reason, and a case where the reason does not hold is brought to the maintainers. The
structure of the code is given in the [package design](design.md) and its [guards](guards.md).

## Code

LineCableModels follows the SciML formatter style, set in `.JuliaFormatter.toml`. Run

```julia
using JuliaFormatter
format(".")
```

before committing Julia source.

A comment states why a line that is not obvious is needed: the physics it encodes, the
failure it avoids or the property of a dependency it relies on. A later reader of the line
then finds its reason beside it.

## Errors and warnings

An exception has the meaning that Julia gives its type:

- `DomainError(value, message)`: a value lies outside the set where its quantity is defined,
  such as a negative thickness or a spacing smaller than the outer diameter of the cables in
  [`trefoil`](@ref). The value is the first argument.
- `ArgumentError(message)`: an argument is not accepted as a whole, such as an unknown key of
  an options record or two terminals of one cable in contact.
- `DimensionMismatch(message)`: two sizes that must agree differ, such as the number of indices
  of a terminal in [`@trefoil`](@ref) and its three cables.

The message states the quantity, the value or the parts involved and the condition, in the
terms of the domain: `a trefoil of the cable … takes a spacing of at least its outer diameter,
… m`. The reader of the message then knows what to change in the input.

A warning is issued with `@warn` where a computation continues with a result that the user
judges, as in these cases:

- a quantity outside the [`domain`](@ref) of a formula
- a result that is not physical, such as a series impedance that is not passive
- a numerical tolerance that was not met

The message gives the quantity and the condition, with the frequencies where it occurs.

## Documentation language

Use US English in docstrings and pages. Identifiers, file paths, quoted titles and proper
names are written as they are.

The documentation describes the current interface and the implemented behavior of the package,
and an approximation or a literature result is stated to be one. Development history, removed
interfaces, plans and migration notes are not written in it, because a reader takes each
sentence as a fact of the present code.

Only an agent acts. A person, such as the user or the reader, and a function, a method or a
program perform acts: [`trefoil`](@ref) returns placements, and GetDP solves the field
equations. A page, a figure, a gallery, a mode, a cable or a module does not act. The sentence
states the physical or mathematical relation, or uses the passive voice: "the modal equation
is solved for each mode with its own Γ", where "each mode solves the modal equation" would give
the mode an act. Literal motion stays: the return current moves into the sheath. The passive
voice is also the form for a purpose, a use or a result: "is used for", "is computed from".

Each sentence gives a quantity, a method, a condition or a result, and a sentence that gives
none of them is removed. The contents of a page are listed as links and noun phrases.

An accuracy, an error, a tolerance that was met or a run time is not written as a number in a
page or a docstring, because it changes with the code. The page refers to the
[reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references)
instead. A warning to the reader is written where it prevents a mistake in the use of the
package, and the text does not qualify its own method or coverage.

Headings are noun phrases for the object or the operation of the section, with that noun as the
first word: "Scan", "Roots of the modal equation". They open with no article and mention no
release or version.

## Docstrings

DocStringExtensions abbreviations are used in docstrings so that declarations remain
aligned with the implementation.

### Placement and content

- Place a docstring immediately before the documented module, type,
  constructor, function, or constant.
- Use triple double quotes, except for concise field and constant docstrings.
- Describe implemented behavior. Do not infer equations, units, or defaults
  from a name.
- State each fact once.
- Link a type or a function of the package that the docstring names, as [`Placement`](@ref)
  and [`build`](@ref) in the docstring of `trefoil` below.

Use `@doc` for an inner constructor written inside a `struct`. An outer
constructor at module scope uses an ordinary preceding docstring.

### Physical quantities and equations

State the SI unit for every physical argument, return value, field, and
constant, in square brackets after the description. In Julia docstring source, escape square
brackets and LaTeX commands:

```julia
"Series resistance \\[Ω/m\\]."
"Relative permeability \\[dimensionless\\]."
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

- `$(TYPEDSIGNATURES)` opens the docstring of a function or a constructor.
- `$(TYPEDEF)` inserts the declaration of a type.
- `$(TYPEDFIELDS)` inserts the fields of a type, their declared types and their docstrings.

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

The docstring of [`trefoil`](@ref), in `src/datamodel/builders.jl`, has this form:

````julia
"""
$(TYPEDSIGNATURES)

Return the placements of three cables of `design` in a trefoil formation about `at`. The
centers lie on the vertices of an equilateral triangle of side `spacing`, at ``90°``,
``210°`` and ``330°`` on the circle of radius ``s / \\sqrt{3}``, where ``s`` is `spacing`
\\[m\\]. Each cable has the rotation of `at`.

# Keywords

- `spacing`: distance between the centers of neighbors \\[m\\]. The cables touch when it equals
  the outer diameter of `design`.
- `at`: [`Placement`](@ref) of the center of the formation. Default: the origin.

# Returns

- A vector of [`Placement`](@ref)s, one per cable, for [`build`](@ref)`(CableSystem, …)`.

# Errors

- Throws `DomainError` when `spacing` is less than the outer diameter of `design`.
"""
````

List arguments in declaration order and document each returned tuple member.
Prefer `jldoctest` for a self-contained public example. Its code ends with an `@assert` on
the result and an empty `# output`, as in the docstring of [`@layers`](@ref):

````julia
```jldoctest
earth = @layers begin
    EarthLayer(Inf, 1.0, 1.0)
    EarthLayer(100.0, 10.0, 1.0, 5.0)
    EarthLayer(1000.0, 10.0, 1.0)
end
@assert length(earth.layers) == 3
# output
```
````

Examples requiring an external executable, graphical interaction, network access, or
repository fixtures belong in the developer guides.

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
    "Section thickness \\[m\\]."
    thickness::T
end
````

Begin a module docstring with the indented module name and its purpose. For a physical
constant, use a concise single-line docstring with its symbol and SI unit.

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

A property of a computation that the package states, such as a frequency loop free of
allocations, is tested. The frequency loop is called once, and its second call is measured with
`@allocated`, inside an anonymous function so that its arguments have concrete types:

```julia
Engine.solve!(Z, Y, trace, problem, input, formulation, buffers, options)
@test only(map(
    (z, y, t, p, i, f, b, o) -> @allocated(Engine.solve!(z, y, t, p, i, f, b, o)),
    (Z,), (Y,), (trace,), (problem,), (input,), (formulation,), (buffers,),
    (options,))) == 0
```

An inferred return type is tested with `@inferred`, and a warning with `@test_logs`.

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

A printed display writes a quantity with its symbol, as `ρ`, `μr` and `εr` in the display of
a material. A keyword that a user types is a word, such as `start_angle`, because a Greek
letter is slow to type. The option `Γ` of the formulas that depend on the longitudinal
wavenumber is the exception.

Tolerances are `rtol` and `atol`, and a cap on a count is `max_` followed by what it counts:
`max_evals`, `max_halvings`, `max_elements`. These are the forms of the numerical packages of
Julia, read without a glossary. An option passed on to a dependency keeps the keyword of that
dependency: `maxevals` of the option `integral` is the keyword of QuadGK.

A function that modifies one of its arguments ends in `!`, as the functions of Julia do:
`to_buffer!`, `solve!`, `factorize!`.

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
