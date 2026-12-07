# Contributing

LineCableModels is a research package for the line parameters of power cables. New formulas,
new cable constructions, new backends, reference systems, corrections and documentation are
welcome. A contribution is judged on the physics it computes, checked against the reference
systems and the finite-element results. It is judged as well on the structure it leaves in the
code and on its effect on the run time and the allocations of a computation.

The general practice of pull requests, versions and releases follows
[ColPrac](https://github.com/SciML/ColPrac). This page states what is specific to the package.
The design of the package is described in the [package design](docs/src/developers/design.md),
its architectural tests in the [guards](docs/src/developers/guards.md), and the form of
docstrings, pages, symbols and tests in the [conventions](docs/src/developers/conventions.md).

## Structure of a change

Each feature is placed in the existing structure. In the engine, a problem is computed by a
formulation on a backend. In the data model, the description of a cable is resolved from its
declaration, and its equivalents are computed from that description. New formulas compose with
the formulas of their family, as the formulas of a pipe-type cable are added to those of the
internal impedance. An expression that the package already computes is used again. One concept
is computed in one way and in one place.

When a feature does not fit, the structure is changed. A helper, a flag, a special case or a
second path to the same result is the mark of a structure that did not change, and the
structure before and after the change is then shown in the pull request. Code is written for
the features that use it. A structure that a foreseeable feature extends by a new method is
preferred to one that the feature would rebuild.

Variation is expressed by dispatch on types and by the namespaces of the modules. Where a
choice depends on `isa`, on `nothing` given as an argument, on a symbol that stands for a
quantity or on a counter, a method is missing. `nothing` returned by a computation without a
result is a result. A keyword is taken by one method and passed to the positional method that
dispatches. An option belongs to the object that makes the approximation it controls, as the
harmonic order belongs to the formulas computed at an order. A numerical limit is a cap, such
as `max_evals`.

A private function is written where its name states a concept of the physics and its arguments
are the symbols of its equation, or where it is one self-contained step of a long workflow. The
number of its callers does not decide. Small preparations stay inline.

Until version 1.0, a renamed or removed function is renamed or removed everywhere, with its
sibling names, and the old name is not kept as an alias.

## Names

Each name of the package is one concept, recorded with its meaning in
`test/architecture/names.toml`. Before a name is added, these questions are answered in order:

1. Is the concept a function of Julia or of a dependency? Then the change is a method of that
   function, where its own meaning holds for the type, such as `Base.convert` of a material or
   an earth model to another number type.
2. Is the concept a function of the package? Then the change is a method of it, where its
   meaning holds: `validate` checks an input and returns it or throws, `resolve` gives a
   declared part its geometry, `compute` runs one computation.
3. Does the equation have a symbol? Then the symbol is the name: `Γ`, `κ`, `Λ`.
4. Otherwise the term of the cable and electromagnetic literature is proposed, such as `gmr` or
   `Offset`, with its meaning, in the pull request. The maintainers confirm it.

A name is the word of the domain for the thing, as a cable engineer would say it. Generic
words, such as `data`, `info`, `state`, `role`, `record` or `handler`, are not names. In a
printed display, a quantity is written with its Greek letter, and a typed keyword is a word,
except `Γ`. A tolerance or a limit takes the form of other Julia packages: `rtol`, `atol`,
`max_evals`. A function that modifies its argument ends in `!`. A formula of the literature is
identified by its author and year, such as `:carson1926`.

## Inputs, warnings and errors

`validate` checks an input where it enters, and returns it or throws. Each check follows from
the physics or from the formula that consumes the input, so that no cable that can be built is
refused. The interval of validity of a formula is given by its method `domain`, and a problem
outside that interval is computed with a warning. A result that is not physical, such as a
negative equivalent resistivity, is computed with a warning for the user to interpret. The
numerical controls set how far a computation runs, and a target that it did not reach is
reported.

The physical model is not simplified silently. A formula that cannot treat an input throws an
error that states what the formula treats, and an option that the user sets is either applied
or refused.

A question on a refusal, a default or a design is settled on a cable that is built in practice,
such as one of the systems in `test/references/`.

## Numbers and performance

A type is parametric in its number type under `Real`, so that a computation runs with
`Float64`, Measurements, ForwardDiff and IntervalArithmetic numbers. Physical quantities are
promoted to at least `Float64`, and counts and orders stay integers. An operation is
implemented by the fastest method for `Float64`, and another number type has its own method by
dispatch where that one does not apply to it, as for `factorize!`.

The quantities that do not depend on frequency are computed once, before the frequency loop.
The arrays of a computation are built once by `initialize_buffers`, and the frequency loop in
`Float64` does not allocate after its first call. A change keeps both properties and does not
degrade type inference. A computation that the user did not select, such as the modes, does not
add to the run time.

For a change that affects performance, the pull request contains the allocations, the inferred
types and the run times before and after, on the reference systems, and whether the cost
applies to every computation or only to the difficult cases. A run time measured on a loaded
machine is not evidence.

A dependency that makes a computation faster and is stable is welcome. A method that the
package needs from a dependency, for a type of that dependency, is contributed to the
dependency.

## Physics and validation

A formula is taken from its publication. Its equations, with the symbols of the code, and its
reference are given in its docstring. The equations are derived again from the source, and a
formula of the literature is evaluated under the assumptions of its authors. A generalization
of a published formula is stated in the docstring.

The propagation constant and the entries of `Z` and `Y` are validated against the
finite-element results of the same system, over frequency. A new formula or a new construction
is accompanied by a reference system in `test/references/` that exercises it, and its
deviations from the finite-element results are given in the pull request. A deviation that the
two models explain is recorded with that explanation in the reference results, and it is not a
reason for a limit or a warning on the formula. The finite-element results come from the field
solve alone, and no analytical line parameter enters it.

A correction is made where it is proven, for overhead, underground and mixed systems and for
every construction that the data model declares, even when it moves the reference results.
These are then computed again in the same pull request.

In the finite-element extension, each native expression and each constitutive law is written
once in the GetDP library under `ext/LineCableModelsGmshExt/getdp/`. From Julia, the data of
the model are written: its numbers and lists, the name of the law of each material group and
the physical groups of the geometry. A change of the mesh or of the solver rests on the
documentation of Gmsh and GetDP and is checked on the reference systems. The files of a
computation are written under `.linecablemodels/` in the working directory.

## Tests

A test calls feature code and checks a result of the physics or an invariant of the code, as
the [conventions](docs/src/developers/conventions.md) describe. Where a test checks the form of
an earlier design instead, it is changed in the pull request that improves the design, with the
reason. A test is not loosened to make a change pass. The version or the wiring of an external
program belongs to the package that provides it, and the text of a page is not a test result.

When an architectural test reports, it prints the failure that its form causes and what is
asked of the change. The change removes that failure. Where the test checks a form rather than
its stated failure, the argument is given in the pull request, and the maintainers decide.

The checks are scaled to the change. During the work, the test files of the modules that the
change touches are run. Before a pull request, the whole suite is run. The finite-element tests
are run when a change modifies the geometry, the mesh or the material laws of the field solve.

## Documentation

The documentation states what the package is and computes. Accuracies, errors and run times are
not typed as numbers in a page, which refers to the reference results instead. An example is
written with the public interface: a cable is declared with its datasheet dimensions through
the builders and the macros, and a comparison of formulas or of parameters is written with
`map`. The reason for a line of code that is not obvious is stated in a comment.

The pages and the docstrings follow the [conventions](docs/src/developers/conventions.md), and
the prose checks of `.github/prose/` pass on every maintained file.

## Checklists

Each checklist below is copied into the description of a pull request of its kind.

A formula:

- [ ] A file of its own in the folder of its family, with `defaults`, `domain` where it has
      bounds, and its physics methods
- [ ] Its identifier in `FORMULAS` and in `test/architecture/names.toml`
- [ ] A docstring with its equations, the symbols of the code and its reference, derived again
      from the source
- [ ] A reference system that exercises it, and its deviations from the finite-element results
- [ ] The frequency loop in `Float64` still free of allocations

A cable construction:

- [ ] A builder or a primitive of the data model, with its methods of the geometric functions
- [ ] Its equivalent for the coaxial formulation, with the conserved quantities stated
- [ ] A reference system in `test/references/`, computed by both formulations
- [ ] An example in the cable gallery

A backend:

- [ ] A singleton type with its methods of `defaults` and `compute`, and the formulations it
      computes
- [ ] Its results on the reference systems, compared with those of the other backends
- [ ] The problem, the formulation types and the result unchanged

## Environment and checks

Use Julia 1.12. Clone the repository and run the tests from the package directory:

```julia
using Pkg
Pkg.test()
```

Set `LINECABLEMODELS_FEM=true` to run the finite-element tests instead of the others. They
download GetDP on first use. Build the documentation with `julia --project=docs docs/make.jl`.

Before a pull request:

- `Pkg.test()` passes, with every architectural test of `test/architecture/` at zero.
- The formatter leaves the tree unchanged: `using JuliaFormatter; format(".")`, in the SciML
  style that `.JuliaFormatter.toml` sets.
- Vale and cspell pass, as `.github/prose/files.sh` lists the files.
- The commit messages pass gitlint: `type(scope): description`, an imperative subject in
  lowercase of at most 72 characters. Install it and its hook once per clone with `uv tool
  install gitlint-core` and `gitlint install-hook`.

## AI tools

The use of AI tools to write code and text is acceptable. A contribution written with them is
judged by the requirements of this page, and its author answers for each line of it. A generic
name, a helper in place of a change of structure, a test written to pass, a check of an
impossible case or an empty sentence is refused, whatever produced it.

## Pull requests

A pull request makes one change. A defect or a feature found on the way is opened as an issue.
The description contains what the change adds and why, and the code that a user writes before
and after it when the public interface changes. It lists the names that the change introduces,
with their meanings, the measurements it rests on and the references of the physics it
implements.

Continuous integration runs the suite on Linux, macOS and Windows and uploads the coverage to
Codecov. The coverage of `src/` and `ext/` stays at 95 % or above on every pull request. The
finite-element tests run on pull requests that are not drafts and that change the package or
the reference systems. The prose checks run on the sources and on the built documentation. The
maintainers merge.

This project follows the [code of conduct](CODE_OF_CONDUCT.md).
