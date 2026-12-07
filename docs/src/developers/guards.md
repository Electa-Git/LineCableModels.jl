# Guards

The tests of `test/architecture/` guard the code against antipatterns. They read the package
itself: its sources, its method tables and the declarations of its types. Each test is a
function of the module `Guards`, in `test/architecture/guards.jl`, and this page calls it a
guard. A guard returns what it
found, by key, with a count. `test/architecture/architecture.jl` requires an empty result
of each guard on the package. It also applies each guard to a planted probe, which proves
that the guard reports.

The docstring of a guard is its description, and this page shows the docstrings. A guard
that reports prints the same description in the log of the test run.

## Parts of a description

- **Measures** states what the code of the guard reads. It reads a spelling in the
  sources, or a fact that Julia reports of the loaded package, such as a declared type or
  a method.
- **Failure it prevents** states why the guard reads that form, with a case of the package.
- **Exemptions** lists what the guard skips, as its code skips it.
- **Response to a hit** states what the author of the change does next.

A hit says that the form is in the code. It does not say that the failure is there: the
last part of the description says how to find out. Code that changes only to pass a guard
keeps the failure in a form that the guard does not read. Where the form is in the code
without the failure, the code stays as it is and the hit is brought to the maintainers.

## Register and lexicon

`test/architecture/names.toml` is the one record of every name the package defines. It has
two halves.

The lexicon lists the sanctioned terms, globally and per module, each with one role: verb,
noun, qualifier, symbol or preposition. It also lists the rejected words, each with its
replacement: `check` is `validate`, `get` is the name of the quantity, `data` is the name of
what it stores.

The register lists, per module and per extension, every function, type and constant the
module defines, as public or private, each with its meaning. The families list their
identifiers with a one-line reference each. The lists `lifts` mark the functions that lift a
value to a type with a `Val`.

```toml
[register."Engine.EarthReturn".formulas]
martins2026 = "the circumferentially averaged earth return of air, earth and mixed systems ..."
```

A name and a term are added to the file in the change that introduces them, with the
maintainers' confirmation. A name is removed with its definition. The guards
`naming rule`, `register`, `Val tags` and `formula registry` read the file, and their
descriptions state what each requires of a name.

## Descriptions

```@autodocs
Modules = [Guards]
Order = [:function]
```
