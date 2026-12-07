# Guards

The tests of `test/architecture/` guard the code against antipatterns. They read the package
itself: its sources, its method tables and the declarations of its types. Each test is a
function of the module `Guards`, in `test/architecture/guards.jl`, and it is called a guard
here. A guard returns what it found, by key, with a count.
`test/architecture/architecture.jl` requires an empty result of each guard on the package.
It also applies each guard to a planted probe, on which the guard must report.

The docstring of a guard is its description, and the docstrings are shown below. A guard
that reports prints the same description in the log of the test run.

## Parts of a description

- **Measures** is what the code of the guard reads. It is a spelling in the sources, or a
  fact that Julia reports of the loaded package, such as a declared type or a method.
- **Failure it prevents** is the reason why the guard reads that form, with a case of the
  package.
- **Exemptions** are what the guard skips, as its code skips it.
- **Response to a hit** is what the author of the change does next.

A hit means that the form is in the code. Whether the failure is there is found out by the
steps of the response to a hit. After a change made only to pass a guard, the failure
remains, in a form that the guard does not read. Where the form is in the code without the
failure, the code is left as it is and the hit is brought to the maintainers.

## Register and lexicon

`test/architecture/names.toml` is the one record of every name the package defines. It has
two halves.

The lexicon contains the sanctioned terms, globally and per module, each with one role:
verb, noun, qualifier, symbol or preposition. It also contains the rejected words, each with
its replacement: `check` is `validate`, `get` is the name of the quantity, `data` is the
name of what it stores.

The register contains, per module and per extension, every function, type and constant the
module defines, as public or private, each with its meaning. The identifiers of the families
are listed with a one-line reference each. The lists `lifts` contain the functions that lift
a value to a type with a `Val`.

```toml
[register."Engine.EarthReturn".formulas]
martins2026 = "the circumferentially averaged earth return of air, earth and mixed systems ..."
```

A name and a term are added to the file in the change that introduces them, with the
maintainers' confirmation. A name is removed with its definition. The guards
`naming rule`, `register`, `Val tags` and `formula registry` read the file. The
requirements of each on a name are stated in its description.

## Descriptions

```@autodocs
Modules = [Guards]
Order = [:function]
```
