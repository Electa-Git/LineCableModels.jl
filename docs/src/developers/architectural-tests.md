# Architectural tests

The tests of `test/architecture/` read the package itself: its sources, its method tables
and the declarations of its types. Each test is a function of the module `Guards`, in
`test/architecture/guards.jl`, and this page calls it a guard. A guard returns what it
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

## Guards

```@autodocs
Modules = [Guards]
Order = [:function]
```
