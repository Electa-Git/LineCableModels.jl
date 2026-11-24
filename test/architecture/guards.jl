# Each guard takes its inputs as arguments and returns its violations, keyed, with a count.
# `architecture.jl` applies it to the package and, as negative controls, to the probe
# packages under `probes/`.
module Guards

using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports,
                       check_all_explicit_imports_via_owners,
                       check_all_explicit_imports_are_public,
                       check_all_qualified_accesses_via_owners,
                       check_all_qualified_accesses_are_public,
                       check_no_self_qualified_accesses
using TOML: TOML
using JuliaSyntax: JuliaSyntax, SyntaxNode, @K_str, kind, children, numchildren, is_leaf,
                   is_prefix_call

# The module layout, in load order. Engine's children take Engine's position.
const ORDER = (:Commons, :Materials, :Earth, :BaseGeometry, :DataModel, :Engine)
# Base and the standard libraries whose exported names share a user's scope with the names
# that the root module exports.
const DEPENDENCIES = (Base,)
# The home of Commons, the one module that defines `*Buffers` types.
const COMMONS_DIRECTORY = "src/commons"
const RESERVED_VERB = r"^_*(validate|check|require|assert|verify|ensure)_"
const COMMONS = :Commons
const COMMONS_TESTS = "test/commons"
# Each reserving name maps to its home and to the definition names it reserves outside that
# home. The physical constants and the matrix reductions enter it with their definitions.
const VOCABULARY = Dict{Symbol, Pair{String, Regex}}(
    :ε₀ => "src/engine/constants" => r"(?i)^_*(\w+_)?(vacuum_permittivity|eps(ilon)?_?[0₀]|[εϵ]_?[0₀])$",
    :μ₀ => "src/engine/constants" => r"(?i)^_*(\w+_)?(vacuum_permeability|mu_?[0₀]|[μµ]_?[0₀])$",
    :transposition! => "src/engine/reductions" => r"transpos",
    :eliminate! => "src/engine/reductions" => r"kron")
const SHINGLE = 8
const CLONE_TOKENS = 30
const CLONE_SHARE = 0.75
const BODY_TOKENS = 90

# The core modules, the loaded extension modules and the repository
# directory that holds `src/` and `ext/`.
struct PackageTree
    root::Module
    core::Set{Module}
    extensions::Set{Module}
    modules::Set{Module}
    directory::String
end

function submodules(m::Module, found = Module[])
    push!(found, m)
    for name in names(m; all = true)
        isdefined(m, name) || continue
        value = getfield(m, name)
        value isa Module && value !== m && parentmodule(value) === m &&
            submodules(value, found)
    end
    return found
end

function PackageTree(root::Module, extensions, directory::AbstractString)
    core = Set(submodules(root))
    loaded = Set{Module}(Iterators.flatten(submodules(e) for e in extensions))
    return PackageTree(root, core, loaded, union(core, loaded), normpath(directory))
end

function is_descendant(m::Module, ancestor::Module)
    while true
        m === ancestor && return true
        parentmodule(m) === m && return false
        m = parentmodule(m)
    end
end

# For the root module, a descendant does not count as its own.
function within(m, owner::Module, root::Module)
    m isa Module && (m === owner || (owner !== root && is_descendant(m, owner)))
end

function module_name(tree::PackageTree, m::Module)
    m === tree.root && return string(nameof(m))
    path, prefix = fullname(m), fullname(tree.root)
    length(path) > length(prefix) && path[1:length(prefix)] == prefix &&
        return join(path[(length(prefix) + 1):end], ".")
    return join(path, ".")
end

# `normpath` gives both paths the separator of the system, so a home written with `/` also
# matches on Windows.
inside(path, directory) = startswith(normpath(path), normpath(joinpath(directory, "")))

# Methods generated in `boot.jl` and similar report a relative file.
function source_path(tree::PackageTree, file)
    path = string(file)
    isabspath(path) || return nothing
    path = normpath(path)
    return inside(path, tree.directory) ? relative(path, tree.directory) : nothing
end
function source_name(tree::PackageTree, m::Method)
    something(source_path(tree, m.file), string(m.file))
end

function package_methods(tree::PackageTree)
    found = Method[]
    Base.visit(Core.methodtable) do m
        m.module in tree.modules && push!(found, m)
    end
    return found
end

function source_files(directory::AbstractString)
    files = String[]
    for base in ("src", "ext")
        append!(files, filter(endswith(".jl"), repository_files(joinpath(directory, base))))
    end
    return sort!(files)
end

# A path relative to `directory`, with `/` separators on every platform.
relative(path, directory) = join(splitpath(relpath(path, directory)), "/")

# The files under `directory` that belong to the checkout: the files git tracks and the
# new files it would add, never ignored ones such as local captures under
# `test/fixtures/`. A local run and CI then read the same files. Outside a git work tree,
# every file under `directory`.
function repository_files(directory)
    isdir(directory) || return String[]
    listing = IOBuffer()
    command = `git -C $directory ls-files --cached --others --exclude-standard -z`
    if success(pipeline(command; stdout = listing, stderr = devnull))
        names = split(String(take!(listing)), '\0'; keepempty = false)
        return sort!(filter(isfile, [joinpath(directory, name) for name in names]))
    end
    return sort!([joinpath(path, name) for (path, _, names) in walkdir(directory)
                  for name in names])
end

count!(found, key) = (found[key] = get(found, key, 0) + 1; found)

type_owner(T) = (T = Base.unwrap_unionall(T); T isa DataType ? parentmodule(T) : nothing)
value_owner(value::Module) = value
value_owner(value::Function) = parentmodule(typeof(value))
value_owner(value::Type) = type_owner(value)
value_owner(_) = nothing

# A constructor belongs to the owner of the constructed type.
function function_owner(m::Method)
    F = Base.unwrap_unionall(m.sig).parameters[1]
    F isa TypeVar && (F = F.ub)
    F = Base.unwrap_unionall(F)
    F isa DataType || return nothing
    if F.name === Type.body.name
        T = F.parameters[1]
        return type_owner(T isa TypeVar ? T.ub : T)
    end
    return parentmodule(F)
end

function mentioned!(found::Base.IdSet{DataType}, @nospecialize(type))
    if type isa TypeVar
        mentioned!(found, type.lb)
        mentioned!(found, type.ub)
    elseif type isa UnionAll
        mentioned!(found, type.var)
        mentioned!(found, type.body)
    elseif type isa Union
        mentioned!(found, type.a)
        mentioned!(found, type.b)
    elseif type isa Core.TypeofVararg
        isdefined(type, :T) && mentioned!(found, type.T)
    elseif type isa DataType && type ∉ found
        push!(found, type)
        for p in type.parameters
            mentioned!(found, p)
        end
    end
    return found
end

"""
    ownership(methods, tree)

Ownership: the methods that a core module adds to a function of another module of the
package.

# Measures

Each method in `methods` of the root module or of a submodule, on a function of another
module of the package or of a loaded extension. A function belongs to the module that first
defines it, and a constructor to the module of its type. The key is
`"<module> | <owner>.<function> | <file>"`, and the count is the number of such methods in
the file.

The guard reads every type in the signature, at any depth. Such a type is an argument type,
a parameter such as `Local` in `Vector{Local}`, a member of a `Union` or the bound of a type
variable. The guard reports the method when none of these types belongs to the module of
the method or to a module inside it. For the root module, a type of a submodule is not its
own.

The guard does not read which module defines a constructor. A constructor of the type of
another module passes in any module whose type it takes as an argument.

# Failure it prevents

A method on a function of another module, for types that its own module does not define,
changes that function from outside. A call in the module of the function then runs code
that a reader of that module does not see. `area(circle::Circle)` in
`src/datamodel/geometry.jl` is a method of the `area` of BaseGeometry on the `Circle` of
DataModel.

# Exemptions

- A method of an extension module.
- A method whose name starts with `#`, such as an anonymous function or the body of a
  function with keywords. The guard counts the positional method of such a function alone.
- A method of a function of Base, of Core or of another package, such as `Base.show` on a
  type of another module of the package.
- A method of a function of its own module or of a module inside it. The root module is not
  exempt for the functions of its submodules.

# A hit asks

Find the function that the method extends and the types that the method serves.

- A type of its own module, or of a module inside it, that the signature does not mention:
  write that type in the signature. The same repair applies to a constructor.
- Types of other modules or of Julia alone: bring the hit to the maintainers. Where such a
  method belongs is theirs to decide.
"""
function ownership(methods, tree::PackageTree)
    found = Dict{String, Int}()
    for m in methods
        M = m.module
        M in tree.core || continue
        startswith(string(m.name), "#") && continue
        F = function_owner(m)
        (F isa Module && F in tree.modules) || continue
        within(F, M, tree.root) && continue
        types = Base.IdSet{DataType}()
        foreach(p -> mentioned!(types, p), Base.unwrap_unionall(m.sig).parameters[2:end])
        any(T -> within(parentmodule(T), M, tree.root), types) && continue
        count!(found,
            string(module_name(tree, M), " | ", module_name(tree, F), ".",
                m.name, " | ", source_name(tree, m)))
    end
    return found
end

# Each directory holding a module's `<ModuleName>.jl` is that module's home.
function home_directories(tree::PackageTree)
    files = source_files(tree.directory)
    homes = Dict{String, Vector{Module}}()
    for M in tree.modules
        name = string(nameof(M))
        declaration = Regex("(?m)^\\s*(?:bare)?module\\s+" * name * "\\b")
        candidates = filter(files) do file
            basename(file) == name * ".jl" && occursin(declaration, read(file, String))
        end
        # A module declared inline in another file has no home of its own.
        isempty(candidates) && continue
        length(candidates) == 1 ||
            error("Ambiguous home directory for $M: $(join(candidates, ", "))")
        push!(get!(homes, dirname(only(candidates)), Module[]), M)
    end
    return homes
end

function nearest_home(homes, file)
    nearest = nothing
    for directory in keys(homes)
        inside(file, directory) || continue
        (nearest === nothing || length(directory) > length(nearest)) &&
            (nearest = directory)
    end
    return nearest
end

"""
    placement(methods, tree, homes)

Placement: the file of each method in `methods`, against the home directories of the
modules of `tree`.

# Measures

`homes` maps each home to its modules, as `home_directories` builds it. The home of a module
is the directory of its file `<Module>.jl` under `src/` or `ext/`, a file that declares
`module <Module>`. The nearest home of a file is the deepest home that contains it.

The guard reads each method of a core module or of a loaded extension whose file lies in the
checkout. It reports a method of a core module in a file under `ext/`. It also reports a
method whose file has no home around it. A method whose nearest home belongs to neither its
module nor an ancestor counts as well. The key is `"<file> | <module>"`, and the count is
the number of methods.

The guard reads methods and not files, so a file of constants or abstract types alone passes
wherever it lies. A file of a struct counts through the constructors of the struct, and a
macro is a method. A file in the home of an ancestor passes, such as a file of DataModel
directly under `src/`, the home of the root module.

# Failure it prevents

A method outside the home of its module lies in the directory of another module, and a
reader takes it for code of that module. A core method in a file under `ext/` loads with the
core, and a reader takes it for code of an extension. The Gmsh extension includes `mesh.jl`
and `model.jl` from `ext/LineCableModelsGmshExt/`, the home of its
`LineCableModelsGmshExt.jl`.

# Exemptions

- A method whose file is a relative path or lies outside the checkout, such as a method that
  Julia generates in `boot.jl`.
- A method of a module declared inside the file of another module. Such a module has no
  home, and its methods pass in the home of an ancestor.
- A file in a directory below the home of its module, such as
  `src/engine/reductions/reductions.jl` of Engine.

# A hit asks

Find the module of the method and the home of that module.

- A file of the module outside its home: move the file under the home of its module.
- A core method in a file under `ext/`: move the file under the home of its module.

Do not move the file into the home of an ancestor. This guard passes it there, and it is
still outside the home of its module. Bring the hit to the maintainers when the code of the
file belongs to a module other than the one that includes it.
"""
function placement(methods, tree::PackageTree, homes)
    found = Dict{String, Int}()
    extensions = joinpath(tree.directory, "ext")
    for m in methods
        M = m.module
        path = source_path(tree, m.file)
        path === nothing && continue
        file = normpath(string(m.file))
        misplaced = M in tree.core && inside(file, extensions)
        nearest = nearest_home(homes, file)
        misplaced |= nearest === nothing ||
                     !any(owner -> is_descendant(M, owner), homes[nearest])
        misplaced && count!(found, string(path, " | ", module_name(tree, M)))
    end
    return found
end

function layer(tree::PackageTree, order, m::Module)
    m === tree.root && return nothing
    while parentmodule(m) !== tree.root
        parentmodule(m) === m && return nothing
        m = parentmodule(m)
    end
    index = findfirst(==(nameof(m)), order)
    index === nothing && error("Module $m is missing from the declared module order")
    return index
end

function lowered_code(m::Method)
    isdefined(m, :source) && m.source !== nothing &&
        !isdefined(m, :generator) ? Base.uncompressed_ir(m).code : nothing
end

# Every value that a lowered body names through a global reference or a
# `getproperty(module, :name)` chain of SSA values.
function referenced_values(code)
    resolved = Dict{Int, Any}()
    found = Any[]
    resolve(x::GlobalRef) = isdefined(x.mod, x.name) ? getglobal(x.mod, x.name) : nothing
    resolve(x::Core.SSAValue) = get(resolved, x.id, nothing)
    resolve(_) = nothing
    function references!(x)
        if x isa GlobalRef
            value = resolve(x)
            value === nothing || push!(found, value)
        elseif x isa Expr
            foreach(references!, x.args)
        end
    end
    for (i, statement) in enumerate(code)
        references!(statement)
        value = statement isa GlobalRef ? resolve(statement) : nothing
        if statement isa Expr && statement.head === :call && length(statement.args) == 3 &&
           resolve(statement.args[1]) === getproperty &&
           statement.args[3] isa QuoteNode
            parent = resolve(statement.args[2])
            name = statement.args[3].value
            parent isa Module && name isa Symbol && isdefined(parent, name) &&
                (value = getglobal(parent, name))
            value === nothing || push!(found, value)
        end
        value === nothing || (resolved[i] = value)
    end
    return found
end

"""
    direction(methods, tree, order)

Direction: the references of the method bodies of each core submodule to the modules after
it in `order`.

# Measures

Each method in `methods` of a submodule of the root module, at any depth. A submodule takes
the position in `order` of its ancestor below the root module, so a child of Engine takes
the position of Engine.

The guard reads the lowered code of the method. Each global name of the body counts, and so
does each chain `Module.name` of such a name. A module, a function or a type belongs to its
owner. The guard reports the method when that owner is a core module in a later position.
The key is `"<module> -> <owner> | <file>"`, and the count is the number of methods of the
file that reference that owner.

In the first assertion of the testset, `architecture.jl` also checks that `ORDER` lists
each submodule directly under the root module. A submodule that `order` does not list stops
the guard with an error.

The guard reads method bodies alone. It does not read a type in a signature, a field type,
a supertype or an `import`. Nor does it read a constant that the body names without its
module, such as a number imported with `using`. A constant written `Module.name` counts
through its module.

# Failure it prevents

A body that references a later module makes an earlier module depend on code that loads
after it. A test of the earlier module then needs the later one, and the order of the
modules no longer says which module depends on which. `support(circle::Circle)` in
`src/datamodel/geometry.jl` calls `distance`, which DataModel imports from BaseGeometry, an
earlier module.

# Exemptions

- The methods of the root module and of the extensions.
- A method without lowered code, such as a generated function.
- A reference to the root module, or to a function or a type of the root module. The root
  module has no position in `order`.
- A reference to an ancestor, a descendant or another child of Engine, which share one
  position.

# A hit asks

Find the method in the file of the key, and the name of the later module that its body
uses. Bring the hit to the maintainers with the method and that name. Whether the method
belongs to the later module, or the concept to an earlier one, is theirs to decide.

Do not move the reference into a signature, a field type or a constant imported by name,
which this guard does not read. The earlier module still depends on the later one there.
"""
function direction(methods, tree::PackageTree, order)
    found = Dict{String, Int}()
    for m in methods
        M = m.module
        M in tree.core || continue
        L = layer(tree, order, M)
        L === nothing && continue
        code = lowered_code(m)
        code === nothing && continue
        targets = Set{Module}()
        for value in referenced_values(code)
            owner = value_owner(value)
            (owner isa Module && owner in tree.core) || continue
            target = layer(tree, order, owner)
            target !== nothing && target > L && push!(targets, owner)
        end
        for owner in targets
            count!(found,
                string(module_name(tree, M), " -> ", module_name(tree, owner),
                    " | ", source_name(tree, m)))
        end
    end
    return found
end

"""
    shared_names(tree)

Names: the functions and types of different modules of the package under one name.

# Measures

Each module of `tree`, core or a loaded extension, and each name that the module binds to a
function or a type that it defines. A macro counts under its name with `@`. The guard
reports a name that more than one module defines, under the key `"<name>"`, and the count is
the number of those modules. A function of one module and a type of another under one name
count as well.

The guard reads names and their modules, not meanings. One function with methods in several
modules is one name, and the guard does not read whether every method applies it in the
same way. Constants are outside the guard, and so is a `Union` that a constant binds.

# Failure it prevents

A function of one module and a function of another under one spelling are two functions. A
call of one never runs a method of the other, and the name has two meanings. Materials,
Earth, BaseGeometry and DataModel import `validate` from Commons and add their methods to
it, as `validate(layer::EarthLayer)` in `src/earth/Earth.jl`.

# Exemptions

- `eval` and `include`, which Julia defines in each module, a name that starts with `#`,
  and the name of the module itself.
- A name that a module imports. It counts for the module that defines it alone.
- Types that each descend from one abstract type that Commons defines. The type `Formula` of
  each formula family descends from `AbstractFormulation` of Commons.

# A hit asks

Find what each function or type under the name means.

- Functions with one meaning that every method applies in the same way: make them methods
  of the function of the owner of the concept. Move the concept to its namespace, or
  dispatch on its subject.
- Types that specialize one concept: make each a subtype of the abstract type that Commons
  defines for that concept.
- Functions or types with two meanings: bring the hit to the maintainers. A name is theirs
  to give.

Do not give one of the two a synonym to pass this guard: the concept then has two names.
Bring the hit to the maintainers when Commons does not define an abstract type for the
concept.
"""
function shared_names(tree::PackageTree)
    owners = Dict{Symbol, Vector{Module}}()
    values = Dict{Symbol, Vector{Any}}()
    for M in tree.modules, name in names(M; all = true)

        (startswith(string(name), "#") || name in (:eval, :include) ||
         name === nameof(M)) && continue
        isdefined(M, name) || continue
        value = getfield(M, name)
        (value isa Function || value isa Type) && value_owner(value) === M || continue
        push!(get!(owners, name, Module[]), M)
        push!(get!(values, name, Any[]), value)
    end
    C = commons_module(tree)
    return Dict{String, Int}(string(name) => length(modules)
    for (name, modules) in owners
    if length(modules) > 1 && !family(values[name], tree, C))
end

# Whether all `values` are types that descend from one abstract type that Commons owns.
function family(values, tree::PackageTree, C)
    C === nothing && return false
    all(value -> value isa Type, values) || return false
    function ancestors(value)
        found = Any[]
        S = supertype(Base.unwrap_unionall(value))
        while S !== Any
            within(S.name.module, C, tree.root) && push!(found, S.name.wrapper)
            S = supertype(S)
        end
        return found
    end
    return !isempty(intersect(map(ancestors, values)...))
end

"""
    shadowing(tree, dependencies)

Shadowing: the names that the root module exports for an object of the package, against
the exports of `dependencies`.

# Measures

Each name that the root module of `tree` exports and binds to a function or a type of a
module of the package. The guard reports the name for each module of `dependencies` that
exports it for another object. The key is `"<owner>.<name> -> <dependency>"`, with the
module of the object, as in `"Consumer.filter -> Base"`. The count is 1.

`architecture.jl` passes `DEPENDENCIES`, which lists Base alone. The guard does not read
the exports of a standard library such as LinearAlgebra, nor those of the packages that
load an extension. It does not read a constant either, such as a `pi` that the root module
exports.

# Failure it prevents

After `using LineCableModels`, a name that the package and Base export for two objects
resolves to neither. Each use of the name without its module then throws an `UndefVarError`,
for the function of Base as for the function of the package. The data model gives the
`map` of Base a method for its circle, `Base.map(f, circle::Circle)` in
`src/datamodel/geometry.jl`, and so `map` names one object.

# Exemptions

- A name that the root module declares public and does not export.
- A name that a submodule exports and the root module does not.
- An exported name of an object of Base or of another package, such as a function of Base
  that the package extends.

# A hit asks

Find what the function or the type of the package does under that name.

- A function of the package that does for its types what the function of Base does: make it
  methods of the function of Base.
- A name with another meaning in the package: bring the hit to the maintainers. Whether the
  root module exports the name or only declares it public is theirs to decide, and so is the
  name.
"""
function shadowing(tree::PackageTree, dependencies)
    found = Dict{String, Int}()
    for name in names(tree.root)
        Base.isexported(tree.root, name) && isdefined(tree.root, name) || continue
        value = getfield(tree.root, name)
        value isa Function || value isa Type || continue
        owner = value_owner(value)
        (owner isa Module && owner in tree.modules) || continue
        for dependency in dependencies
            Base.isexported(dependency, name) && isdefined(dependency, name) &&
            getfield(dependency, name) !== value || continue
            found[string(module_name(tree, owner), ".", name, " -> ",
                nameof(dependency))] = 1
        end
    end
    return found
end

# The file that defines an extension module: `ext/<name>.jl` or `ext/<name>/<name>.jl`.
function extension_file(tree::PackageTree, extension::Module)
    only(filter(isfile,
        [joinpath(tree.directory, "ext", string(nameof(extension), ".jl")),
            joinpath(tree.directory, "ext", string(nameof(extension)),
                string(nameof(extension), ".jl"))]))
end

"""
    explicit_imports(tree, extensions)

Explicit imports: the names that the modules of the package import or write with a module
before them.

# Measures

The guard runs seven checks of ExplicitImports. Each runs on the root module of `tree` with
its submodules, from `src/<root module>.jl`, and on each module of `extensions`, from
`ext/<name>.jl` or `ext/<name>/<name>.jl`. Each reported name counts once, under the key
`"<check> | <module> | <name>"`, with the name of the module alone, as in
`"no_stale_explicit_imports | Consumer | public_value"`.

- `no_implicit_imports`: a name that a module uses through the `using` of a whole module,
  as `implicit_value` after `using ..Exporter`.
- `no_stale_explicit_imports`: a name that a module imports by name and does not use.
- `all_explicit_imports_via_owners`: a name imported by name from a module other than its
  owner.
- `all_explicit_imports_are_public`: a name imported by name from a module of the package
  that neither exports it nor declares it public.
- `all_qualified_accesses_via_owners`: a name written `Module.name` with a module other
  than its owner.
- `all_qualified_accesses_are_public`: a name written `Module.name` with a module of the
  package that neither exports it nor declares it public.
- `no_self_qualified_accesses`: a name that a module writes with its own name before it, as
  `Consumer.implicit` inside `Consumer`.

Each check reports only the first module that fails it, in the root module and its
submodules, and in each extension. A second module that fails the same check shows once the
first passes it. ExplicitImports cannot analyze a module that includes a computed path, and
such a module stops the guard with an error.

# Failure it prevents

A name taken through the `using` of a whole module, or through a module other than its
owner, depends on what that other module binds. When that module drops the binding, the
code that uses the name breaks, far from the change. A name that its owner does not declare
public can change with no notice to the modules that use it. DataModel imports `Contour`,
`area` and `distance` by name from BaseGeometry, their owner, in
`src/datamodel/DataModel.jl`.

# Exemptions

- The names of Base and Core that a module uses without an import. A name of a standard
  library counts, such as `norm` after `using LinearAlgebra`.
- In `all_explicit_imports_via_owners` and `all_qualified_accesses_via_owners`, a name taken
  from a module that exports it or declares it public, or from an ancestor of its owner.
  The checks of public names read the second.
- In `all_explicit_imports_are_public` and `all_qualified_accesses_are_public`, a name of
  Base, of a standard library or of another package. `using LinearAlgebra: BlasInt` passes.
- A loaded extension that is not in `extensions`. `architecture.jl` passes the extensions
  that the test run loads.

# A hit asks

Find the check, the module and the name of the key.

- `no_implicit_imports`: import the name by name from its owner, `using ..Owner: name`, or
  write it with its owner, `Owner.name`.
- `no_stale_explicit_imports`: remove the import.
- `all_explicit_imports_via_owners` or `all_qualified_accesses_via_owners`: import the name
  from its owner, or write it with its owner.
- `all_explicit_imports_are_public` or `all_qualified_accesses_are_public`: declare the name
  public in its owner, with `public`.
- `no_self_qualified_accesses`: write the name without the module before it.

Bring the hit to the maintainers when a public declaration does not fit the name: they
decide what a module makes public.
"""
function explicit_imports(tree::PackageTree, extensions)
    found = Dict{String, Int}()
    targets = [tree.root => joinpath(tree.directory, "src", string(nameof(tree.root), ".jl"))]
    append!(targets, [E => extension_file(tree, E) for E in extensions])
    package = (tree.root,)
    for (M, file) in targets
        checks = (
            "no_implicit_imports" => check_no_implicit_imports(
                M, file; skip = (
                    Base, Core), throw = false),
            "no_stale_explicit_imports" => check_no_stale_explicit_imports(M, file; throw = false),
            "all_explicit_imports_via_owners" => check_all_explicit_imports_via_owners(
                M, file;
                allow_internal_imports = false, throw = false),
            "all_explicit_imports_are_public" => check_all_explicit_imports_are_public(
                M, file; from = package,
                allow_internal_imports = false, throw = false),
            "all_qualified_accesses_via_owners" => check_all_qualified_accesses_via_owners(
                M, file;
                allow_internal_accesses = false, throw = false),
            "all_qualified_accesses_are_public" => check_all_qualified_accesses_are_public(
                M, file; from = package,
                allow_internal_accesses = false, throw = false),
            "no_self_qualified_accesses" => check_no_self_qualified_accesses(M, file; throw = false))
        for (check, exception) in checks
            exception === nothing && continue
            # A check exception stores its module, then its rows.
            for row in getfield(exception, 2)
                found[string(check, " | ", nameof(exception.mod), " | ", row.name)] = 1
            end
        end
    end
    return found
end

# Source spelling only. No binding is resolved.
function syntax_name(node)
    kind(node) in (K"Identifier", K"MacroName") && return (node.val,)
    if kind(node) == K"." && numchildren(node) == 2
        member = node[2]
        kind(member) == K"quote" && numchildren(member) == 1 && (member = member[1])
        left, right = syntax_name(node[1]), syntax_name(member)
        !isempty(left) && length(right) == 1 && return (left..., right...)
    end
    return ()
end

# Calls `f` on every node. A `false` result skips the children of that node.
function visit(f, node)
    f(node) === false && return
    is_leaf(node) || foreach(child -> visit(f, child), children(node))
    return
end

parse_source(file) = JuliaSyntax.parseall(SyntaxNode, read(file, String); filename = file)
last_child(node) = children(node)[end]

# The call of a method definition, without `where` and return annotations.
function signature_call(node)
    kind(node) == K"function" && numchildren(node) == 2 || return nothing
    signature = node[1]
    while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
        signature = signature[1]
    end
    return kind(signature) == K"call" && is_prefix_call(signature) ? signature : nothing
end

function definition_name(node)
    kind(node) == K"function" || return nothing
    call = signature_call(node)
    head = call !== nothing ? call[1] : numchildren(node) == 1 ? node[1] : nothing
    head === nothing && return nothing
    name = syntax_name(head)
    return isempty(name) ? nothing : last(name)
end

function first_argument(call)
    arguments = [a for a in children(call)[2:end] if kind(a) != K"parameters"]
    isempty(arguments) && return nothing
    argument = arguments[1]
    kind(argument) == K"=" && numchildren(argument) == 2 && (argument = argument[1])
    kind(argument) == K"::" && numchildren(argument) == 2 && (argument = argument[1])
    return kind(argument) == K"Identifier" ? argument.val : nothing
end

const THROWS = ((:throw,), (:rethrow,), (:error,), (:Base, :throw), (:Core, :throw),
    (:Base, :rethrow), (:Base, :error))

# Whether an expression in tail position yields `name` or throws.
function returns_subject(node, name)
    k = kind(node)
    k == K"Identifier" && return node.val === name
    k in (K"block", K"let", K"parens") &&
        return numchildren(node) > 0 && returns_subject(last_child(node), name)
    k == K"return" && return numchildren(node) == 1 && returns_subject(node[1], name)
    k in (K"if", K"elseif", K"?") && return numchildren(node) == 3 &&
           returns_subject(node[2], name) && returns_subject(node[3], name)
    if k == K"try"
        clauses = Dict(kind(c) => c for c in children(node)[2:end])
        value = haskey(clauses, K"else") ? last_child(clauses[K"else"]) : node[1]
        return returns_subject(value, name) && (!haskey(clauses, K"catch") ||
                returns_subject(last_child(clauses[K"catch"]), name))
    end
    return k == K"call" && is_prefix_call(node) && syntax_name(node[1]) in THROWS
end

# Every `return` of this method, outside nested functions and quotations.
function early_returns_subject(node, name)
    is_leaf(node) && return true
    for child in children(node)
        kind(child) in (K"function", K"->", K"do", K"macro", K"quote") && continue
        kind(child) == K"return" && !returns_subject(child, name) && return false
        early_returns_subject(child, name) || return false
    end
    return true
end

# The occurrences of `name` that a body returns: its tail values and the values of
# its `return` statements outside nested functions.
function returned!(found, node, name)
    k = kind(node)
    if k == K"Identifier"
        node.val === name && push!(found, node)
    elseif k in (K"block", K"let", K"parens")
        numchildren(node) > 0 && returned!(found, last_child(node), name)
    elseif k == K"return"
        numchildren(node) == 1 && returned!(found, node[1], name)
    elseif k in (K"if", K"elseif", K"?")
        foreach(child -> returned!(found, child, name), children(node)[2:end])
    elseif k == K"try"
        foreach(child -> returned!(found, child, name), children(node))
    end
    return found
end

function early_returned!(found, node, name)
    is_leaf(node) && return found
    for child in children(node)
        kind(child) in (K"function", K"->", K"do", K"macro", K"quote") && continue
        kind(child) == K"return" && returned!(found, child, name)
        early_returned!(found, child, name)
    end
    return found
end

# Whether a body uses `name` other than by returning it. A body that only returns
# `name` is an identity method: its consumer does not restrict the subject.
function uses_subject(body, name)
    kind(body) == K"Identifier" && return true
    kind(body) == K"block" && numchildren(body) == 1 &&
        kind(body[1]) in (K"Identifier", K"return") && return true
    found = early_returned!(returned!(Base.IdSet{SyntaxNode}(), body, name), body, name)
    used = false
    visit(body) do node
        kind(node) == K"Identifier" && node.val === name && node ∉ found && (used = true)
        return !used
    end
    return used
end

function validate_returns_subject(node)
    name = first_argument(signature_call(node))
    name === nothing && return false
    body = node[2]
    return returns_subject(body, name) && early_returns_subject(body, name) &&
           uses_subject(body, name)
end

"""
    validate_returns(files, directory)

`validate` returns its subject: the value that each method of `validate` in `files` returns.

# Measures

Each definition of a method named `validate`, short or long, qualified or not. The count
of the methods that fail goes under the key `"<file>"`. The guard reads the spelling of
the source and resolves no binding. A method passes when it meets these four conditions.

- Its first positional argument has a name: the subject. A default value does not hide
  the name, and a keyword argument is not positional.
- Its body ends in the subject, or in a call of `throw`, `rethrow` or `error`, on each
  branch of an `if`, a ternary and a `try`.
- Each of its `return` statements returns the subject or throws. A `return` inside a nested
  function, an anonymous function, a `do` block, a macro or quoted code does not count.
- Its body reads the subject outside the places that return it, unless the body is the
  subject alone or one `return` of it.

The guard also reads a method inside a function body or in quoted code. It compares names,
not values, so a method that assigns the name again passes, as in `x = normalize(x)`. A
method that changes its subject in place passes too, as in `push!(x, 1)`.

# Failure it prevents

A caller can use the result of `validate` in place of its subject. The inner constructor of
`LineParametersProblem` returns `validate(new{T, S, E}(…))`. A method of `validate` on the
problem that returned another value would make the constructor return that value.

# Exemptions

- A method whose body is its subject alone, or one `return` of it, passes without reading
  its subject. `validate(formula::Formula{:carson1926}, ::typeof(impedance!)) = formula`
  is such a method.
- The guard skips a declaration without a method, `function validate end`.

The guard reports some forms that look exempt. It reports a method that returns its subject
under another name, as in `y = x; check(y); y`. A body that ends in an `if` without `else`
fails too. Among the calls that throw, the guard reads these three alone. A body that ends
in another function that throws fails, and so do `@assert` and
`ArgumentError("…") |> throw`.

# A hit asks

Find each method of `validate` in the reported file that fails a condition.

- A path that ends in another value: return the subject there, or throw.
- A first positional argument without a name, or a splat: give the method its subject as
  a named first positional argument, as in `validate(subject, context...)`.

Do not assign a new value to the name of the subject before the method returns it. This
guard reads the name, and the caller receives the new value. Bring the hit to the
maintainers when the method returns its subject on every path and reads it nowhere else,
or when neither repair fits.
"""
function validate_returns(files, directory)
    found = Dict{String, Int}()
    for file in files
        visit(parse_source(file)) do node
            signature_call(node) === nothing && return true
            definition_name(node) === :validate || return true
            validate_returns_subject(node) || count!(found, relative(file, directory))
            return true
        end
    end
    return found
end

"""
    reserved_verbs(files, directory)

Reserved verbs: the names of the functions that `files` define.

# Measures

Each function definition whose name starts with `validate_`, `check_`, `require_`,
`assert_`, `verify_` or `ensure_`, after any leading `_`, under the key
`"<file> | <name>"`. The guard reads short and long definitions, a qualified name such as
`Owner.require_kind`, and a declaration without a method, `function ensure_ready end`. It
reads a definition inside a function body and in quoted code. The match is case sensitive.

The guard reads these six prefixes and no other spelling of a check. The names `check`,
`checkinput`, `checked_input` and `input_check` pass. It does not read a macro, a constant
or a local bound to an anonymous function, whatever its name.

# Failure it prevents

Input checks under several verbs are one concept under several names. A reader who looks
for the checks of a value does not find them under one name.
`validate(problem, formulation)` runs the checks of the options and of each formula as
methods of `validate`: `validate(problem, formulation.options)` and
`validate(problem, formula)`.

# Exemptions

The guard exempts nothing. A leading underscore, a qualified name and a declaration without
a method do not exempt a name.

# A hit asks

Find whether the function checks an input.

- It does: make it a method of `validate(subject, context...)`, with the checked value as
  its first positional argument.
- It does not: the function needs another name, and a name is for the maintainers to
  give. Bring the hit to them.

Do not give a check another spelling of its verb. `checkinput` and `input_check` pass this
guard, and the check keeps a name other than `validate`.
"""
function reserved_verbs(files, directory)
    found = Dict{String, Int}()
    for file in files
        visit(parse_source(file)) do node
            name = definition_name(node)
            name isa Symbol && occursin(RESERVED_VERB, string(name)) &&
                count!(found, string(relative(file, directory), " | ", name))
            return true
        end
    end
    return found
end

function symbol_literal(node)
    kind(node) == K"quote" && numchildren(node) == 1 &&
        kind(node[1]) == K"Identifier"
end
function symbol_operand(node)
    symbol_literal(node) ||
        (kind(node) in (K"tuple", K"vect") && numchildren(node) > 0 &&
         all(symbol_literal, children(node)))
end

const NOTHING_TYPES = ((:Nothing,), (:Base, :Nothing), (:Core, :Nothing))

# Whether a `::` node types a positional or keyword argument, with or without a default.
function typed_argument(node)
    parent = node.parent
    parent !== nothing && kind(parent) == K"=" && parent[1] === node &&
        (node = parent; parent = node.parent)
    parent === nothing && return false
    kind(parent) == K"->" && return parent[1] === node
    return kind(parent) in (K"call", K"parameters", K"tuple")
end

const NOT_ASSIGNED = (K"call", K"dotcall", K"parameters", K"tuple", K"vect", K"braces",
    K"curly", K"ref")

function assigned_names(target)
    kind(target) == K"Identifier" && return [target.val]
    kind(target) == K"::" && numchildren(target) == 2 && return assigned_names(target[1])
    kind(target) == K"tuple" && return reduce(vcat, map(assigned_names, children(target));
        init = Symbol[])
    return Symbol[]
end

const STORAGE_NAMES = (:work, :scratch, :storage, :cache)
const STORAGE_TYPE = r"(Buffer|Storage|Scratch|Cache)$"
const STORAGE_FUNCTION = r"_(workspace|storage|buffers)!?$"

# The name of a struct, abstract or primitive type definition.
function declared_name(node)
    head = node[1]
    while kind(head) in (K"<:", K"curly") && numchildren(head) > 0
        head = head[1]
    end
    return kind(head) == K"Identifier" ? head.val : nothing
end

# The names that a parameter, an assignment target or a loop variable binds.
function bound_names(node)
    k = kind(node)
    k == K"Identifier" && return [node.val]
    (k == K"::" && numchildren(node) == 2 || k in (K"=", K"...")) &&
        return bound_names(node[1])
    k in (K"tuple", K"parameters") &&
        return reduce(vcat, map(bound_names, children(node)); init = Symbol[])
    return Symbol[]
end

# The field that one entry of a struct body declares, or nothing.
function field_name(node)
    k = kind(node)
    k == K"Identifier" && return node.val
    k == K"doc" && return field_name(last_child(node))
    k in (K"::", K"const", K"=") && numchildren(node) > 0 && return field_name(node[1])
    return nothing
end

# The keys of a named tuple literal.
function tuple_keys(node)
    keys = Symbol[]
    for child in children(node)
        if kind(child) == K"=" && kind(child[1]) == K"Identifier"
            push!(keys, child[1].val)
        elseif kind(child) == K"parameters"
            for entry in children(child)
                kind(entry) == K"Identifier" && push!(keys, entry.val)
                kind(entry) == K"=" && kind(entry[1]) == K"Identifier" &&
                    push!(keys, entry[1].val)
            end
        end
    end
    return keys
end

function in_struct_body(node)
    node.parent !== nothing && kind(node.parent) == K"block" &&
        node.parent.parent !== nothing && kind(node.parent.parent) == K"struct"
end

"""
    storage_vocabulary(files, directory)

Storage vocabulary: the names of the types, functions, fields and variables of `files`.

# Measures

The guard counts each name of these forms under the key `"<file> | <name>"`.

- A function whose name ends in `_workspace`, `_storage` or `_buffers`, with or without
  `!`. A declaration without a method counts.
- A struct, mutable or not, whose name ends in `Buffers`, in a file outside `src/commons`.
- A struct, an abstract type or a primitive type whose name ends in `Buffer`, `Storage`,
  `Scratch` or `Cache`, in any file.
- The names `work`, `scratch`, `storage` and `cache`, wherever the code binds them. The
  guard reads a field, a positional or keyword parameter, and a parameter of an anonymous
  function or a `do` block. It also reads a loop variable, a comprehension variable, a key
  of a named tuple, the target of an assignment, and a `local`, `global` or `let` binding.

The guard reads the spelling alone. A storage type or function of one formula under
another name passes, such as a struct `FormulaWorkspace` or a function `make_cache`. An
abstract type whose name ends in `Buffers` passes in any file.

# Failure it prevents

A storage type or function of one formula builds its arrays outside `initialize_buffers`,
the one action that builds every buffer once, before the loop.
`initialize_buffers(formulation, problem, input)` folds
`initialize_buffers(formula, input, buffers)` over the formulas. `Formula{:carson1926}` adds
the arrays of its spectral integral with a method of its own, as an entry of a named tuple.

# Exemptions

- `initialize_buffers`, by its exact name, qualified or not. The guard reports
  `initialize_buffers!`.
- A struct whose name ends in `Buffers`, in a file under `src/commons` of `directory`. The
  guard reports the other endings and the storage names there too.
- The target of a `const` assignment, such as `const cache = 1`.
- An assignment inside a call, such as the keyword argument of `f(x; cache = 1)`.

# A hit asks

Find what the name declares.

- A storage type or function for one formula or algorithm: give the formula a method of
  `initialize_buffers`, which usually returns a named tuple of preallocated arrays.
- A `*Buffers` struct outside Commons: when several owners share the component, define it
  in Commons. For one owner, a method of `initialize_buffers` replaces it.
- A local, a positional parameter, a loop variable or a key of a named tuple: name it for
  what it stores. A parameter of an anonymous function or a `do` block is one of these.
- A field, a keyword parameter or a top-level binding of a module: this name belongs to
  the package. Bring the hit to the maintainers.

The key gives the name and its file, and not which of these forms binds it.

Do not rename a storage type to an ending that this guard does not read. `FormulaWorkspace`
passes, and it is still a storage type of one formula. Bring the hit to the maintainers when
the name does not declare a storage, or when neither repair fits.
"""
function storage_vocabulary(files, directory)
    found = Dict{String, Int}()
    commons = joinpath(directory, COMMONS_DIRECTORY)
    for file in files
        path = relative(file, directory)
        entry(name,
            n = 1) = n > 0 &&
                     (found[string(path, " | ", name)] = get(found, string(path, " | ", name), 0) +
                                                         n)
        names!(names) = foreach(name -> name in STORAGE_NAMES && entry(name), names)
        visit(parse_source(file)) do node
            k = kind(node)
            if k == K"struct"
                name = declared_name(node)
                name === nothing && return true
                text = string(name)
                fields = filter(!isnothing, map(field_name, children(node[2])))
                names!(fields)
                endswith(text, "Buffers") && !inside(file, commons) && entry(name)
                occursin(STORAGE_TYPE, text) && entry(name)
            elseif k in (K"abstract", K"primitive")
                name = declared_name(node)
                name !== nothing && occursin(STORAGE_TYPE, string(name)) && entry(name)
            elseif k == K"function"
                name = definition_name(node)
                name isa Symbol && name !== :initialize_buffers &&
                    occursin(STORAGE_FUNCTION, string(name)) && entry(name)
                call = signature_call(node)
                call === nothing || names!(reduce(
                    vcat, map(bound_names,
                        children(call)[2:end]); init = Symbol[]))
            elseif k in (K"->", K"do") && numchildren(node) > 0
                names!(bound_names(node[1]))
            elseif k == K"in" && node.parent !== nothing &&
                   kind(node.parent) == K"iteration"
                names!(bound_names(node[1]))
            elseif k == K"tuple" &&
                   !(node.parent !== nothing && kind(node.parent) in (K"->", K"do"))
                names!(tuple_keys(node))
            elseif k == K"=" && numchildren(node) == 2 && !in_struct_body(node) &&
                   !(node.parent !== nothing &&
                     kind(node.parent) in (NOT_ASSIGNED..., K"const"))
                names!(assigned_names(node[1]))
            elseif k == K"local"
                for child in children(node)
                    kind(child) == K"Identifier" && names!([child.val])
                end
            end
            return true
        end
    end
    return found
end

"""
    repeated_access_names(files, directory)

Repeated access names: the field accesses of `files` whose base has the name of the field.

# Measures

Each access `x.x` or `x.:x` whose base is a name and whose field has the same name, counted
per file under the key `"<file>"`. A chain counts when its first field repeats its base, as
in `x.x.y`, and the base can stand in parentheses, as in `(x).x`. The guard reads the
spelling and resolves no binding. A module and its member of the same name, `Foo.Foo`,
count. An assignment to such a field, quoted code and an interpolation in a string count
too.

The guard does not read `getproperty(x, :x)`, the same access written as a call.

# Failure it prevents

In a chain such as `placed.placed`, one name stands for a value and for one of its fields,
and so has two meanings in one expression. In
`resolve(rows::NamedTuple, scope::Vector{Int}, ::CablePart)`, the rows of the walk are
`rows`, and `rows.placed` reads the placed regions of the cable.

# Exemptions

- A field that repeats the field before it, deeper in a chain, as in `a.x.x`. The base
  `a` and the first field `x` differ.
- The path of a `using` or an `import`, such as `using Foo.Foo`.

# A hit asks

The key gives the file and the count of the accesses. Find each access whose base has the
name of its field, and give the base binding a name of its own.

Do not write the access as `getproperty(x, :x)`: it passes this guard and keeps the base and
its field under one name. Bring the hit to the maintainers for a module with a member of
its own name, or when the rename does not fit.
"""
function repeated_access_names(files, directory)
    found = Dict{String, Int}()
    for file in files
        visit(parse_source(file)) do node
            kind(node) == K"." && numchildren(node) == 2 &&
            kind(node[1]) == K"Identifier" || return true
            member = node[2]
            kind(member) == K"quote" && numchildren(member) == 1 && (member = member[1])
            kind(member) == K"Identifier" && member.val === node[1].val &&
                count!(found, relative(file, directory))
            return true
        end
    end
    return found
end

const APPLICABLE = ((:applicable,), (:Base, :applicable), (:Core, :applicable))
const EVAL = ((Symbol("@eval"),), (:Base, Symbol("@eval")), (:Core, Symbol("@eval")))
const ISA = ((:isa,), (:Base, :isa), (:Core, :isa))
# Comparisons, negated ones included, so negating a switch does not hide it.
const COMPARISONS = ((:(===),), (:(==),), (:in,), (:∈,), (:(!==),), (:(!=),), (:∉,))
const EQUALITIES = ((:(===),), (:(==),), (:(!==),), (:(!=),))
# The parents of a `<:` that declares a bound or a supertype instead of testing one.
const DECLARATIONS = (K"curly", K"braces", K"where", K"struct", K"abstract", K"primitive")
# The calls whose predicate selects from a collection.
const SELECTIONS = (:filter, :filter!, :findall, :findfirst, :findlast)

# The operator and the operands of a call with two arguments, infix or prefix.
function binary(node)
    kind(node) == K"call" && numchildren(node) == 3 || return nothing
    return is_prefix_call(node) ? (node[1], node[2], node[3]) : (node[2], node[1], node[3])
end

# Whether `node` calls a function whose last name is in `names`, qualified or not.
function calls(node, names)
    kind(node) == K"call" && is_prefix_call(node) && numchildren(node) > 0 || return false
    name = syntax_name(node[1])
    return !isempty(name) && last(name) in names
end

function symbol_comparison(node)
    operands = binary(node)
    operands === nothing && return false
    operator, left, right = operands
    return syntax_name(operator) in COMPARISONS &&
           (symbol_operand(left) || symbol_operand(right))
end

# A type test: `isa`, a `<:` used as a value, or an equality with a `typeof` call.
function type_test(node)
    kind(node) == K"<:" && return kind(node.parent) ∉ DECLARATIONS
    operands = binary(node)
    operands === nothing && return false
    operator, left, right = operands
    syntax_name(operator) in ISA && return true
    return syntax_name(operator) in EQUALITIES &&
           (calls(left, (:typeof,)) || calls(right, (:typeof,)))
end

# Whether `node` defines a method: a `function` with a body, or a short form `f(x) = …`.
function is_method(node)
    kind(node) == K"function" && numchildren(node) == 2 && return true
    kind(node) == K"=" && numchildren(node) == 2 || return false
    signature = node[1]
    while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
        signature = signature[1]
    end
    return kind(signature) == K"call"
end

# The innermost method that holds `node`, or `nothing` at the top level.
function owner(node)
    parent = node.parent
    while parent !== nothing && !is_method(parent)
        parent = parent.parent
    end
    return parent
end

# The members of the closed union `curve_members` that the type tests in `node` name,
# outside the methods that `node` holds.
function tested_members(node, curve_members)
    found = Set{Symbol}()
    visit(node) do candidate
        candidate !== node && is_method(candidate) && return false
        type_test(candidate) && visit(candidate) do identifier
            kind(identifier) == K"Identifier" && identifier.val in curve_members &&
                push!(found, identifier.val)
            return true
        end
        return true
    end
    return found
end

# Whether a type test is admitted: inside a `catch` clause, in the condition of a
# comprehension or generator, or in the predicate of a selection call, given as an
# anonymous function or a `do` block. The guard admits a selection on a member of the
# closed union `curve_members` only where its method tests no other member.
function admitted(node, curve_members)
    child, parent = node, node.parent
    while parent !== nothing
        k = kind(parent)
        k == K"catch" && return true
        if (k == K"filter" && child === last_child(parent)) ||
           (k in (K"->", K"do") && calls(parent.parent, SELECTIONS))
            method = owner(node)
            return method === nothing || isempty(tested_members(node, curve_members)) ||
                   length(tested_members(method, curve_members)) < 2
        end
        child, parent = parent, parent.parent
    end
    return false
end

# The type of a type test as written, and whether its own form negates the test:
# `typeof(x) != T` or `typeof(x) !== T`.
function tested_type(node)
    kind(node) == K"<:" && return (JuliaSyntax.sourcetext(node[2]), false)
    operator, left, right = binary(node)
    name = syntax_name(operator)
    name in ISA && return (JuliaSyntax.sourcetext(right), false)
    type = calls(left, (:typeof,)) ? right : left
    return (JuliaSyntax.sourcetext(type), name in ((:(!==),), (:(!=),)))
end

# Whether `method` holds a type test beside its negation, `x isa T` beside `!(x isa T)` or
# `typeof(x) == T` beside `typeof(x) != T`: a switch between two branches, which belongs to
# dispatch.
function negates(method)
    plain, negated = Set{String}(), Set{String}()
    visit(method) do node
        node !== method && is_method(node) && return false
        if kind(node) == K"call" && numchildren(node) == 2 &&
           syntax_name(node[1]) == (:!,) && type_test(node[2])
            type, flipped = tested_type(node[2])
            push!(flipped ? plain : negated, type)
            return false
        end
        if type_test(node)
            type, flipped = tested_type(node)
            push!(flipped ? negated : plain, type)
        end
        return true
    end
    return !isdisjoint(plain, negated)
end

"""
    symbol_switches(files, directory, curve_members)

Symbol switches and probes: the calls, comparisons and type tests of `files` that select
what the code computes.

# Measures

Each form counts per file under the key `"<file> | <form>"`. The guard reads the spelling
of the source and resolves no binding.

- `applicable`: a call of `applicable`, `Base.applicable` or `Core.applicable`.
- `eval`: a call of `@eval`, `Base.@eval` or `Core.@eval`.
- `symbol`: a `==`, `===`, `!=`, `!==`, `in`, `∈` or `∉` with a Symbol literal on one
  side, or a tuple or vector of Symbol literals alone, as in `x.kind in (:c, :d)`.
- `type test`: an `isa` or a `<:` written as a value, and a `==`, `===`, `!=` or `!==`
  with a `typeof` call on one side, unless an exemption below admits it.
- `negation`: a method with a type test beside its negation, as `x isa Arc` beside
  `!(y isa Arc)` or `typeof(x) == T` beside `typeof(x) != T`. The guard compares the types
  as written, whatever the subjects. It counts the method once, even where an exemption
  admits its tests.

`curve_members` lists the members of one closed union by name. `architecture.jl` passes
the members of `BaseGeometry.Curve{Float64}`, which are `Segment`, `Arc` and `EllipticArc`.
The files of an extension count as those of `src/`.

The guard does not read a string comparison, `isequal(x, :a)`, `x ≠ :a`, `x ≡ :a` or a
Symbol stored in a constant. Nor does it read `typeof(x) in (A, B)`, `hasmethod` or a call
of `eval`.

# Failure it prevents

A branch on a type or a Symbol computes per case inside one method, and `applicable`
skips a case whose method is missing. A new member of the union, or a new Symbol, then
takes another branch or none, with no error. Dispatch, one method per member, fails with a
`MethodError` until the new member has its method: `support` has a method for each of
`Segment`, `Arc` and `EllipticArc` in `src/basegeometry/contour.jl`.

# Exemptions

The guard admits a type test in these places.

- A `catch` clause, as in `e isa ArgumentError || rethrow()`.
- The condition of a comprehension or a generator, as in `[x for x in xs if x isa Int]`.
- Anywhere inside an anonymous function or a `do` block given to `filter`, `filter!`,
  `findall`, `findfirst` or `findlast`, qualified or not. `src/datamodel/compaction.jl`
  selects the segments of a path with `filter(curve -> curve isa Segment, …)`.

In such a selection, a test of a member of `curve_members` passes only where its method
does not test another member. The guard collects the members of each type test of the
method, its `catch` clauses and anonymous functions included. A method inside it counts
apart. Each member counts by its name, qualified or with parameters, so
`Union{Segment, Arc}` counts two. A selection outside every method passes whatever it
tests.

A `<:` between braces, after `where` or in a type declaration is no type test, as in
`{T <: Real}`, `Type{<:Real}` or `struct W{T} <: Number`.

The guard reports some forms that look exempt. A test in the body of a comprehension
counts, as in `[x isa Int for x in xs]`, and so does a test in a `try` or a `finally`
block. A predicate counts when the code gives it by name, as in `filter(is_int, xs)`, or to
`findnext`, `count`, `any` or `map`. So does a predicate written `function (x) … end`.

# A hit asks

Find what the test, the comparison or the probe selects at that place.

- A computation per member, per type or per Symbol, or a test beside its negation:
  dispatch, one method of the function per member or type.
- A choice of the elements to visit: keep the test in one of the places above, with one
  member of `curve_members` per method.
- `@eval`: write out each method that it defines.

This guard does not read `isequal`, `≠`, `hasmethod`, `eval`, a Symbol stored in a
constant or what a predicate computes. Do not move the switch into one of them. Bring the
hit to the maintainers when a repair needs a new function or type: its name is theirs to
give. Do the same when none of these repairs fits.
"""
function symbol_switches(files, directory, curve_members)
    found = Dict{String, Int}()
    for file in files
        path = relative(file, directory)
        visit(parse_source(file)) do node
            calls(node, (:applicable,)) && syntax_name(node[1]) in APPLICABLE &&
                count!(found, string(path, " | applicable"))
            kind(node) == K"macrocall" && numchildren(node) > 0 &&
                syntax_name(node[1]) in EVAL && count!(found, string(path, " | eval"))
            symbol_comparison(node) && count!(found, string(path, " | symbol"))
            type_test(node) && !admitted(node, curve_members) &&
                count!(found, string(path, " | type test"))
            is_method(node) && negates(node) && count!(found, string(path, " | negation"))
            return true
        end
    end
    return found
end

const ITERATIONS = (:enumerate, :pairs)
const POSITIONS = (:eachindex, :keys)
const PASSED = (:reverse, :collect, :values, :Tuple)
# The calls that apply a function to each element of the collections after it.
const APPLICATIONS = (:map, :foreach, :sum, :prod, :any, :all, :count, :filter, :findfirst,
    :findall, :findlast, :maximum, :minimum, :argmin, :argmax, :ntuple)
const IDENTITIES = (:(===), :(!==), :≡, :≢)
const MEMBERSHIPS = (:(==), :(!=), :≠, :isequal, :in, :∈, :∉)
const ORDERINGS = (IDENTITIES..., MEMBERSHIPS..., :<, :<=, :>, :>=, :≤, :≥, :isless)
const ABSENT = (:nothing, :missing)

# What the text of the code says of a value. `LISTED`: the value itself, a literal or the
# position of an element. A vector of texts: the elements it is one of, as written. A named
# tuple of `positional` and `named`: the components of a tuple. `DATA`: nothing.
const DATA = :data
const LISTED = :listed

# A literal, with its sign: a number, a Boolean, a character, a string, a Symbol,
# `nothing` or `missing`.
function constant(node)
    k = kind(node)
    JuliaSyntax.is_literal(k) && return true
    k in (K"string", K"char") && return all(constant, children(node))
    symbol_literal(node) && return true
    k == K"Identifier" && return node.val in ABSENT
    return k == K"call" && numchildren(node) == 2 && !is_prefix_call(node) &&
           syntax_name(node[1]) in ((:-,), (:+,)) && constant(node[2])
end

# The operators and the arguments of a call or of a comparison chain, as written.
function operation(node)
    k = kind(node)
    if k == K"comparison"
        return ([c.val for c in children(node)[2:2:end] if kind(c) == K"Identifier"],
            children(node)[1:2:end])
    end
    k in (K"call", K"dotcall") && numchildren(node) > 0 || return nothing
    if is_prefix_call(node) || JuliaSyntax.is_prefix_op_call(node)
        callee, arguments = node[1], children(node)[2:end]
    elseif JuliaSyntax.is_postfix_op_call(node)
        callee, arguments = last_child(node), children(node)[1:(end - 1)]
    else
        callee, arguments = node[2], [node[1]; children(node)[3:end]]
    end
    name = syntax_name(callee)
    return (isempty(name) ? Symbol[] : [last(name)], arguments)
end

# The elements of a collection written in the code: a tuple or a vector literal, or a
# name that its method or a constant assigns a tuple, once. A literal with a splat has the
# length that its data gives, and is none; so is a vector that a name holds, which may
# grow after it is written.
function elements(node, assigned, depth = 0)
    k = kind(node)
    k == K"parens" && numchildren(node) == 1 && return elements(node[1], assigned, depth)
    if k in (K"tuple", K"vect")
        k == K"vect" && depth > 0 && return nothing
        any(c -> kind(c) == K"...", children(node)) && return nothing
        entries = [kind(c) == K"=" && numchildren(c) == 2 ? c[2] : c
                   for c in children(node) if kind(c) != K"parameters"]
        return isempty(entries) ? nothing : entries
    end
    k == K"Identifier" && depth < 4 && haskey(assigned, node.val) &&
        return elements(assigned[node.val], assigned, depth + 1)
    return nothing
end

# What the text says of a value that is any one of several.
function join_states(states)
    isempty(states) && return DATA
    all(==(LISTED), states) && return LISTED
    all(s -> s isa Vector{String} || s == LISTED, states) &&
        return reduce(vcat, [s for s in states if s isa Vector{String}]; init = String[])
    if all(s -> s isa NamedTuple, states)
        width = minimum(length(s.positional) for s in states)
        names = reduce(intersect, [collect(keys(s.named)) for s in states])
        return (
            positional = Any[join_states([s.positional[i] for s in states])
                             for i in 1:width],
            named = Dict{Symbol, Any}(name => join_states([s.named[name] for s in states])
            for name in names))
    end
    return DATA
end

# What the text says of one written value.
function value_state(node)
    constant(node) && return LISTED
    kind(node) == K"parens" && numchildren(node) == 1 && return value_state(node[1])
    kind(node) == K"tuple" || return [String(JuliaSyntax.sourcetext(node))]
    positional, named = Any[], Dict{Symbol, Any}()
    for child in children(node)
        kind(child) in (K"parameters", K"...") && return DATA
        if kind(child) == K"=" && numchildren(child) == 2 && kind(child[1]) == K"Identifier"
            named[child[1].val] = value_state(child[2])
            push!(positional, named[child[1].val])
        else
            push!(positional, value_state(child))
        end
    end
    return (; positional, named)
end

# What the text says of each value that an iteration over `node` gives.
function iteration_state(node, assigned, depth = 0)
    k = kind(node)
    k == K"parens" && numchildren(node) == 1 &&
        return iteration_state(node[1], assigned, depth)
    listed = elements(node, assigned, depth)
    listed === nothing || return join_states(map(value_state, listed))
    k == K"Identifier" && depth < 4 && haskey(assigned, node.val) &&
        return iteration_state(assigned[node.val], assigned, depth + 1)
    found = operation(node)
    found === nothing && return DATA
    names, arguments = found
    length(names) == 1 || return DATA
    name = only(names)
    # A range between literals.
    name == :(:) && return all(constant, arguments) ? LISTED : DATA
    is_prefix_call(node) || return DATA
    states = [iteration_state(argument, assigned, depth)
              for argument in arguments if kind(argument) != K"parameters"]
    isempty(states) && return DATA
    name == :zip && return all(==(DATA), states) ? DATA :
           (positional = Any[states...], named = Dict{Symbol, Any}())
    length(states) == 1 || return DATA
    state = only(states)
    name in PASSED && return state
    state == DATA && return DATA
    name in POSITIONS && return LISTED
    name in ITERATIONS &&
        return (positional = Any[LISTED, state], named = Dict{Symbol, Any}())
    return DATA
end

# Gives each name that `target` binds what the text says of its value.
function bind!(roles, target, state)
    k = kind(target)
    component(at) = state isa NamedTuple ? at(state) : state == LISTED ? LISTED : DATA
    if k == K"Identifier"
        state == DATA ? delete!(roles, target.val) : (roles[target.val] = state)
    elseif k == K"::" && numchildren(target) == 2
        bind!(roles, target[1], state)
    elseif k == K"tuple"
        position = 0
        for child in children(target)
            if kind(child) == K"parameters"
                for entry in children(child)
                    kind(entry) == K"Identifier" &&
                        bind!(roles, entry, component(s -> get(s.named, entry.val, DATA)))
                end
            else
                position += 1
                bind!(roles, child, component(s -> get(s.positional, position, DATA)))
            end
        end
    end
    return roles
end

# What the text says of the value of an expression: of a name by its role, and of a
# component of a listed tuple by its place.
function expression_state(node, roles)
    k = kind(node)
    k == K"parens" && numchildren(node) == 1 && return expression_state(node[1], roles)
    k == K"Identifier" && return get(roles, node.val, DATA)
    k in (K".", K"ref") && numchildren(node) == 2 && kind(node[1]) == K"Identifier" ||
        return DATA
    state = get(roles, node[1].val, DATA)
    state isa NamedTuple || return DATA
    member = node[2]
    kind(member) == K"quote" && numchildren(member) == 1 && (member = member[1])
    k == K"." && kind(member) == K"Identifier" && return get(state.named, member.val, DATA)
    k == K"ref" && kind(member) == K"Integer" && member.val isa Integer &&
        return get(state.positional, member.val, DATA)
    return DATA
end

# Counts the listed values and the other values that an expression reads. A tuple or a
# vector literal reads the values of its elements.
function tally!(counts, node, roles)
    constant(node) && return counts
    if kind(node) in (K"parens", K"&&", K"||", K"tuple", K"vect")
        foreach(child -> tally!(counts, child, roles), children(node))
        return counts
    end
    expression_state(node, roles) == LISTED && (counts[1] += 1; return counts)
    found = operation(node)
    found === nothing ? (counts[2] += 1) :
    foreach(argument -> tally!(counts, argument, roles), found[2])
    return counts
end

# Whether the text of the code gives the value of an expression: it reads a listed
# value, and every other value it reads is listed or a literal.
function decided(node, roles)
    counts = tally!([0, 0], node, roles)
    return counts[1] > 0 && counts[2] == 0
end

# The conditions of a node: the test of an `if`, an `elseif`, a ternary or a `while`, each
# operand of a short circuit but the last, the filter of a comprehension, the first
# argument of `ifelse`.
function conditions(node)
    k = kind(node)
    k in (K"if", K"elseif", K"?", K"while") && numchildren(node) > 0 && return [node[1]]
    k in (K"&&", K"||") && return children(node)[1:(end - 1)]
    k == K"filter" && numchildren(node) > 0 && return [last_child(node)]
    calls(node, (:ifelse,)) && numchildren(node) > 1 && return [node[2]]
    return SyntaxNode[]
end

# Whether a comparison asks which listed element a value is: an identity with a value
# that is no literal, or an equality with elements as written.
function identified(node, roles)
    found = operation(node)
    found === nothing && return false
    names, arguments = found
    length(arguments) == 2 || return false
    for (subject, other) in (arguments, reverse(arguments))
        state = expression_state(subject, roles)
        state isa Vector{String} || continue
        any(in(IDENTITIES), names) && !constant(other) && return true
        any(in(MEMBERSHIPS), names) || continue
        texts = kind(other) in (K"tuple", K"vect") ?
                [String(JuliaSyntax.sourcetext(c)) for c in children(other)] :
                [String(JuliaSyntax.sourcetext(other))]
        !isempty(texts) && all(in(state), texts) && return true
    end
    return false
end

# The names that `node` assigns once, outside the methods it holds, each with the value
# it is given, added to `found`.
function assignments!(found, node)
    counts = Dict{Symbol, Int}()
    visit(node) do child
        child !== node && is_method(child) && return false
        assigns(child) || return true
        for name in assigned_names(child[1])
            counts[name] = get(counts, name, 0) + 1
            delete!(found, name)
        end
        kind(child) == K"=" && kind(child[1]) == K"Identifier" &&
            counts[child[1].val] == 1 && (found[child[1].val] = child[2])
        return true
    end
    return found
end

# Whether `node` assigns a value to names: no keyword of a call and no key of a tuple.
function assigns(node)
    kind(node) in (K"=", K"op=") && numchildren(node) >= 2 &&
        !(node.parent !== nothing && kind(node.parent) in NOT_ASSIGNED)
end

# The names that `node` assigns, outside the methods it holds.
function reassigned(node)
    names = Symbol[]
    visit(node) do child
        child !== node && is_method(child) && return false
        assigns(child) && append!(names, assigned_names(child[1]))
        return true
    end
    return names
end

# The constants that `files` assign once, each with the value it is given.
function constants(files)
    found, counts = Dict{Symbol, SyntaxNode}(), Dict{Symbol, Int}()
    for file in files
        visit(parse_source(file)) do node
            is_method(node) && return false
            kind(node) == K"const" && numchildren(node) == 1 && kind(node[1]) == K"=" &&
            numchildren(node[1]) == 2 && kind(node[1][1]) == K"Identifier" || return true
            name = node[1][1].val
            counts[name] = get(counts, name, 0) + 1
            counts[name] == 1 ? (found[name] = node[1][2]) : delete!(found, name)
            return true
        end
    end
    return found
end

# The function that a call applies to each element, and the collections after it.
function application(call)
    found = operation(call)
    found === nothing && return nothing
    names, arguments = found
    is_prefix_call(call) && length(names) == 1 && only(names) in APPLICATIONS ||
        return nothing
    arguments = [a for a in arguments if kind(a) != K"parameters"]
    isempty(arguments) && return nothing
    if kind(last(arguments)) == K"do"
        return (applied = last(arguments), collections = arguments[1:(end - 1)],
            name = only(names))
    end
    return (applied = first(arguments), collections = arguments[2:end], name = only(names))
end

# The expressions under `node` that decide on values the text of the code gives, added
# to `found`. `roles` holds what the text says of each name, `assigned` the collections
# that names hold.
function decisions!(found, node, roles, assigned)
    k = kind(node)
    if is_method(node)
        assigned = assignments!(copy(assigned), node)
        roles = Dict{Symbol, Any}()
    end
    if k in (K"for", K"generator")
        roles = copy(roles)
        visit(node) do child
            child !== node && kind(child) in (K"for", K"generator") && return false
            kind(child) == K"in" && numchildren(child) == 2 && child.parent !== nothing &&
                kind(child.parent) == K"iteration" &&
                bind!(roles, child[1], iteration_state(child[2], assigned))
            return true
        end
    elseif k in (K"->", K"do") && numchildren(node) > 0
        roles = copy(roles)
        targets = kind(node[1]) == K"tuple" ? children(node[1]) : [node[1]]
        foreach(name -> delete!(roles, name), bound_names(node[1]))
        applied = node.parent === nothing ? nothing : application(node.parent)
        if applied !== nothing && applied.applied === node
            for (target, collection) in zip(targets, applied.collections)
                bind!(roles, target,
                    applied.name == :ntuple ? (constant(collection) ? LISTED : DATA) :
                    iteration_state(collection, assigned))
            end
        end
    end
    if k in (K"for", K"generator", K"->", K"do")
        # A name that the body assigns again is no longer what the code listed.
        foreach(name -> delete!(roles, name), reassigned(node))
    end
    if !isempty(roles)
        tests = conditions(node)
        append!(found, filter(test -> decided(test, roles), tests))
        operators = operation(node)
        if operators !== nothing && any(in(ORDERINGS), operators[1])
            tested = node.parent !== nothing &&
                     any(c -> c === node, conditions(node.parent))
            (identified(node, roles) || (!tested && decided(node, roles))) &&
                push!(found, node)
        end
    end
    is_leaf(node) ||
        foreach(child -> decisions!(found, child, roles, assigned), children(node))
    return found
end

"""
    listed_values(files, directory)

Listed values: the conditions and comparisons of `files` that decide on a value that the
code itself lists.

# Measures

The guard follows the variables of each loop over a collection written in the code, in
one of these forms.

- A tuple or a vector literal without a splat, as `(A, B)` or `[1, 2]`.
- A name that its method, or a `const` of `files`, assigns a tuple once, as
  `const FIELDS = (sin, cos)`, through at most four names.
- A range between literals, as `1:2`.
- `enumerate`, `pairs`, `eachindex`, `keys`, `reverse`, `collect`, `values` or `Tuple` of
  one such collection, qualified or not, and `zip` of collections among which one is.

The loop is a `for`, a comprehension or a generator. It is also an anonymous function or a
`do` block given to `map`, `foreach`, `sum`, `prod`, `any`, `all`, `count`, `filter`,
`findfirst`, `findall`, `findlast`, `maximum`, `minimum`, `argmin`, `argmax` or `ntuple`.
`ntuple` counts when its length is a literal.

A variable is a listed value when its element is a literal, or when it is a position. A
position is the variable of a range or of `eachindex` and `keys`, or the first variable of
`enumerate` and `pairs`. When the elements are other expressions, as `image` in
`for image in (A, B)`, the variable is one of them as written. The guard follows each
component of a tuple element by place and by key, as in `for (k, x) in ((1, a), (2, b))`,
`r.k` or `r[1]`.

The guard reports each of these forms under `"<file>:<line> | <text>"`, with the expression
as written.

- A condition that reads listed values and literals alone, one listed value at least,
  through any call, as in `isodd(pass)`. A tuple or a vector of literals reads literals,
  as in `pass in (1, 3)`. The test of an `if`, an `elseif`, a ternary or a `while` is a
  condition, and so is each operand of `&&` and `||` but the last. So are the condition
  of a comprehension and the first argument of `ifelse`.
- A comparison of the same values outside a condition, an ordering included, as in
  `(pass == 1) * a`.
- A comparison that tests which element a variable is. It is an identity with an operand
  that is no literal, as in `image === interior.impedance`, or an equality or a membership
  with elements as written, as in `image in (interior.impedance,)`.

The guard does not read a vector assigned to a name or a range with a bound that is no
literal. Nor does it read `mapreduce`, `broadcast`, a dot call or a function given by
name. A membership in a collection assigned to a name, as in `pass in xs`, passes.

# Failure it prevents

A condition on a value that the code lists picks a computation per element inside one
loop. The loop reads as one computation and runs several. A new element, or a new order of
the elements, changes which branch each takes, with no error.
`Base.intersect(A::Contour{T}, B::Contour{T})` in `src/basegeometry/contour.jl` loops over
`((A, B), (B, A))` and computes the same for each order.

# Exemptions

- A name that the loop assigns again, as in `p = a[p]` or `p += 1`, outside the methods
  inside it. A keyword of a call, as in `g(a; p = 3)`, is no assignment.
- A name that a parameter of an anonymous function or a `do` block shadows, or that a `let`
  binds again. A method inside the loop does not see the listed values of the loop.
- A collection with a splat, as `(contour.outer, contour.holes...)`, and a name assigned
  twice.

The guard reports some forms that look exempt. An anonymous function inside the loop reads
its values, as in `() -> p == 1`. Code outside every method and quoted code count. A value
listed beside each element counts when a condition reads it, as `magnetic` in
`for (magnetic, image) in ((true, A), (false, B))`.

# A hit asks

Find what the condition picks for each element.

- A value that differs between elements: list it beside each, and compute with it in place
  of the condition. `Base.write` of a `FieldModel` in `ext/LineCableModelsGmshExt/getdp.jl`
  lists `"NumTerminals"` beside `length(model.label)` and writes each pair alike.
- A computation that differs per element: write a statement for each element, without the
  loop.
- Elements of different types: dispatch, a method of the function per type.

Do not move the value into a form that this guard does not read, as `pass in xs`.
Bring the hit to the maintainers when a repair needs a function that the package does not
have, since its name is theirs to give. Do the same when no repair fits.
"""
function listed_values(files, directory)
    found = Dict{String, Int}()
    assigned = constants(files)
    for file in files
        path = relative(file, directory)
        for node in
            decisions!(SyntaxNode[], parse_source(file), Dict{Symbol, Any}(), assigned)
            count!(found,
                string(path, ":", JuliaSyntax.source_line(node), " | ",
                    strip(JuliaSyntax.sourcetext(node))))
        end
    end
    return found
end

# The name of a method, the fewest and the most positional arguments it takes, and the
# positions and the keywords that its body decides on with literals alone. `nothing` for a
# callable object and for a method with a splat.
function flags(node, assigned)
    signature = node[1]
    while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
        signature = signature[1]
    end
    kind(signature) == K"call" && is_prefix_call(signature) || return nothing
    name = syntax_name(signature[1])
    isempty(name) && return nothing
    positional, keywords, required = Symbol[], Symbol[], 0
    for child in children(signature)[2:end]
        if kind(child) == K"parameters"
            append!(keywords, reduce(vcat, map(bound_names, children(child)); init = Symbol[]))
        else
            kind(child) == K"..." && return nothing
            names = bound_names(child)
            push!(positional, length(names) == 1 ? only(names) : :_)
            kind(child) == K"=" || (required += 1)
        end
    end
    # A parameter that the body assigns again is no longer what the call gave.
    given = setdiff([positional; keywords], reassigned(node[2]))
    # The decisions on the values that the body lists itself, which read none of the
    # parameters.
    own = decisions!(SyntaxNode[], node[2], Dict{Symbol, Any}(), assigned)
    decides(parameter) = parameter in given &&
                         any(decision -> !any(o -> o === decision, own),
        decisions!(SyntaxNode[], node[2], Dict{Symbol, Any}(parameter => LISTED), assigned))
    return (name = last(name), required, most = length(positional),
        positions = findall(decides, positional), keywords = filter(decides, keywords))
end

"""
    literal_arguments(files, directory)

Literal arguments: the calls in `files` that give a literal to a parameter that a method
branches on.

# Measures

For each method that `files` define, the guard finds the flags: the positional parameters
and the keywords that its body branches on. The method can be short or long, with `where`
and a return type or without. The guard applies the test of `listed_values`, with the
parameter as the listed value. A condition or a comparison counts when it reads the
parameter beside literals alone, as in `flag ? x : -x`, `mode == 1`, `mode in (1, 2)` or
`isodd(n)`. A literal is a number, a Boolean, a character, a string without interpolation,
a Symbol, `nothing` or `missing`, with its sign. The guard does not count a condition on a
value that the body lists itself, as `p == 1` in `for p in 1:2`.

Then it reads each call in `files` of a function of that name, qualified or not. The
signature of a method, under its `where` and its return type, is no call. A call matches a
positional parameter when the method takes its number of positional arguments, defaults
included, and the call gives that position. It matches a keyword when it gives that
keyword, whatever its positional arguments. When every call that matches the parameter
gives a literal there, each of them counts under the key
`"<file>:<line> | <function> | <position or keyword> = <literal>"`, as in
`"src/listed.jl:76 | reflected | 2 = false"`. A key counts once, however many methods of
the name branch on the parameter.

The guard matches a call by its name and its arguments, not by dispatch. `architecture.jl`
passes the files of `src/` and `ext/`, so a call in the tests, the documentation or code
that uses the package does not count. The guard does not read a dot call, a literal stored
in a constant, a parameter passed on to another call, or a keyword written `f(x; flag)`.

# Failure it prevents

A method that branches on a parameter that every call gives as a literal has one
computation per literal under one signature. Its name then applies in several ways, and
dispatch does not see the choice that each call writes. The Gmsh extension takes its
backend as a type: `Base.write` of a `FieldModel` in `ext/LineCableModelsGmshExt/getdp.jl`
takes `options::ComputationOptions{GmshBackend}`.

# Exemptions

- A method with a splat parameter, and a callable object, as `(o::Foo)(x, flag)`.
- A parameter that the body assigns again, as in `n = n + 1`, and a parameter without a
  name.
- A method inside the body of another method.
- A call with a positional splat, as in `f(args...)`. It neither matches nor blocks a
  parameter.

The guard reports some forms that look exempt. If `f(x, flag = true)` has the call
`f(x, false)` alone, that call counts, since a default value is no call. The guard also
reads an inner constructor as a method, and a call inside an anonymous function as a call.

# A hit asks

Find what each literal selects in the method.

- A statement that differs per literal: write the statement for each literal at the call
  that gives it.
- A computation that differs per type: dispatch on the type of an argument that the call
  gives, one method per type.

Do not move the literal into a constant, a name or a dot call, which this guard does not
read. Bring the hit to the maintainers when the parameter takes data from calls outside
`files`, such as those of code that uses the package. Do the same when a repair needs a
function or a type that the package does not have.
"""
function literal_arguments(files, directory)
    found = Dict{String, Int}()
    assigned = constants(files)
    methods = NamedTuple[]
    trees = [file => parse_source(file) for file in files]
    for (_, tree) in trees
        visit(tree) do node
            is_method(node) || return true
            method = flags(node, assigned)
            method === nothing || push!(methods, method)
            return false
        end
    end
    given = NamedTuple[]
    for (file, tree) in trees
        visit(tree) do node
            kind(node) == K"call" && is_prefix_call(node) || return true
            # The signature of a method, under its `where` and its return type, is no call.
            signature = node
            while signature.parent !== nothing &&
                      kind(signature.parent) in (K"where", K"::") &&
                      signature.parent[1] === signature
                signature = signature.parent
            end
            signature.parent !== nothing && is_method(signature.parent) &&
                signature.parent[1] === signature && return true
            name = syntax_name(node[1])
            isempty(name) && return true
            positional, keywords = SyntaxNode[], Dict{Symbol, SyntaxNode}()
            for child in children(node)[2:end],
                argument in (kind(child) == K"parameters" ? children(child) : [child])

                if kind(argument) == K"=" && numchildren(argument) == 2 &&
                   kind(argument[1]) == K"Identifier"
                    keywords[argument[1].val] = argument[2]
                elseif kind(child) != K"parameters"
                    push!(positional, argument)
                end
            end
            any(argument -> kind(argument) == K"...", positional) ||
                push!(given, (; name = last(name), positional, keywords, node, file))
            return true
        end
    end
    # One entry per call, however many methods of the name test the parameter.
    entry(call,
        what,
        argument) = found[string(
        relative(call.file, directory), ":", JuliaSyntax.source_line(call.node),
        " | ", call.name, " | ", what, " = ", strip(JuliaSyntax.sourcetext(argument)))] = 1
    for method in methods
        named = filter(call -> call.name == method.name, given)
        reached = filter(
            call -> method.required <= length(call.positional) <= method.most, named)
        for position in method.positions
            passed = filter(call -> length(call.positional) >= position, reached)
            all(call -> constant(call.positional[position]), passed) &&
                foreach(call -> entry(call, position, call.positional[position]), passed)
        end
        for keyword in method.keywords
            passed = filter(call -> haskey(call.keywords, keyword), named)
            all(call -> constant(call.keywords[keyword]), passed) &&
                foreach(call -> entry(call, keyword, call.keywords[keyword]), passed)
        end
    end
    return found
end

# A signature with each type variable at Float64 where its bounds admit it, else at its
# upper bound: the package's numbers are Float64 or wider.
function instantiate(signature)
    while signature isa UnionAll
        v = signature.var
        signature = signature{(v.lb <: Float64 <: v.ub) ? Float64 : v.ub}
    end
    return signature
end

# The indices in `wrappers` of the members that a position of a signature names: one
# member, or a union of members. Any other type names none.
function member_indices(position, wrappers)
    type = Base.unwrap_unionall(position isa TypeVar ? position.ub : position)
    indices = Int[]
    for part in Base.uniontypes(type)
        part = Base.unwrap_unionall(part)
        part isa DataType || return Int[]
        i = findfirst(wrapper -> Base.unwrap_unionall(wrapper).name === part.name, wrappers)
        i === nothing && return Int[]
        push!(indices, i)
    end
    return indices
end

# The type at a position of a signature with its members replaced by `wrapper`, the
# parameters of the first kept.
function substitute(position, wrapper)
    type = Base.unwrap_unionall(position isa TypeVar ? position.ub : position)
    parameters = Base.unwrap_unionall(first(Base.uniontypes(type))).parameters
    return isempty(parameters) || !all(parameter -> parameter isa Type, parameters) ?
           wrapper : wrapper{parameters...}
end

"""
    closure(methods, tree, union)

`the method-table closure over the curves`: for each function with a method on a member of
`union`, a method for each other member.

# Measures

`architecture.jl` passes the methods that the modules of the package and its loaded
extensions define, and `BaseGeometry.Curve{Float64}`, a union of `Segment`, `Arc` and
`EllipticArc`. The guard reads the method table, not the source.

The guard reads each method whose signature has members of `union` at an argument
position, one member or a union of members, whatever their parameters. The function can be
the package's, Base's or another package's. Each type variable of the signature goes to
`Float64` where its bounds admit it, else to its upper bound.

At each such position, the guard puts each member that the position lacks, one at a time,
with the parameters written there, as `Arc{Float32}` for `Segment{Float32}`. A union at any
position splits into its types. The signature passes when, for each combination, some
method of the same function applies. A method on a supertype of the member applies, `Any`
included, so a method of `show` passes through its fallback.

Each miss counts under the key `"<file> | <function> | <position> | <member>"`, as in
`"src/ClosureProbePlanted.jl | pair | 2 | Segment"`. The position counts the arguments from
1, and the count is the number of methods of the file that miss that member there.

The guard asks at `Float64` alone, so a method on `Arc{BigFloat}` covers no `Arc` here. A
method with keywords adds a method of `kwcall`, which takes the curve at position 3. A
method with keywords on one member then counts under `kwcall`, as in
`"src/ClosureProbePlanted.jl | kwcall | 3 | Arc"`.

# Failure it prevents

A function with methods on some members and none on another leaves the case of that member
undecided. The gap shows as a `MethodError` when a run calls the function with that curve,
not at the definition of the function or of the member. The guard finds the gap whatever
syntax skips the member. `vertex(A::Curve, B::Curve)` in `src/basegeometry/contour.jl`
throws a `DomainError` for each pair of curves without a method of its own.

# Exemptions

- A constructor and a callable object: the guard reads the methods of a function alone.
- The keyword body of a method with keywords, named as in `#scaled#1`. Its method and
  `kwcall` call it, and dispatch does not.
- A method whose signature has no member, and a position that is a `Vararg`.
- A position with a member beside another type or inside one, as
  `Union{Segment, Nothing}` or `Vector{Segment{Float64}}`.

The guard reports some forms that look exempt. A method of a function of Base counts, as
`Base.reverse(curve::Segment)` without a method for `EllipticArc`. A type variable bounded
by members counts as its bound, as in `spread(c::C) where {C <: Union{Segment, Arc}}`.

# A hit asks

Find the function, the position and the member of the key, and whether the function has a
computation for that member. A key with `kwcall` points at a method with keywords in its
file, and the repair takes the same keywords.

- It has: write its method on that member, a new method of the function.
- It has none: write one method on the union, as `vertex(A::Curve, B::Curve)` does.

Do not write the method on the member at `Float64` alone, as on `Arc{Float64}`. This guard
asks at `Float64`, and the member at another number type still lacks a method. Bring the
hit to the maintainers when no repair fits.
"""
function closure(methods, tree::PackageTree, union)
    wrappers = [Base.typename(Base.unwrap_unionall(u)).wrapper
                for u in Base.uniontypes(union)]
    found = Dict{String, Int}()
    bodies = keyword_bodies(methods)
    for m in methods
        positions = collect(Base.unwrap_unionall(m.sig).parameters)
        any(position -> !isempty(member_indices(position, wrappers)), positions[2:end]) ||
            continue
        signature = instantiate(m.sig)
        F = signature.parameters[1]
        isdefined(F, :instance) && F.instance isa Function || continue
        f = F.instance
        # Its method and `kwcall` call a keyword body, and dispatch does not.
        haskey(bodies, f) && continue
        parameters = collect(signature.parameters)
        for i in 2:length(parameters)
            parameters[i] isa Core.TypeofVararg && continue
            named = member_indices(parameters[i], wrappers)
            isempty(named) && continue
            for (k, wrapper) in enumerate(wrappers)
                k in named && continue
                substituted = copy(parameters)
                substituted[i] = substitute(parameters[i], wrapper)
                parts = [p isa Union ? Base.uniontypes(p) : [p] for p in substituted]
                all(Iterators.product(parts...)) do combination
                    return any(n -> Tuple{combination...} <: n.sig, Base.methods(f))
                end && continue
                count!(found,
                    string(source_name(tree, m), " | ", nameof(f), " | ", i - 1,
                        " | ", nameof(wrapper)))
            end
        end
    end
    return found
end

const MISSING_TYPES = ((:Missing,), (:Base, :Missing), (:Core, :Missing))
const ABSENT_TYPES = (NOTHING_TYPES..., MISSING_TYPES...)
const ABSENT_VALUES = ((:nothing,), (:missing,))
# The Julia functions that return `nothing` by their protocol.
const PROTOCOL = (
    :iterate, :findfirst, :findnext, :findlast, :findprev, :match, :tryparse, :which)

# The nearest enclosing function, anonymous function or `do` block, or the file.
function scope(node)
    while node.parent !== nothing
        node = node.parent
        kind(node) in (K"function", K"->", K"do") && return node
    end
    return node
end

# The right-hand sides of the assignments to `name` within `scope`.
function assignments(scope, name)
    found = SyntaxNode[]
    visit(scope) do node
        kind(node) == K"=" && numchildren(node) == 2 && kind(node[1]) == K"Identifier" &&
            node[1].val === name && push!(found, node[2])
        return true
    end
    return found
end

# Whether `node` is the result of a protocol call: the call, an assignment from it, or a
# local that every assignment in its scope takes from such a call.
function protocol_result(node)
    calls(node, PROTOCOL) && return true
    kind(node) == K"=" && numchildren(node) == 2 && return calls(node[2], PROTOCOL)
    kind(node) == K"Identifier" || return false
    assigned = assignments(scope(node), node.val)
    return !isempty(assigned) && all(value -> calls(value, PROTOCOL), assigned)
end

# The call whose callee is `node`, qualified or not, or nothing.
function callee_call(node)
    parent = node.parent
    while parent !== nothing && kind(parent) in (K".", K"quote")
        node, parent = parent, parent.parent
    end
    parent !== nothing && kind(parent) == K"call" && is_prefix_call(parent) &&
    parent[1] === node || return nothing
    return parent
end

"""
    absences(files, directory)

Decisions by absence: the places where the code of `files` reads `nothing` or `missing`.

# Measures

Four forms, counted per file under the key `"<file> | <form>"`. The guard reads the
spelling of the source and resolves no binding.

- `comparison`: a `==`, `===`, `!=` or `!==` with `nothing` or `missing` on either side.
- `isnothing`, `ismissing`, `something`: each occurrence of the name. A name that the code
  passes as a value counts like a call, as in `filter(!isnothing, values)`.
- `argument`: an argument annotated `Nothing` or `Missing`, positional or keyword. The
  arguments of an anonymous function and of a `do` block count.
- `parameter`: `Nothing` or `Missing` between braces, as in `Union{Nothing, T}` or
  `Vector{Missing}`, wherever the code writes the type.

The guard does not read a returned `nothing`, a default `= nothing` that no comparison
reads, `x isa Nothing`, or a field typed `Nothing`. It does not read another value that
stands for "none", such as a count of `-1`, a `NaN` or a tuple with its ends reversed.

# Failure it prevents

A function that takes `nothing` as an argument is two functions under one name. When a
function returns it, each caller tests the result before it computes. Dispatch does not
see these branches. The first part of a cable has no part inside it, and the package says
so with a type: `resolve(::EmptyBoundary, primitive)` is a method of its own.

# Exemptions

The guard does not count a comparison with `nothing`, a call of `isnothing` or a call of
`something` on one of these operands. For the two calls, the operand is the first
argument.

- A call of `iterate`, `findfirst`, `findnext`, `findlast`, `findprev`, `match`, `tryparse`
  or `which`. The guard compares the last name of the callee: `Sys.which` passes, and so
  does any other function with one of these eight names.
- An assignment from such a call, as in `(i = findfirst(f, values)) === nothing`.
- A local that every assignment in its scope takes from such a call. The scope is the
  nearest enclosing function, anonymous function or `do` block. The guard counts a local
  that a function assigns and that an anonymous function inside it tests.

The guard exempts no comparison with `missing` and no `ismissing`. It exempts no
`isnothing` or `something` that the code passes as a value.

# A hit asks

Find what the absent value decides at that place.

- A function that can find none returns the empty member of its result. Such a member is
  an empty vector or interval, a count of zero, `Inf` for a distance that never
  degenerates, or a type such as `EmptyBoundary`.
- An argument that switches what a function does becomes one method per case.
- A function of Julia that says "none" with `nothing`: test its result where the call
  returns it, and pass it no further.

Do not replace `nothing` with another value. A count of `-1` or a tuple with its ends
reversed is the same branch, and this guard does not read it. Bring the hit to the
maintainers, with the function and its callers, when the type of the result has no empty
member. Do the same when the function of Julia is not one of the eight.
"""
function absences(files, directory)
    found = Dict{String, Int}()
    for file in files
        path = relative(file, directory)
        visit(parse_source(file)) do node
            k = kind(node)
            operands = binary(node)
            if operands !== nothing && syntax_name(operands[1]) in EQUALITIES
                _, left, right = operands
                for (value, other) in ((left, right), (right, left))
                    name = syntax_name(value)
                    name in ABSENT_VALUES || continue
                    name == (:nothing,) && protocol_result(other) && continue
                    count!(found, string(path, " | comparison"))
                end
            elseif k == K"Identifier" && node.val in (:isnothing, :ismissing, :something)
                call = callee_call(node)
                node.val !== :ismissing && call !== nothing && numchildren(call) > 1 &&
                    protocol_result(call[2]) && return true
                count!(found, string(path, " | ", node.val))
            elseif k == K"::" && syntax_name(last_child(node)) in ABSENT_TYPES &&
                   typed_argument(node)
                count!(found, string(path, " | argument"))
            elseif k == K"curly"
                for parameter in children(node)[2:end]
                    syntax_name(parameter) in ABSENT_TYPES &&
                        count!(found, string(path, " | parameter"))
                end
            end
            return true
        end
    end
    return found
end

const NARROW_FLOATS = r"\b(Float32|Float16|ComplexF32|ComplexF16)\b|\b[0-9][0-9_]*(\.[0-9_]*)?f[+-]?[0-9]+\b"

"""
    narrow_floats(directory)

Narrow floating types: the text of the package, its tests and its documentation in which a
floating type narrower than `Float64` appears.

# Measures

A regular expression over the text of each `.jl` and `.md` file under `src/`, `ext/`,
`test/` and `docs/src/` of `directory`, among the files that git tracks or would add. It
matches the words `Float32`, `Float16`, `ComplexF32` and `ComplexF16`, and the numbers with
an `f` exponent, such as `1.0f-3` or `1f0`. The key is `"<file> | <match>"`, with the count
of each match. Comments, strings and prose count like code. A number written `.5f0` gives
the match `5f0`.

The guard reads four folders and two file types. It does not read `README.md`,
`docs/make.jl`, `examples/`, or a file of another type, such as `.toml` or `.qmd`. A word
inside a longer name, such as `BFloat16`, does not match.

# Failure it prevents

The package targets `Float64` and wider, and nothing names, tests or targets a narrower
type. `Offset(t::Real)` promotes `t` with `Float64`, and `Offset(1)` is an
`Offset{Float64}`.

# Exemptions

Every file under `test/architecture/`: the guards and their probes.

# A hit asks

The key gives the file and the match. Remove the narrow type from the code, the test or the
text. The package gives a narrow type no method, test or sentence of its own. A constructor
promotes a value of such a type like any other real number: `Offset(Float32(1))` is an
`Offset{Float64}`.

Bring the hit to the maintainers when the text needs the match and does not target a narrow
type.
"""
function narrow_floats(directory)
    found = Dict{String, Int}()
    excepted = joinpath(directory, "test", "architecture")
    for base in ("src", "ext", "test", joinpath("docs", "src"))
        for file in repository_files(joinpath(directory, base))
            (endswith(file, ".jl") || endswith(file, ".md")) && !inside(file, excepted) ||
                continue
            for token in eachmatch(NARROW_FLOATS, read(file, String))
                count!(found, string(relative(file, directory), " | ", token.match))
            end
        end
    end
    return found
end

"""
    offset_reads(directory)

Offset reads: the places where the code reads a field `t`, the thickness of an `Offset`.

# Measures

Each field access written `.t`, on any value, in every `.jl` file under `src/` and `ext/`
of `directory`, tracked by git or not. The key is `"<file> | <line>"`.

The guard reads the spelling and resolves no type. It reports a field `t` of any other
type as it reports the thickness of an offset, and it reads quoted code. It does not read
`getfield(x, :t)`, or a thickness written as the difference of two radii.

# Failure it prevents

A layer that an `Offset` declares, drawn by two expressions that can disagree.
`resolve(shape, offset)` builds the layer on the parallel of the outline of `shape`.
Around a `Sector`, the parallel rounds each corner. A radius plus the thickness gives the
same layer around a circle, and a different one around that sector.

# Exemptions

Two files, named by their paths. The guard reports a method of the same form in any other
file.

- `src/datamodel/geometry.jl`: each method with a positional argument annotated `Offset` or
  `Offset{…}`. These are the methods of the offset itself, `resolve(shape, offset)` among
  them.
- `src/datamodel/blueprint.jl`: each method of `make_blueprint` with a positional argument
  annotated `Region{<:Offset}`, alone or as the first parameter of a `Terminal{…}` or a
  `CablePart{…}`. These methods write the rows of a blueprint. There, a layer around an
  outline that is not round is the annulus of its declared thickness outside the last
  radius.

The guard skips the whole method. It does not exempt an annotation of another form: a
keyword argument, `Region{Offset}`, `Region{<:Offset{T}}`, or a `Union` of the forms above.

# A hit asks

Find which value the code reads at that line.

- An offset, where the code needs the layer, its outline or one of its radii: read the
  resolved layer, `resolve(outline, offset)`, or the part that stores it.
- An offset, in a method of the offset itself, such as a check of its thickness. The
  method takes the `Offset` as a positional argument and stays in
  `src/datamodel/geometry.jl`.
- A field `t` of another type: the guard reads the spelling and reports it. Bring the hit
  to the maintainers.

Do not reach the thickness another way. The difference of two radii and
`getfield(offset, :t)` pass this guard, and each is the second expression that it
prevents.
"""
function offset_reads(directory)
    found = Dict{String, Int}()
    # Per file: the methods that read. `name` is the function of a method, and `type` the
    # type of one of its arguments.
    typed = Dict(
        "src/datamodel/geometry.jl" => function (name, type)
            return syntax_name(kind(type) == K"curly" ? type[1] : type) == (:Offset,)
        end,
        "src/datamodel/blueprint.jl" => function (name, type)
            name == (:make_blueprint,) || return false
            # The region itself, or the one under a terminal or a resolved part.
            while kind(type) == K"curly" &&
                syntax_name(type[1]) in ((:Terminal,), (:CablePart,))
                type = kind(type[2]) == K"<:" ? type[2][1] : type[2]
            end
            return kind(type) == K"curly" && syntax_name(type[1]) == (:Region,) &&
                   kind(type[2]) == K"<:" && syntax_name(type[2][1]) == (:Offset,)
        end)
    for base in ("src", "ext"), (path, _, names) in walkdir(joinpath(directory, base)),
        name in names
        file = joinpath(path, name)
        endswith(file, ".jl") || continue
        source = relative(file, directory)
        visit(parse_source(file)) do node
            if haskey(typed, source) &&
               kind(node) in (K"function", K"=") && numchildren(node) == 2
                signature = node[1]
                while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
                    signature = signature[1]
                end
                if kind(signature) == K"call"
                    for argument in children(signature)[2:end]
                        kind(argument) == K"::" &&
                            typed[source](syntax_name(signature[1]), last_child(argument)) &&
                            return false
                    end
                end
            end
            if kind(node) == K"." && numchildren(node) == 2 &&
               JuliaSyntax.sourcetext(node[2]) == "t"
                count!(found, string(relative(file, directory), " | ", JuliaSyntax.source_line(node)))
            end
            return true
        end
    end
    return found
end

"""
    dimension_methods(directory, shapes)

`no distance across on a concrete shape`: the methods of `dimension` that take a member of
`shapes` first.

# Measures

Each method definition of `dimension`, qualified or not, short or long, in the `.jl` files
under `src/` and `ext/` of `directory`. The files are those that git tracks or would add, and
every file outside a git work tree. A definition counts when the annotation of its first
positional argument contains a member of `shapes` anywhere, as in `Circle`, `Circle{T}`,
`DataModel.Circle`, `Vector{Circle}`, `Type{Circle}` or `Union{Annulus, Ellipse}`.
`architecture.jl` passes the concrete subtypes of `AbstractShape` that `DataModel` names:
`Annulus`, `ArcPolygon`, `Circle`, `Ellipse`, `PerforatedShape`, `Polygon`, `Rectangle` and
`Sector`.

The key is `"<file>:<line> | <text>"`, and the count is 1. The text is the whole definition
as written, its body included, over several lines for a long form. After a macro, as in
`@inline dimension(shape::Ellipse) = 1`, it opens with the space before the definition.

The guard reads the name `dimension` and the first annotation as written, and it reads
quoted code. It does not read a type variable bounded by a member of `shapes`, as in
`dimension(shape::T) where {T <: Circle}`. A member at a later position or in a keyword
passes, and so does an argument without a type. Nor does the guard read a function of
another name that computes the distance across, or another geometric quantity such as an
area.

# Failure it prevents

The distance across, computed by a method on one type beside the computation over the
contour: two expressions that can disagree. `dimension(shape::AbstractShape)` in
`src/datamodel/contour.jl` computes it as `dimension(Contour(shape))` for every subtype of
`AbstractShape`. Around an annulus of radii 2 mm and 10 mm, `ro - ri` gives the same 8 mm.
Around a sector of the same radii and a span of π/6, it gives 8 mm, and the contour gives
1.4 mm.

# Exemptions

The guard skips each annotation in which `shapes` has no member, such as `AbstractShape` or
the type of a curve. The methods of `dimension` on `Segment`, `Arc`, `EllipticArc` and
`Contour{T}` in `src/basegeometry/contour.jl` are such methods.

# A hit asks

Find what the reported method computes.

- The distance across, from the fields of its type: remove the method, so that every
  consumer reads the computation over the contour.
- A method that describes the same region as the computation over the contour at every
  input. It reads the fields of its own type, and a test holds it against the contour. This
  guard reports it all the same: bring the hit to the maintainers.

Do not compute the distance across under another name, or annotate the argument with a type
variable, to pass this guard. The second expression stays.
"""
function dimension_methods(directory, shapes)
    found = Dict{String, Int}()
    for base in ("src", "ext"), file in repository_files(joinpath(directory, base))

        endswith(file, ".jl") || continue
        visit(parse_source(file)) do node
            if kind(node) in (K"function", K"=") && numchildren(node) == 2
                signature = node[1]
                while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
                    signature = signature[1]
                end
                if kind(signature) == K"call" &&
                   !isempty(syntax_name(signature[1])) &&
                   last(syntax_name(signature[1])) == :dimension &&
                   numchildren(signature) >= 2 &&
                   kind(signature[2]) == K"::" &&
                   numchildren(signature[2]) in (1, 2)
                    argument = signature[2]
                    visit(argument[numchildren(argument)]) do annotation
                        if kind(annotation) == K"Identifier" && annotation.val in shapes
                            entry = string(relative(file, directory), ":",
                                JuliaSyntax.source_line(node), " | ", JuliaSyntax.sourcetext(node))
                            found[entry] = 1
                        end
                        return true
                    end
                end
            end
            return true
        end
    end
    return found
end

"""
    distances_across(directory)

`no distance across outside dimension and sector mesh targets`: the distances across that the
code of the extensions writes by hand.

# Measures

The guard reads four forms of expression in the `.jl` files under `ext/` of `directory`.
The files are those that git tracks or would add, and every file outside a git work tree.

- A call of `getBoundingBox`, qualified or not, such as `gmsh.model.getBoundingBox(2, 1)`.
- `a.ro - b.ri`, a difference of two field accesses, `ro` first and `ri` second.
- `min(a.w, b.h)` or `min(a.h, b.w)`, with two arguments.
- `2 * a.r`, `a.r * 2`, `*(2, a.r)` or `2a.r`, with the integer literal `2`.

The key is `"<file>:<line> | <text>"`, with the text of the expression as written. After a
comma, as in `(2 * a.r, 2 * b.r)`, the text opens with the space before it. The count is the
number of such expressions with that text at that line.

The guard reads the spelling of the fields and resolves no type, so `a.ro - b.ri` counts on
any two values. It reads quoted code. It does not read `src/`, or the same quantity written
another way: `a.ri - a.ro`, `ro - ri` on locals, `Base.min`, a `min` of three arguments,
`minimum`, `2.0 * a.r`, `2 .* a.r`, or a product of three factors such as `2 * a.r * k`.

# Failure it prevents

A distance across written by hand in the code of an extension beside `dimension(shape)`, the
computation over the contour: two expressions that can disagree. `getBoundingBox` gives a
bound beside the exact value. `section(x::Annulus, shape::AbstractShape, …)` in
`ext/LineCableModelsGmshExt/geometry.jl` takes the thickness of an annulus as
`w = dimension(shape)`.

# Exemptions

Each method of `section`, qualified or not, whose first positional argument has the
annotation `Sector` exactly, with a name or without: `section(x::Sector, …)` or
`section(::Sector, …)`. The guard skips the whole method, the functions inside it included.
The methods of `section` on a `Sector` in `ext/LineCableModelsGmshExt/geometry.jl` are such
methods. They take the sides of the rectangle that a sector bends as `x.ro - x.ri` and
`x.span * (x.ro + x.ri) / 2`.

The guard does not exempt `Sector{T}`, `DataModel.Sector`, `Union{Sector, Annulus}`, a
`Sector` at a later position, or a method of `dimension`.

# A hit asks

Find which quantity the reported expression computes.

- The distance across, the thickness of a layer or the smaller side of a strip: read
  `dimension`, the computation over the contour.
- Another quantity under the same spelling: the guard reads the spelling and reports it.
  Bring the hit to the maintainers.

Do not write the distance across in a form that this guard does not read, such as
`2.0 * a.r` or a product of three factors. It is still a second expression.
"""
function distances_across(directory)
    found = Dict{String, Int}()
    for file in repository_files(joinpath(directory, "ext"))
        endswith(file, ".jl") || continue
        visit(parse_source(file)) do node
            if kind(node) in (K"function", K"=") && numchildren(node) == 2
                signature = node[1]
                while kind(signature) in (K"where", K"::") && numchildren(signature) == 2
                    signature = signature[1]
                end
                if kind(signature) == K"call" &&
                   !isempty(syntax_name(signature[1])) &&
                   last(syntax_name(signature[1])) == :section &&
                   numchildren(signature) >= 2 && kind(signature[2]) == K"::" &&
                   syntax_name(last_child(signature[2])) == (:Sector,)
                    return false
                end
            end
            rejected = calls(node, (:getBoundingBox,))
            operands = binary(node)
            if operands !== nothing
                operator, left, right = operands
                if syntax_name(operator) == (:-,)
                    rejected |= kind(left) == K"." && kind(right) == K"." &&
                                syntax_name(last_child(left)) == (:ro,) &&
                                syntax_name(last_child(right)) == (:ri,)
                elseif syntax_name(operator) == (:min,)
                    rejected |= kind(left) == K"." && kind(right) == K"." &&
                                ((syntax_name(last_child(left)) == (:w,) &&
                                  syntax_name(last_child(right)) == (:h,)) ||
                                 (syntax_name(last_child(left)) == (:h,) &&
                                  syntax_name(last_child(right)) == (:w,)))
                elseif syntax_name(operator) == (:*,)
                    for (literal, field) in ((left, right), (right, left))
                        rejected |= kind(literal) == K"Integer" && literal.val == 2 &&
                                    kind(field) == K"." &&
                                    syntax_name(last_child(field)) == (:r,)
                    end
                end
            elseif kind(node) == K"juxtapose" && numchildren(node) == 2
                for (literal, field) in ((node[1], node[2]), (node[2], node[1]))
                    rejected |= kind(literal) == K"Integer" && literal.val == 2 &&
                                kind(field) == K"." &&
                                syntax_name(last_child(field)) == (:r,)
                end
            end
            rejected && count!(found,
                string(relative(file, directory), ":",
                    JuliaSyntax.source_line(node), " | ", JuliaSyntax.sourcetext(node)))
            return true
        end
    end
    return found
end

const UNHYGIENIC = (:tempdir, :mktempdir, :tempname, :homedir)

"""
    file_hygiene(files, directory)

File hygiene: the references in `files` to the functions of Julia that give a temporary
folder, a temporary path or the home folder.

# Measures

Each reference to `tempdir`, `mktempdir`, `tempname` or `homedir`, counted per file and
name under the key `"<file> | <name>"`. A call counts, and so does the name passed as a
value or qualified, as in `Base.tempname`. An import, a local or a keyword of that name
counts too, and so do the symbol `:tempdir` and an interpolation in a string.

The guard reads these four names and no other way to the home folder, a temporary folder or
the source tree. `mktemp`, `expanduser("~")`, `ENV["HOME"]`, `pkgdir` and `@__DIR__` pass.
It does not read where the package writes.

# Failure it prevents

A file that the package writes to the home folder or to a temporary folder lies outside the
path that the caller gives. It also lies outside the `.linecablemodels/<kind>` folder of
the current directory, where the package writes when the caller does not give a path.
`directory(problem)` of the Gmsh extension returns the run directory of a problem under
`.linecablemodels/fem` of the current directory.

# Exemptions

The guard exempts nothing.

# A hit asks

Find what the code writes at that place. Write it to the path that the caller gives, else
under `.linecablemodels/<kind>` of the current directory. `directory(problem)` does so for
a run of the Gmsh extension.

Do not reach these folders another way. `expanduser("~")`, `ENV["HOME"]` and `pkgdir` pass
this guard, and they lead to the home folder or to the source tree. Bring the hit to the
maintainers when the code does not write there.
"""
function file_hygiene(files, directory)
    found = Dict{String, Int}()
    for file in files
        visit(parse_source(file)) do node
            kind(node) == K"Identifier" && node.val in UNHYGIENIC &&
                count!(found, string(relative(file, directory), " | ", node.val))
            return true
        end
    end
    return found
end

const APPROXIMATE = (:isapprox, :≈, :≉)
const TOLERANCES = (:rtol, :atol)

"""
    default_tolerances(files, directory)

Default tolerances: the comparisons of `files` by `isapprox`, `≈` or `≉` that do not write
a tolerance.

# Measures

Each reference to `isapprox`, `≈` or `≉`, counted per file and line under the key
`"<file>:<line> | <name>"`. A call counts, infix or prefix, broadcast or not. A name passed
as a value counts too, as in `map(isapprox, as, bs)` or `all(≈(a), bs)`. The guard reads
quoted code. The testset passes the `.jl` files under `src/` alone.

A reference passes when it is the callee of a prefix call that writes `rtol` or `atol`,
whatever the value. The guard does not read which tolerance the call writes, or whether a
decision uses `nominal` values and `tolerance`. Nor does it read a comparison with `abs`,
such as `abs(a - b) <= 1e-8`.

# Failure it prevents

An `isapprox` at its default tolerance compares two lengths relative to the larger one,
and not within `tolerance`, the one tolerance of the package. The radii 1 mm and 1 mm +
0.1 nm lie within `tolerance(1.0e-3)`, and `isapprox` returns `false` for them.
`validate(annulus::Annulus)` compares its radii on `nominal` values within
`tolerance(ro)`.

# Exemptions

- The callee of a prefix call that writes `rtol` or `atol`, before or after the semicolon,
  with any value. `isapprox(a, b; atol)` and `≈(a, b; atol = 1e-9)` pass, and so does the
  broadcast `isapprox.(a, b; atol = 1)`.
- The example of a docstring, and every other string: a string is text, and the guard
  reads code.

Some forms look exempt, and the guard reports them: `isapprox(a, b; kw...)`, a call that
writes another keyword, such as `nans = true`, and the broadcast `a .≈ b`.

# A hit asks

Find what the comparison decides.

- A contact, a containment or a tie between two lengths: decide it on `nominal` values
  within `tolerance`, as `validate(annulus::Annulus)` does.
- Any other comparison: write its tolerance at the call, with `rtol` or `atol`.

Do not write a tolerance only to pass this guard. Any `rtol` or `atol` passes, and a tie
between two lengths still needs `tolerance`. Bring the hit to the maintainers when the
comparison needs the default tolerance of `isapprox`.
"""
function default_tolerances(files, directory)
    found = Dict{String, Int}()
    for file in files
        visit(parse_source(file)) do node
            kind(node) == K"Identifier" && node.val in APPROXIMATE || return true
            callee, call = node, node.parent
            while call !== nothing && kind(call) in (K".", K"quote")
                callee, call = call, call.parent
            end
            call !== nothing && kind(call) in (K"call", K"dotcall") &&
                is_prefix_call(call) && call[1] === callee &&
                any(in(TOLERANCES), tuple_keys(call)) && return true
            count!(found,
                string(
                    relative(file, directory), ":", JuliaSyntax.source_line(node), " | ",
                    node.val))
            return true
        end
    end
    return found
end

function upper(T)
    T isa TypeVar ? upper(T.ub) :
    T isa Core.TypeofVararg ? (isdefined(T, :T) ? upper(T.T) : Any) : T
end

type_name(T) = (T = Base.unwrap_unionall(T); T isa DataType ? nameof(T) : nothing)

# The functions, types and constants that a module defines, by name. A const binding of a
# function that another module owns is a name the module defines.
function definitions(M::Module)
    found = Dict{Symbol, Any}()
    for name in names(M; all = true)
        (startswith(string(name), "#") || name in (:eval, :include) ||
         name === nameof(M)) && continue
        isdefined(M, name) || continue
        value = getfield(M, name)
        value isa Module && continue
        owner = value isa Function ? value_owner(value) :
                value isa Type && type_name(value) === name ? type_owner(value) :
                isconst(M, name) ? Base.binding_module(M, name) : nothing
        alias = value isa Function && isconst(M, name) && Base.binding_module(M, name) === M
        (owner === M || alias) && (found[name] = value)
    end
    return found
end

# The function or type whose method `m` is. A keyword sorter belongs to its
# function, and a method of a nested function to the type of that function.
function method_subject(m::Method)
    signature = Base.unwrap_unionall(m.sig).parameters
    F = Base.unwrap_unionall(signature[1])
    F isa DataType || return nothing
    F === typeof(Core.kwcall) && length(signature) >= 3 &&
        (F = Base.unwrap_unionall(signature[3]); F isa DataType || return nothing)
    if F.name === Type.body.name
        T = F.parameters[1]
        T = Base.unwrap_unionall(T isa TypeVar ? T.ub : T)
        return T isa DataType ? T.name.wrapper : nothing
    end
    return isdefined(F, :instance) ? F.instance : F.name.wrapper
end

# The root module, a top-level core submodule or a top-level extension module.
function top_owner(tree::PackageTree, m::Module)
    while m !== tree.root && parentmodule(m) !== m && parentmodule(m) !== tree.root &&
              parentmodule(m) in tree.modules
        m = parentmodule(m)
    end
    return m
end

# The texts of the checkout's `.jl` files under `directory`, by path, except those under
# `excluded` subdirectories.
function test_sources(directory; excluded = ())
    texts = Dict{String, String}()
    for file in repository_files(directory)
        endswith(file, ".jl") &&
            !any(x -> inside(file, joinpath(directory, x)), excluded) &&
            (texts[file] = read(file, String))
    end
    return texts
end

# The paths of the texts that name `name`, sorted.
function naming(texts, name)
    pattern = Regex("(?<![\\w!@])\\Q" * string(name) * "\\E(?![\\w!])")
    return sort!([path for (path, text) in texts if occursin(pattern, text)])
end

function commons_module(tree::PackageTree)
    (C = isdefined(tree.root, COMMONS) ?
         getfield(tree.root, COMMONS) : nothing;
        C isa Module ? C : nothing)
end

# The grammar and the user API of Commons. The grammar is the Commons functions with a method
# defined outside Commons and the Commons abstract types with a subtype defined outside
# Commons. The user API is the Commons names that the root module exports or declares public.
function commons_roles(methods, tree::PackageTree, C::Module, defined)
    functions = IdDict{Any, Symbol}(value => name
    for (name, value) in defined
    if value isa Function)
    abstracts = IdDict{Any, Symbol}(value => name
    for (name, value) in defined
    if value isa Type && isabstracttype(Base.unwrap_unionall(value)))
    grammar = Set{Symbol}()
    for m in methods
        within(m.module, C, tree.root) && continue
        name = get(functions, method_subject(m), nothing)
        name === nothing || push!(grammar, name)
    end
    for M in tree.modules
        within(M, C, tree.root) && continue
        for value in values(definitions(M))
            value isa Type || continue
            T = Base.unwrap_unionall(value)
            T isa DataType || continue
            S = supertype(T)
            while S !== Any
                name = get(abstracts, S.name.wrapper, nothing)
                name === nothing || push!(grammar, name)
                S = supertype(S)
            end
        end
    end
    api = Set(name
    for (name, value) in defined
    if Base.ispublic(tree.root, name) &&
       isdefined(tree.root, name) && getfield(tree.root, name) === value)
    return grammar, api
end

# The owners outside Commons whose methods use each Commons name, directly or through
# the `public` Commons definitions. Macros are used where source code calls them.
function commons_owners(methods, tree::PackageTree, C::Module, defined, public, homes)
    name_of = IdDict{Any, Symbol}(value => name for (name, value) in defined)
    # Owners of every Commons value, nested functions and keyword bodies included.
    owners = IdDict{Any, Set{Module}}(value => Set{Module}() for value in values(defined))
    # The Commons values that each Commons method subject references.
    references = IdDict{Any, Base.IdSet{Any}}()
    unnamed(value) = !haskey(name_of, value) && (value isa Function &&
                      within(parentmodule(typeof(value)), C, tree.root) ||
                      value isa Type && value <: Function &&
                      within(parentmodule(value), C, tree.root))
    function use!(M::Module, @nospecialize(subject), @nospecialize(value))
        haskey(name_of, value) || unnamed(value) || return
        if within(M, C, tree.root)
            subject === nothing || subject === value ||
                push!(get!(Base.IdSet{Any}, references, subject), value)
        elseif haskey(name_of, value)
            push!(owners[value], top_owner(tree, M))
        end
    end
    # Loops instead of anonymous functions: an anonymous function compiles once
    # per type it receives.
    for m in methods
        subject = method_subject(m)
        use!(m.module, subject, subject)
        types = Base.IdSet{DataType}()
        for p in Base.unwrap_unionall(m.sig).parameters[2:end]
            mentioned!(types, p)
        end
        for T in types
            use!(m.module, subject, T.name.wrapper)
        end
        code = lowered_code(m)
        code === nothing && continue
        for value in referenced_values(code)
            use!(m.module, subject, value)
        end
    end
    # Supertypes and field types of every package type.
    for M in tree.modules, value in values(definitions(M))

        T = value isa Type ? Base.unwrap_unionall(value) : nothing
        T isa DataType || continue
        related = Base.IdSet{DataType}()
        S = supertype(T)
        while S !== Any
            push!(related, S)
            S = supertype(S)
        end
        if isstructtype(T)
            for F in Base.datatype_fieldtypes(T)
                mentioned!(related, F)
            end
        end
        for S in related
            use!(M, value, S.name.wrapper)
        end
    end
    macros = Set(name for name in keys(defined) if startswith(string(name), "@"))
    for file in source_files(tree.directory)
        isempty(macros) && break
        home = nearest_home(homes, file)
        home === nothing && continue
        M = first(homes[home])
        visit(parse_source(file)) do node
            kind(node) == K"macrocall" && numchildren(node) > 0 || return true
            name = syntax_name(node[1])
            !isempty(name) && last(name) in macros && use!(M, nothing, defined[last(name)])
            return true
        end
    end
    # Public definitions pass their owners to what they use, also through
    # their nested functions and keyword bodies. Private definitions pass none.
    changed = true
    while changed
        changed = false
        for (subject, targets) in references
            haskey(name_of, subject) && name_of[subject] ∉ public && continue
            from = get!(Set{Module}, owners, subject)
            for target in targets
                to = get!(Set{Module}, owners, target)
                issubset(from, to) && continue
                union!(to, from)
                changed = true
            end
        end
    end
    return Dict(name => owners[value] for (name, value) in defined)
end

"""
    commons_admission(methods, tree, homes)

Commons admission: what the module `Commons` of `tree` defines, against four criteria.

# Measures

The guard reads the functions, macros, types and `const` bindings that `Commons` defines.
Each one counts under the key `"<name> | <criterion>"`, with the count 1, for each criterion
that it fails.

- `public`: Commons exports it or declares it public.
- `docstring`: it has a docstring.
- `tests`: a `.jl` file of the checkout under `test/commons` contains its name as a whole
  word. The guard reads the text, and a comment with the name passes.
- `owners`: the methods of two owners use it, unless it is grammar or user API. Grammar is
  a Commons function with a method outside Commons, or a Commons abstract type with a
  subtype outside it. User API is a definition that the root module exports or declares
  public. An owner is the root module or a submodule directly under it.

The methods of `nominal` in three extensions make it grammar. An extension is never an
owner.

A module uses a definition through a method of it, or through its name in a signature or
in lowered code. Types use their supertypes and the types of their fields. A call of a macro
by its name, in a file under the home of a module, counts for that module. The owners of a
public Commons definition also count for the Commons definitions that it uses, its anonymous
functions and keyword bodies included. Those of a private definition stay with it.

# Failure it prevents

Every module can read Commons. A definition there that one module alone uses is code of that
module outside its home. Any other module can come to depend on it. A Commons definition
without a public declaration, a docstring or a test of its own changes with no notice to the
modules that use it. Commons exports and documents `tolerance(x::Real)`, and
`test/commons/commons.jl` calls it. BaseGeometry, DataModel and Engine use it.

# Exemptions

- A tree whose root module has no module `Commons`.
- A name that Commons imports, a submodule, a global without `const`, `eval`, `include`, a
  name that starts with `#` and the name `Commons` itself.
- A use through a private Commons definition, whose owners count for that definition
  alone.

# A hit asks

Find the criterion of the key.

- `public`: export the name from Commons, or declare it public there with `public`.
- `docstring`: write its docstring.
- `tests`: write a test under `test/commons/` that uses it.
- `owners`: find the modules whose methods use it. When one module uses it, or one module
  and an extension, move the definition into that module.

Do not write the name in a comment of a test to pass this guard. A comment passes, and the
definition still has no test. Bring the hit to the maintainers when no module uses the
definition, or an extension alone. Whether it is user API of the root module is theirs to
decide.
"""
function commons_admission(methods, tree::PackageTree, homes)
    found = Dict{String, Int}()
    C = commons_module(tree)
    C === nothing && return found
    defined = definitions(C)
    grammar, api = commons_roles(methods, tree, C, defined)
    public = Set(name for name in keys(defined) if Base.ispublic(C, name))
    users = commons_owners(methods, tree, C, defined, public, homes)
    tests = test_sources(joinpath(tree.directory, COMMONS_TESTS))
    for name in keys(defined)
        owners = count(in(tree.core), users[name])
        for (criterion, met) in (("public", name in public),
            ("docstring", Base.Docs.hasdoc(C, name)),
            ("owners", name in grammar || name in api || owners >= 2),
            ("tests", !isempty(naming(tests, name))))
            met || (found[string(name, " | ", criterion)] = 1)
        end
    end
    return found
end

function reserving(vocabulary, name)
    for (owner, (_, pattern)) in vocabulary
        occursin(pattern, string(name)) && return owner
    end
    return nothing
end

"""
    reserved_vocabulary(files, directory, vocabulary)

Reserved vocabulary: the names that the functions and the assignments of `files` define,
against the names that `vocabulary` reserves.

# Measures

For each reserving name, `vocabulary` gives a home under `directory` and a pattern of the
names that it reserves. `architecture.jl` passes `VOCABULARY`. With the home
`src/engine/constants`, `ε₀` and `μ₀` reserve names such as `eps0`, `EPS0`, `epsilon_0`,
`ε0`, `mu0` and `vacuum_permittivity`, alone or after a prefix and an underscore, as in
`relative_mu0`. With the home `src/engine/reductions`, `transposition!` reserves each name
that contains `transpos`, and `eliminate!` each name that contains `kron`. These two
patterns match the case, and `Kron` passes.

In a file outside the home of the reserving name, the guard counts each of these forms
under the key `"<file> | <name>"`:

- A function definition, short or long, or a declaration `function eps0 end`, by the last
  part of its name.
- The target of an assignment, typed or not, in a function or at the top level, a `const`
  included. A binding of `let` counts, and so does each name that a destructuring
  assignment such as `(a, mu0) = …` binds.

The assignment passes when its value is the reserving name or a call of it, qualified or
not, as in `eps0 = ε₀`, `MU0 = Engine.μ₀` or `ε0 = Engine.ε₀(T)`. The guard reads the outer
expression alone, so `epsilon0 = 2 * ε₀` counts.

The guard does not read a parameter, a keyword, a loop variable, a field, a type or a macro.

# Failure it prevents

A definition under a reserved name is a second copy of the quantity or of the operation. A
local `μ0 = 4π * 1e-7` in a formula is a second value of μ₀, and a change of the constant
does not reach it. `src/engine/earthreturn/ametani2009.jl` writes `s * μ₀ / (2π)` with the
constant of `src/engine/constants`.

# Exemptions

- A file under the home of the reserving name.
- An assignment directly inside a call, a tuple, a vector, an index or braces. A keyword
  argument, a default and a key of a named tuple are such assignments. The options of
  `src/engine/formulation.jl` contain the keys `kron` and `transposition`.

# A hit asks

Find what the reported name stands for.

- Where it stands for the reserved quantity or operation, use the reserving definition
  itself. Read `ε₀` or `μ₀` where the formula needs the value, and call `transposition!` or
  `eliminate!`.
- Where a local stands for something else, rename the local.
- Where a function or a constant stands for something else, bring the hit to the
  maintainers. Its name is theirs to give.

Do not move the value into a keyword default or a parameter, which this guard does not
read. The quantity still has a second copy there.
"""
function reserved_vocabulary(files, directory, vocabulary)
    found = Dict{String, Int}()
    for file in files
        path = relative(file, directory)
        home(owner) = inside(file, joinpath(directory, first(vocabulary[owner])))
        visit(parse_source(file)) do node
            if kind(node) == K"function"
                name = definition_name(node)
                owner = name isa Symbol ? reserving(vocabulary, name) : nothing
                owner === nothing || home(owner) ||
                    count!(found, string(path, " | ", name))
            elseif kind(node) == K"=" && numchildren(node) == 2 &&
                   !(node.parent !== nothing && kind(node.parent) in NOT_ASSIGNED)
                value = syntax_name(node[2])
                for name in assigned_names(node[1])
                    owner = reserving(vocabulary, name)
                    owner === nothing || home(owner) || calls(node[2], (owner,)) ||
                        (!isempty(value) && last(value) === owner) ||
                        count!(found, string(path, " | ", name))
                end
            end
            return true
        end
    end
    return found
end

function any_node(predicate, node)
    predicate(node) ||
        (!is_leaf(node) && any(child -> any_node(predicate, child), children(node)))
end

# The innermost statement around a node.
function statement(node)
    while node.parent !== nothing && !(kind(node.parent) in (K"block", K"toplevel"))
        node = node.parent
    end
    return node
end

is_pi(node) = kind(node) == K"Identifier" && node.val in (:π, :pi)
function is_number(node)
    kind(node) in (K"Integer", K"Float", K"Float32", K"HexInt", K"OctInt",
        K"BinInt")
end

# `base ^ -7` with a literal 10 in `base`.
function minus_seventh_power(node)
    kind(node) == K"call" && numchildren(node) == 3 || return false
    operator, base,
    exponent = is_prefix_call(node) ?
               (node[1], node[2], node[3]) : (node[2], node[1], node[3])
    return syntax_name(operator) == (:^,) && kind(exponent) == K"Integer" &&
           exponent.val == -7 && any_node(n -> kind(n) == K"Integer" && n.val == 10, base)
end

# Whether `node` is a numeric fingerprint of a vacuum constant: the digits of ε₀, μ₀ or c₀
# before the exponent, or a factor 10⁻⁷ of μ₀ in a statement that names π.
function fingerprint(node)
    if is_number(node)
        text = JuliaSyntax.sourcetext(node)
        kind(node) in (K"Float", K"Float32") &&
            (text = first(split(text, startswith(text, "0x") ? r"p"i : r"[eEf]")))
        digits = filter(isdigit, text)
        any(fingers -> occursin(fingers, digits), ("8854187", "125663706", "299792458")) &&
            return true
        value = node.val
        value isa AbstractFloat &&
        any(factor -> value == oftype(value, factor), (1e-7, 4e-7)) || return false
    else
        minus_seventh_power(node) || return false
    end
    return any_node(is_pi, statement(node))
end

"""
    fingerprints(files, directory, home)

Literal fingerprints: the numbers of `files` outside `home` that write a vacuum constant by
its digits.

# Measures

The guard reads the numeric literals of each file of `files` outside `home`, a directory
under `directory`. `architecture.jl` passes the files of `src/` and `ext/`, and the home of
`ε₀` in `VOCABULARY`, `src/engine/constants`. A fingerprint is one of two forms.

- A literal whose digits before its exponent contain `8854187` from ε₀, `125663706` from
  μ₀ or `299792458` from the speed of light. `2.99792458e8`, `1.25663706212e-6` and
  `299_792_458` are fingerprints, and `8.8541e87` is none.
- A factor of μ₀ = 4π × 10⁻⁷ in a statement that names `π` or `pi`, as in `4π * 1e-7` and
  `4e-7 * π`. The factor is a floating-point literal equal to `1e-7` or `4e-7`. A power
  `10^-7` with an integer 10 in its base is one too.

Each fingerprint counts under the key `"<file>"`.

The guard does not read `4π / 1e7`, a factor in a statement apart from its `π`, or
`2e-7 * log(D / r)` for μ₀/2π.

# Failure it prevents

A vacuum constant written by its digits in a second file is a second value of it. The
copies then differ once one of them changes or loses a digit.
`src/engine/constants/constants.jl`, the one file with fingerprints, defines
`const ε₀ = 8.8541878128e-12` and `const μ₀ = 4π * 1e-7`, and the other files read `ε₀` and
`μ₀`.

# Exemptions

- A file under `home`.
- A number in a string or a comment, such as a docstring that quotes ε₀.

# A hit asks

Find the fingerprints of the reported file and replace each number with the constant, `ε₀`
or `μ₀`. For the speed of light, which has no constant, bring the hit to the maintainers:
the name of a constant is theirs to give. Bring it to them too when the number is no vacuum
constant, such as a tolerance `1e-7` in a statement that names `π`.

Do not write `4π / 1e7`, or a factor in a statement apart from its `π`, to pass this
guard. The value is still a second copy of μ₀.
"""
function fingerprints(files, directory, home)
    found = Dict{String, Int}()
    for file in files
        inside(file, joinpath(directory, home)) && continue
        path = relative(file, directory)
        visit(parse_source(file)) do node
            fingerprint(node) && count!(found, path)
            return true
        end
    end
    return found
end

# A statement `x || throw(...)` or `x && throw(...)`, chains included.
function throw_guard(node)
    kind(node) in (K"||", K"&&") || return false
    while kind(node) in (K"||", K"&&") && numchildren(node) > 0
        node = last_child(node)
    end
    return kind(node) == K"call" && is_prefix_call(node) && syntax_name(node[1]) in THROWS
end

# A body's tokens, without throw guards, with each identifier replaced by
# its role.
function body_tokens(body)
    bytes = Vector{UInt8}(JuliaSyntax.sourcetext(body))
    offset = first(JuliaSyntax.byte_range(body)) - 1
    visit(body) do node
        statement = node === body ||
                    (node.parent !== nothing &&
                     kind(node.parent) in (K"block", K"toplevel"))
        statement && throw_guard(node) || return true
        bytes[JuliaSyntax.byte_range(node) .- offset] .= UInt8(' ')
        return false
    end
    text = String(bytes)
    raw = [(kind(t), JuliaSyntax.untokenize(t, text))
           for t in JuliaSyntax.tokenize(text)
           if !(kind(t) in (K"Whitespace", K"NewlineWs", K"Comment"))]
    tokens = String[]
    for (i, (k, token)) in enumerate(raw)
        if k == K"Identifier" && !Base.isoperator(Symbol(token))
            previous = i > 1 ? raw[i - 1][2] : ""
            next = i < length(raw) ? raw[i + 1][2] : ""
            token = previous == "." ? "FIELD" : next == "(" ? "CALL" : "NAME"
        end
        push!(tokens, token)
    end
    return tokens
end

function shingles(tokens)
    Set(join(view(tokens, i:(i + SHINGLE - 1)), '\x1f')
    for i in 1:(length(tokens) - SHINGLE + 1))
end

function function_bodies(trees)
    found = Tuple{String, Any, Any}[]
    for (path, tree) in trees
        visit(tree) do node
            kind(node) == K"function" && numchildren(node) == 2 &&
                push!(found, (path, node, node[2]))
            return true
        end
    end
    return found
end

"""
    clones(files, methods, tree; share = CLONE_SHARE)

Clones of Commons bodies: the function bodies of `files` that repeat a public body of
Commons.

# Measures

A reference is the body of a method in a file under `src/commons/`, with at least
`CLONE_TOKENS` tokens, under a name that Commons exports or declares public. Grammar is no
reference. As in `commons_admission`, grammar is a Commons function with a method
elsewhere, in an extension too, or a Commons abstract type with a subtype elsewhere.

In the package as it stands, each public body of Commons is grammar or shorter than
`CLONE_TOKENS`.
`tolerance(x::Real)` has 29 tokens, the constructors of `FormulationOptions` and
`ComputationOptions` have 19, and `select`, whose bodies are longer, is grammar.

The guard reads a body as tokens, without its spaces, its comments and its statements
`x || throw(…)` or `x && throw(…)`, `error` and `rethrow` included. Each name becomes its
role, a field, a call or another name, and literals, operators and keywords stay as written.
A copy with every name changed is still a copy.

A candidate is the body of any other definition of `files`, Commons included, short or long,
and the body of an anonymous `function (x) … end`. It counts when its runs of `SHINGLE`
tokens contain `share` of the distinct runs of the reference. The key is
`"<file> | <name> ~ <reference>"`, with `anonymous` for an anonymous function, and the count
is the number of pairs of bodies under it. An anonymous function `x -> …` or a `do` block
counts through the definition around it. At the top level of a module, the guard does not
read it.

# Failure it prevents

A body that repeats a public Commons body is a second implementation of its concept, which
a fix of the Commons body does not reach.
`Base.issubset(B::AbstractShape, A::Ellipse)` in `src/datamodel/contour.jl` compares two
supports within `tolerance(radius)`, a call of the Commons definition.

# Exemptions

- A tree whose root module has no module `Commons`.
- The bodies of grammar, and the bodies that repeat them. A method outside Commons can
  repeat the default method of a Commons function that it extends.
- A private Commons body, a body under `CLONE_TOKENS` tokens, and a body outside
  `src/commons/`, none of which is a reference.

# A hit asks

Find the candidate and the reference of the key.

- Where the candidate computes what the reference computes, replace its code with a call
  of the Commons definition.
- Where the bodies only look alike without their names, bring the hit to the
  maintainers.

Do not split the copy over two bodies so that each repeats less than `share` of the
reference. Together, the bodies still repeat the reference.
"""
function clones(files, methods, tree::PackageTree; share = CLONE_SHARE)
    found = Dict{String, Int}()
    C = commons_module(tree)
    C === nothing && return found
    hooks, _ = commons_roles(methods, tree, C, definitions(C))
    public = Set(name
    for name in names(C; all = true)
    if Base.ispublic(C, name) && name ∉ hooks)
    trees = [(relative(file, tree.directory), parse_source(file)) for file in files]
    bodies = [(path, node, shingles(body_tokens(body)))
              for (path, node, body) in function_bodies(trees)]
    commons = COMMONS_DIRECTORY * "/"
    for (path, reference, body) in function_bodies(trees)
        startswith(path, commons) && definition_name(reference) in public || continue
        tokens = body_tokens(body)
        length(tokens) >= CLONE_TOKENS || continue
        expected = shingles(tokens)
        for (candidate_path, candidate, candidate_shingles) in bodies
            candidate === reference && continue
            count(in(candidate_shingles), expected) >= share * length(expected) &&
                count!(found,
                    string(candidate_path, " | ",
                        something(definition_name(candidate), "anonymous"), " ~ ",
                        definition_name(reference)))
        end
    end
    return found
end

# The names of the types that the files declare.
function declared_types(trees)
    found = Set{Symbol}()
    for (_, tree) in trees
        visit(tree) do node
            if kind(node) in (K"struct", K"abstract", K"primitive")
                name = declared_name(node)
                name === nothing || push!(found, name)
            end
            return true
        end
    end
    return found
end

# The name of the type that a definition constructs, `T(…)` or `T{…}(…)`, or nothing.
function constructed_name(node)
    call = signature_call(node)
    call === nothing && return nothing
    head = call[1]
    kind(head) == K"curly" && numchildren(head) > 0 && (head = head[1])
    name = syntax_name(head)
    return isempty(name) ? nothing : last(name)
end

const SIGNATURE_ABBREVIATIONS = (:TYPEDSIGNATURES, :SIGNATURES)

"""
    constructor_docstrings(files, directory)

Constructor docstrings: the opening of each docstring of a constructor in `files`.

# Measures

Each docstring of a method that constructs a type that `files` declare, before the method
or after `@doc`, under the key `"<file>:<line> | <type>"`. The line is the first of
the docstring, or the line of `@doc`. A struct, an abstract type and a primitive type count
as declared types. A constructor is a definition whose name is its type, `T(…)` or
`T{…}(…)`, qualified or not, short or long, inner or outer.

The docstring passes when its text opens with an interpolation of `TYPEDSIGNATURES` or of
`SIGNATURES`, qualified or not, with or without parentheses. The guard requires one of the
two openings. Text before the interpolation fails, a blank line or an indent included.

The guard reads constructors only, and the docstring of any other function passes, whatever
its opening. It reads the docstring of an inner constructor with `@doc` or without it.

# Failure it prevents

A signature written by hand in a docstring stays as it is when the method changes, and an
interpolation takes the signature from the method. `Offset(t::Real)` opens its docstring
with `TYPEDSIGNATURES`, and the documentation shows the signature of the method.

# Exemptions

- A constructor without a docstring.
- A docstring that is not a plain string literal, such as a `raw` string after `@doc`.
- A method of a callable instance, `(layer::Layer)(x)`, and a method on the type itself,
  `(::Type{Layer})(r)`. Neither definition has the name of the type.
- A constructor of a type that `files` do not declare, such as `Base.Vector(layer::Layer)`.
- The docstring of a binding, `@doc "…" Layer`.

# A hit asks

Find the opening of the reported docstring.

- Open it with an interpolation of `TYPEDSIGNATURES`.
- Where typed signatures obscure the public call, open it with an interpolation of
  `SIGNATURES`.

Bring the hit to the maintainers when neither opening fits the constructor.
"""
function constructor_docstrings(files, directory)
    found = Dict{String, Int}()
    trees = [(relative(file, directory), parse_source(file)) for file in files]
    types = declared_types(trees)
    for (path, tree) in trees
        visit(tree) do node
            kind(node) == K"doc" ||
                kind(node) == K"macrocall" && syntax_name(node[1]) == (Symbol("@doc"),) ||
                return true
            numchildren(node) >= 2 || return true
            text, definition = children(node)[(end - 1):end]
            name = constructed_name(definition)
            name in types && kind(text) == K"string" || return true
            opening = numchildren(text) > 0 ? syntax_name(text[1]) : ()
            !isempty(opening) && last(opening) in SIGNATURE_ABBREVIATIONS ||
                count!(found, string(path, ":", JuliaSyntax.source_line(node), " | ", name))
            return true
        end
    end
    return found
end

# The file and line of each method whose callee is a formula or a formulation: its first
# signature parameter is a subtype of `AbstractFormulation` of `Commons`.
function physics_lines(methods, tree::PackageTree)
    found = Set{Tuple{String, Int}}()
    C = commons_module(tree)
    (C === nothing || !isdefined(C, :AbstractFormulation)) && return found
    A = getfield(C, :AbstractFormulation)
    for m in methods
        F = Base.unwrap_unionall(Base.unwrap_unionall(m.sig).parameters[1])
        F isa DataType && F.name.wrapper <: A || continue
        path = source_path(tree, m.file)
        path === nothing || push!(found, (path, Int(m.line)))
    end
    return found
end

# Whether `node` lies in a method at one of `lines` of `path`, itself included.
function within(node, path, lines)
    while node !== nothing
        kind(node) == K"function" && (path, JuliaSyntax.source_line(node)) in lines &&
            return true
        node = node.parent
    end
    return false
end

"""
    body_clones(files, methods, tree; share = CLONE_SHARE)

Clones of every body: the function bodies of `files` that repeat another body of `files`.

# Measures

The guard reads as tokens the body of each definition of `files`, short or long, and of
each anonymous `function (x) … end`. It reads them as `clones` does. Each name becomes its
role, and a statement `x || throw(…)` or `x && throw(…)` drops out, `error` and `rethrow`
included. A copy with every name changed is still a copy.

`clones` takes its references among the public bodies of Commons from `CLONE_TOKENS`
tokens. This guard takes every body of at least `BODY_TOKENS` tokens as a reference, in any
module. A candidate is any other body, short or long. It counts when its runs of `SHINGLE`
tokens contain `share` of the distinct runs of the reference.

The key is `"<file> | <candidate> ~ <reference>"`, with the file of the candidate. A body
goes under the name of its function, and under `anonymous` for an anonymous function and for
the method of a callable object, such as `(formula::Formula{:left})(x)`. The count is the
number of pairs under the key. Where both copies have at least `BODY_TOKENS` tokens, each
is a reference, and the pair counts under two keys.

The guard reads quoted code. It does not read the body of a macro, and an anonymous function
`x -> …` or a `do` block counts as a part of the body around it. So does an anonymous
`function (x) … end`, which is also a body of its own. The guard reports one of at least
`BODY_TOKENS` tokens inside a body that is no copy against the body around it, which
contains all its runs.

In the package as it stands, the bodies that another body repeats outside the two
admissions have fewer than `BODY_TOKENS` tokens. The largest have 87: the constructors
`Sector(ri::Real, ro::Real, …)` in `src/datamodel/geometry.jl` and
`EllipticArc(at::Placement, …)` in `src/basegeometry/contour.jl`, each of which
`Base.map(f, rectangle::Rectangle)` repeats.

# Failure it prevents

A computation written in two bodies is two implementations of one concept, and a fix of one
body does not reach the other. `section(x::PerforatedShape, …)` in
`ext/LineCableModelsGmshExt/geometry.jl` returns `section(x.outer, …)`: a perforated region
takes the mesh parameters of its outer region by a call, with no copy of that body.

# Exemptions

- A body under `BODY_TOKENS` tokens as a reference. It is still a candidate.
- A pair of constructors, each the body of a definition `T(…)` or `T{…}(…)` of a type that
  `files` declare, of one type or of two. The keyword constructors `CoaxialFormulation` and
  `FEM` in `src/engine/formulation.jl` are such a pair, at 141 tokens.
- A pair of bodies in methods whose callee is a formula or a formulation, the functions
  inside such a method included. The callee is a subtype of `AbstractFormulation` of
  Commons. The methods of the earth-return formulas under `src/engine/earthreturn/` form
  such pairs, at 146 to 328 tokens. This admission needs a Commons module that defines
  `AbstractFormulation`.

An admission takes both bodies of the pair. A constructor beside a function that constructs
nothing counts. So does a body of a formula method beside a method that takes a formula as
an argument, `f(formula::Formula, x)`, which is no method of a formula.

# A hit asks

Find the candidate in the reported file and the reference by its name.

- Bodies that compute one thing for two types: write the computation once as a method of a
  function that exists, and let dispatch select it.
- A block of one body repeated in the other: call the function that computes it, or make it
  a method of a function that exists.
- A reference that is a function inside the candidate, or the reverse: the two are one
  body. Bring the hit to the maintainers.

Never write the repeated block as a function under a new name, which is for the maintainers
to give. Do not split a body below `BODY_TOKENS` tokens to pass this guard: the two bodies
still compute one thing.
"""
function body_clones(files, methods, tree::PackageTree; share = CLONE_SHARE)
    found = Dict{String, Int}()
    trees = [(relative(file, tree.directory), parse_source(file)) for file in files]
    types = declared_types(trees)
    lines = physics_lines(methods, tree)
    bodies = [(path, node, body_tokens(body))
              for (path, node, body) in function_bodies(trees)]
    sets = [shingles(tokens) for (_, _, tokens) in bodies]
    constructors = [constructed_name(node) in types for (_, node, _) in bodies]
    physics = [within(node, path, lines) for (path, node, _) in bodies]
    for (i, (path, reference, tokens)) in enumerate(bodies)
        length(tokens) >= BODY_TOKENS || continue
        for (j, (candidate_path, candidate, _)) in enumerate(bodies)
            j == i && continue
            ((constructors[i] && constructors[j]) || (physics[i] && physics[j])) && continue
            count(in(sets[j]), sets[i]) >= share * length(sets[i]) || continue
            count!(found,
                string(candidate_path, " | ",
                    something(definition_name(candidate), "anonymous"), " ~ ",
                    something(definition_name(reference), "anonymous")))
        end
    end
    return found
end

function definition_node(trees, file, line, name)
    tree = get!(() -> parse_source(file), trees, file)
    found = nothing
    visit(tree) do node
        kind(node) == K"function" && JuliaSyntax.source_line(node) == line &&
            definition_name(node) === name && (found = node)
        return found === nothing
    end
    return found
end

function argument_name(node)
    kind(node) == K"Identifier" && return node.val
    kind(node) in (K"::", K"=") && numchildren(node) == 2 && return argument_name(node[1])
    kind(node) == K"..." && numchildren(node) == 1 &&
        (name = argument_name(node[1]); return name === nothing ? nothing : (name, :...))
    return nothing
end

function forwarded_name(node)
    kind(node) == K"=" && numchildren(node) == 2 && kind(node[2]) == K"Identifier" &&
        argument_name(node[1]) === node[2].val && return node[2].val
    kind(node) == K"..." && numchildren(node) == 1 &&
        (name = forwarded_name(node[1]); return name === nothing ? nothing : (name, :...))
    return kind(node) == K"Identifier" ? node.val : nothing
end

# Positional and keyword argument names of a call, by `name`.
function call_arguments(call, name)
    positional, keywords = Any[], Any[]
    for argument in children(call)[2:end]
        if kind(argument) == K"parameters"
            append!(keywords, map(name, children(argument)))
        else
            push!(positional, name(argument))
        end
    end
    return positional, keywords
end

# A body that is one call passing the definition's own arguments, unchanged,
# in order and keywords included.
function forwards(node)
    signature = signature_call(node)
    signature === nothing && return false
    body = node[2]
    kind(body) == K"block" && numchildren(body) == 1 && (body = body[1])
    kind(body) == K"return" && numchildren(body) == 1 && (body = body[1])
    kind(body) == K"call" && is_prefix_call(body) || return false
    own = call_arguments(signature, argument_name)
    passed = call_arguments(body, forwarded_name)
    return !isempty(own[1]) && !any(isnothing, own[1]) && !any(isnothing, own[2]) &&
           own == passed
end

"""
    register_differences(tree, names)

Register: the names that each module of `tree` defines, against the register in `names`.

# Measures

`names` is `test/architecture/names.toml`. The guard reads each module of `tree`, the root
module and the loaded extensions included. It takes the functions (macros included), the
types and the constants that the module defines. The tables `register."<path>".public` and
`register."<path>".private` list names with their meanings, and the guard compares the
two. The path of a module is its path below the root module, such as `Engine.EarthReturn`,
or from its extension module, such as `LineCableModelsGmshExt`. The path of the root module
is empty: its tables are `register."".public` and `register."".private`.

A function counts in the module that first defines it. A method that a module adds to a
function of another module, such as `Base.length`, defines no name. A type counts in the
module that declares it. A `const` counts in its module, also as an alias of a function or
a type of another module, such as `const total = sum`. Each key counts once.

- `"<module> | <name> | unregistered"`: a name that neither table of its module lists.
- `"<module> | <name> | public, registered private"`, or the reverse: a name in the table
  other than its visibility. A name is public when its own module exports it or declares it
  `public`. An export by the root module alone leaves it private.
- `"<module> | <name> | stale"`: a listed name that its module does not define.
- `"<module> | <name> | twice"`: a name in both tables.
- `"<module> | <name> | meaning"`: a meaning that is no text, or only blanks.
- `"<module> | stale module"`: a section whose path no module of `tree` has. A section under
  the name of the root module is one.

The module of a key is its path, and the name of the root module for the root. Of a meaning,
the guard reads only that it is a text that is not blank, so a meaning of several cases
passes. It does not read a global without `const`, a function defined inside a body, or
another table of a section, such as `lifts` or `formulas`.

# Failure it prevents

A name that the register does not list enters a module with no meaning written for it. It
can give a second name to a concept that has one. A line for a name without a definition
gives a meaning to nothing. `register.Commons.public` in `test/architecture/names.toml`
gives `nominal` one meaning, the nominal value of a quantity, for its methods in Commons and
in the extensions.

# Exemptions

- The names that the list `shape.mandated` of `names` holds, `__init__` among them.
- `eval`, `include`, a name that starts with `#`, the name of the module itself and a name
  that the module imports.
- A submodule, which has a section of its own.

# A hit asks

Find the name and the module of the key. A name and each line of `names.toml` are the
maintainers'.

- `unregistered`: where the code fits a registered function or type, make it a method of
  that function or type. Where it fits a function of Base or of another package, make it a
  method of that function. Otherwise bring the hit to the maintainers, who give the name and
  its meaning.
- `stale`: a name leaves the register with its definition. Where the change removed the
  definition, remove its line.
- `twice`, `meaning`, a difference of visibility and `stale module`: bring the hit to the
  maintainers, who keep `names.toml`.

Do not drop the `const` of a constant to pass this guard, which does not read a global
without it: the module still defines the name.
"""
function register_differences(tree::PackageTree, names)
    found = Dict{String, Int}()
    register = get(names, "register", Dict{String, Any}())
    mandated = names["shape"]["mandated"]
    label(path) = path == "" ? module_name(tree, tree.root) : path
    entry(path, name, problem) = (found[join((label(path), name, problem), " | ")] = 1)
    defined = Dict{String, Module}()
    for M in tree.modules
        path = module_path(tree, M)
        defined[path] = M
        section = get(register, path, Dict{String, Any}())
        public, private = get(section, "public", Dict()), get(section, "private", Dict())
        for name in keys(definitions(M))
            key = string(name)
            key in mandated && continue
            listed = haskey(public, key) ? "public" :
                     haskey(private, key) ? "private" :
                     nothing
            listed === nothing && (entry(path, key, "unregistered"); continue)
            visibility = Base.ispublic(M, name) ? "public" : "private"
            visibility == listed ||
                entry(path, key, string(visibility, ", registered ", listed))
        end
    end
    for (path, section) in register
        M = get(defined, path, nothing)
        M === nothing && (found[string(label(path), " | stale module")] = 1; continue)
        names_defined = Set(string(name) for name in keys(definitions(M)))
        public, private = get(section, "public", Dict()), get(section, "private", Dict())
        for (visibility, table) in ("public" => public, "private" => private),
            (key, meaning) in table

            key in names_defined || entry(path, key, "stale")
            visibility == "public" && haskey(private, key) && entry(path, key, "twice")
            meaning isa AbstractString && !isempty(strip(meaning)) ||
                entry(path, key, "meaning")
        end
    end
    return found
end

# The kinds whose children are a body: a definition inside one is local.
const BODIES = (K"function", K"->", K"do", K"let", K"macro")
# The statement lists in which an assignment binds a local.
const STATEMENTS = (K"block", K"local", K"global")

"""
    local_functions(files, directory)

Local functions: the methods that `files` define inside a body, and the locals bound to an
anonymous function.

# Measures

Inside a function body, an anonymous function, a `do` block, a `let` or a macro, at any
depth, the guard reads two forms. Each one counts under the key `"<file> | <name>"`.

- A method definition, short or long. A qualified name counts by its last part, as `show`
  in `Base.show(io::IO, x::Int) = 1`. A method of a callable without a name counts as
  `call`.
- An assignment of an anonymous function, `x -> x` or `function (x) x end`, to a name, with
  or without a type. A plain assignment counts, and so do a `local`, a `global` and the
  binding of a `let`.

A definition under `@eval` inside a function counts, and so does one inside an `if` or a
loop of a function. The guard reads the binding of a name and no other use of an anonymous
function. An anonymous function that a function returns passes, and so does one in a tuple,
a field, a default or a destructuring assignment.

# Failure it prevents

The name of a function defined inside a body is local to that body, and its module does not
bind it. The register of names,
`test/architecture/names.toml`, does not list it, and `register_differences`, which reads
the bindings of each module, does not see it.
`initialize_buffers(formulation, problem, input)` passes its anonymous function to `foldl`,
as in `foldl((buffers, formula) -> initialize_buffers(formula, input, buffers), …)`.

# Exemptions

- Quoted code, `quote … end` or `:(…)`.
- The top level of a module, with its `begin`, `if` and `for` blocks, and the inner
  constructors of a `struct`.
- A declaration without a method, `function g end`, inside a body.

A `let` at the top level of a module is a body, and the guard reads it.

# A hit asks

Find the reported name in its file.

- A method defined inside a body: write its code as an anonymous function at the call that
  takes it. Where a function that exists fits, make the code a method of that function. A
  new function at the top level needs a name, which is for the maintainers to give.
- A local bound to an anonymous function: write the anonymous function at the call that
  takes it.

Do not move the anonymous function into a tuple or a field, which this guard does not read:
it is still not an argument. Bring the hit to the maintainers when neither repair fits.
"""
function local_functions(files, directory)
    found = Dict{String, Int}()
    for file in files
        local_definitions!(
            found, relative(file, directory), parse_source(file), K"toplevel",
            false)
    end
    return found
end

function local_definitions!(found, path, node, parent, inside)
    k = kind(node)
    k == K"quote" && return found
    if inside && k == K"function" && signature_call(node) !== nothing
        name = definition_name(node)
        count!(found, string(path, " | ", name === nothing ? "call" : name))
    elseif inside && k == K"=" && parent in STATEMENTS && numchildren(node) == 2 &&
           anonymous(node[2])
        target = kind(node[1]) == K"::" ? node[1][1] : node[1]
        kind(target) == K"Identifier" && count!(found, string(path, " | ", target.val))
    end
    is_leaf(node) && return found
    for child in children(node)
        local_definitions!(found, path, child, k, inside || k in BODIES)
    end
    return found
end

function anonymous(node)
    kind(node) == K"->" ||
        (kind(node) == K"function" && signature_call(node) === nothing)
end

"""
    forwarders(tree)

Forwarders: the functions of `tree` whose every method passes its own arguments to one call.

# Measures

The guard reads each function that a module of `tree` defines, macros excepted. It reads the
methods of that function whose file lies in the checkout, the methods of the extensions
included. It finds the definition of each in the source by its file, its line and its name.
A function counts when every such definition is one call, after `return` or not, that
passes the method's own arguments unchanged.

- The positional arguments go in the order of the signature, a splat as a splat, and an
  argument with a default by its name.
- The keywords go after a semicolon, in the order of the signature, each as `k` or `k = k`.

The method takes at least one positional argument. The callee is any function, of the
package, of Base or of another package, and each method can call another one. A docstring,
a macro such as `@inline`, a return type and a `where` clause leave a definition as it is.
The key is `"<module> | <function>"`, and each function counts once. The module is its path
below the root module, such as `Engine.EarthReturn`. For an extension, the path starts at
the extension module, and for the root module, the key gives its name.

The guard reads the text of the call and no other second name. A method that swaps two
arguments, drops one or adds a literal passes. So do an infix call such as `x + y` and a
broadcast such as `f.(x)`. A method also passes with its keywords in an order other than the
signature's, or with a keyword after a comma, as in `g(x, k = k)`.

# Failure it prevents

A function whose every method only passes its arguments to one call gives that call a second
name. A reader takes the two names for two concepts, and a method added to the second name
does not reach the calls of the first. `nominal(quantity::Interval) = mid(quantity)` in
`ext/LineCableModelsIntervalArithmeticExt.jl` passes its argument to one call as a method of
`nominal`, a function of Commons whose other methods have other forms.

# Exemptions

- A macro.
- A type, with its constructors, such as `Packing(part::AbstractCablePart) =
  Packing{Circle}(part)`, and the methods of its callable instances.
- A function with a method of another form, in its own module or in an extension.
- A function with no method in the checkout, such as `const total = sum`.
- A function with a method whose definition the lookup does not find. A method that `@eval`
  defines in a loop, under a name that it interpolates, is one. So is each method of a
  `const` alias of a function of the package. The lookup takes the name of the alias, and
  the definition has the name of the function.
- A method without a positional argument, `f(; k) = g(; k)`.

# A hit asks

Find the call that each method of the reported function makes. The function and its line in
`test/architecture/names.toml` are the maintainers', and the lines that this guard checks
state no repair: bring the hit to the maintainers.

Do not reorder the keywords of the call, add a literal to it or write it in an infix form to
pass this guard. The function is still a second name for the call.
"""
function forwarders(tree::PackageTree)
    found = Dict{String, Int}()
    trees = Dict{String, Any}()
    for M in tree.modules, (name, value) in definitions(M)

        value isa Function && !startswith(string(name), "@") || continue
        nodes = [definition_node(trees, normpath(string(m.file)), m.line, name)
                 for m in Base.methods(value) if source_path(tree, m.file) !== nothing]
        !isempty(nodes) && all(node -> node !== nothing && forwards(node), nodes) &&
            count!(found,
                string(
                    module_path(tree, M) == "" ? module_name(tree, M) :
                    module_path(tree, M),
                    " | ",
                    name))
    end
    return found
end

"""
    root_definitions(tree)

Root module: the functions, types and constants that the root module of `tree` defines.

# Measures

The guard counts the names that the root module binds to a definition of its own. Such a
definition is a function or a macro first defined there, a type declared there, or a
`const` binding. A `const` alias of a function or a type of another module counts, such as
`const g = Base.sum` or `const Alias = Vector{Int}`. The key is the name of the root module,
and the count is the number of such names.

The guard reads bindings alone, and no other statement of the root module. A method that
the root module adds to a function of another module is no binding of the root module, and
it passes. So does a global without `const`.

# Failure it prevents

The root module has no position in the order of the submodules, and `direction` does not
read a reference to it or from it. A function that it defines can call every submodule,
and each submodule can call it. Through it, two submodules can then depend on each other.
`src/LineCableModels.jl` includes the submodules and imports each name that it exports from
its owner, as `using .Materials: Material, material`.

# Exemptions

- A name that the root module imports.
- A submodule, a name that starts with `#`, and the name of the root module itself.
- `eval` and `include`, which Julia defines in each module.

# A hit asks

Find the concept of each reported name.

- A function, a type or a constant of the concept of a submodule: define it in that
  submodule. Then import it in the root module, and export it or declare it public there.
- For any other concept, bring the hit to the maintainers.

Do not drop the `const` of a constant to pass this guard. A global without `const` passes,
and it is still a definition of the root module.
"""
function root_definitions(tree::PackageTree)
    n = length(definitions(tree.root))
    return n == 0 ? Dict{String, Int}() : Dict(module_name(tree, tree.root) => n)
end

boxes(x::GlobalRef) = x.mod === Core && x.name === :Box
boxes(x::Expr) = any(boxes, x.args)
boxes(_) = false

# A method of `Core.kwcall`, which sorts the keywords of a call into its keyword body.
sorts(m::Method) = Base.unwrap_unionall(m.sig).parameters[1] === typeof(Core.kwcall)

# The method that each keyword body among `methods` belongs to, by the body: the method
# with keywords and the positional arguments, whose last call is its body, not the keyword
# sorter.
function keyword_bodies(methods)
    found = IdDict{Any, Method}()
    for m in methods
        (sorts(m) || isempty(Base.kwarg_decl(m))) && continue
        body = Base.bodyfunction(m)
        body === nothing || (found[body] = m)
    end
    return found
end

# The method that `m` is the keyword body of, or `m`.
keyword_method(m::Method, bodies) = get(bodies, method_subject(m), m)

# Whether a method constructs an instance of a type.
function constructs(m::Method)
    F = Base.unwrap_unionall(Base.unwrap_unionall(m.sig).parameters[1])
    return F isa DataType && F.name === Type.body.name
end

"""
    boxed_captures(methods, tree)

Boxed captures: the methods in `methods` whose lowered code contains a `Core.Box`.

# Measures

An anonymous function, a `do` block or a generator can capture a local of its method.
Julia lowers the local into a `Core.Box` when the method assigns it in more than one place.
A second assignment after the capture, before it or inside the anonymous function boxes it,
and so does an assignment in each branch of an `if`.

The guard reads the lowered code of each method in `methods`, the keyword bodies and the
methods of anonymous functions included. Each method with a `Core.Box` counts once
under the key `"<module> | <function> | <file>"`. A keyword body counts under its function,
and a method of a function of Base under the name of that function. An anonymous function
counts under the name that Julia generates for it, such as `#7`. `architecture.jl` passes
the methods of the package and of its loaded extensions.

The guard reads the box alone, before inference. It does not read the other losses of a
type, such as a `Ref{Any}`, a state first set to `nothing` or a type found inside a loop.

# Failure it prevents

A `Core.Box` stores its value as `Any`. Inference loses the type of the captured variable.
Each read of it, in the method and in the anonymous function, is a dispatch at run time.
`Material(media, f)` in `src/materials/Materials.jl` assigns `values` once, and then
`foldl((merged, medium) -> Material(merged, medium, values...), media)` captures it
without a box.

# Exemptions

- A method without lowered code, such as a generated function.
- A local that the method assigns once, from an `if` or a ternary too, and a local that
  `let` binds again before the capture.
- A captured `Ref` whose contents change, as in `total[] += value`.

# A hit asks

Find the captured variable that the method assigns in more than one place. Decide its
value, allocate, then loop.

- Where the anonymous function accumulates a value, compute the value with a loop or a
  reduction such as `sum` before the capture.
- Where the method changes the value after the capture, assign it once before the capture
  or bind it again with `let` at the anonymous function.
- Where each branch of an `if` sets the value, assign it once from the `if` or a ternary.

Where the loop needs a method of its own, make it a method of a function that exists.
Otherwise bring the hit to the maintainers for the name. Never wrap the symptom in a
helper. Do not store the variable in a `Ref{Any}` to pass this guard, which does not read
it: inference still loses its type.
"""
function boxed_captures(methods, tree::PackageTree)
    found = Dict{String, Int}()
    bodies = keyword_bodies(methods)
    for m in methods
        code = lowered_code(m)
        code === nothing && continue
        any(boxes, code) &&
            count!(found,
                string(module_name(tree, m.module), " | ",
                    keyword_method(m, bodies).name, " | ", source_name(tree, m)))
    end
    return found
end

# A `Val` type with a parameter or without one, a type variable bounded by one, or a `Union`
# with one among its members.
tagged(p::DataType) = p.name === Val.body.name
tagged(p::UnionAll) = tagged(Base.unwrap_unionall(p))
tagged(p::Union) = tagged(p.a) || tagged(p.b)
tagged(p::TypeVar) = tagged(p.ub)
tagged(_) = false

# The number of `Val(x)` calls and `Val{x}` types in lowered code whose parameter is not a
# literal.
function computed_tags(code)
    resolved = Dict{Int, Any}()
    resolve(x::GlobalRef) = isdefined(x.mod, x.name) ? getglobal(x.mod, x.name) : nothing
    resolve(x::Core.SSAValue) = get(resolved, x.id, nothing)
    resolve(_) = nothing
    computed(x) = x isa Union{Core.SlotNumber, Core.SSAValue, Core.Argument, GlobalRef}
    n = 0
    for (i, statement) in enumerate(code)
        statement isa GlobalRef && (resolved[i] = resolve(statement))
        call = statement isa Expr && statement.head === :(=) ? statement.args[2] : statement
        call isa Expr && call.head === :call || continue
        arguments = call.args
        (length(arguments) == 2 && resolve(arguments[1]) === Val &&
         computed(arguments[2]) ||
         length(arguments) == 3 && resolve(arguments[1]) === Core.apply_type &&
         resolve(arguments[2]) === Val && computed(arguments[3])) && (n += 1)
    end
    return n
end

"""
    val_tags(methods, tree, names)

`Val` tags: the methods in `methods` that take a `Val` first or make one from a value that
the code computes, against the lifts that `names` registers.

# Measures

The lifts of a module are the functions of its list `lifts` in its section of the register
of `names`, `test/architecture/names.toml`: `select` for Commons and `material` for
Materials. A constructor passes, and so does a method of a lift of the module of its
function, wherever the method lies. The guard reads every other method in `methods`, and
counts under the key `"<module> | <function> | <check>"`, with the module that defines the
method. A keyword body counts under its function.

- `Val first`: the first positional argument is a `Val` type, as in `f(::Val{:J}, x)` or
  `f(::Val, x)`. A type variable bounded by one counts, and so does a `Union` with one
  among its members. The count is the number of methods.
- `Val(x)`: a call `Val(x)` or a type `Val{x}` in the lowered code whose parameter is
  anything but a literal, as in `Val{kind}()`. A constant counts, as in `Val(KIND)`, and so
  does a static parameter, as in `Val{ID}()` in a method `where {ID}`. `Val(:J)` and
  `Val{:J}()` pass. The count is the number of calls and types.
- `stale lift`: a name of the lifts of a module that is no function of that module, under
  `"<module> | <name> | stale lift"`.

The guard does not read a `Val` after the first position, a `Val` inside another type such
as `Type{Val{:J}}` or `Tuple{Val{:J}}`, a splat `x::Val...`, or a keyword argument.

# Failure it prevents

A method that takes a `Val` first selects what it does by a symbol, a case switch written
as methods. A `Val(x)` of a value known at run time is a dispatch at run time, and
inference does not know which method runs. `select(::Type{F}, slot::Val, id::Symbol)` in
`src/engine/formulation.jl` makes `Val(id)` as a method of `select`, the lift of Commons.

# Exemptions

- A constructor, an options constructor included: a method whose callee is a type.
- A method of a listed lift, as the methods of `select` in `src/engine/formulation.jl`.
- A `Val` first after a callable formula, as
  `(f::Formula{:carson1926})(::Val{:Z}, ::Val{:self}, …)` in
  `src/engine/earthreturn/carson1926.jl`. The callee of such a method is an object of a type
  named `Formula` with a Symbol as its first parameter. The guard compares the name of the
  type alone, in any module. A callable of a type under another name counts, `Formulation`
  included.
- A keyword sorter, which passes the call on.

# A hit asks

Find the method and what its tag selects.

- Where the method lifts a value to a type, move the lift into a constructor such as
  `Formula(::Val{ID}; kw...)` or into a method of a listed lift.
- Where the tag selects a part of a formula, make the formula the callee, with a literal
  tag after it.
- Where the tag gives a behavior fixed for an object, make it a type parameter set at
  construction.
- Where a `Val(x)` lies elsewhere, move it into the constructor, the lift or the options
  constructor that builds the object.
- For `stale lift`, the register lists a function that its module does not define. Bring
  the hit to the maintainers, who keep the register.

Do not wrap the tag in another type such as `Type{Val{x}}`, splat it or pass it as a
keyword, which this guard does not read. The method still selects by a symbol. Bring the
hit to the maintainers when the function needs to be a lift: the register lists the lifts.
"""
function val_tags(methods, tree::PackageTree, names)
    found = Dict{String, Int}()
    register = get(names, "register", Dict{String, Any}())
    label(M) = (
        path = module_path(tree, M); path == "" ? module_name(tree, tree.root) : path)
    lifts(M) = get(get(register, module_path(tree, M), Dict{String, Any}()), "lifts",
        String[])
    bodies = keyword_bodies(methods)
    for m in methods
        sorts(m) && continue
        owner = keyword_method(m, bodies)
        constructs(owner) && continue
        home = value_owner(method_subject(owner))
        string(owner.name) in lifts(home in tree.modules ? home : owner.module) && continue
        key(what) = string(label(owner.module), " | ", owner.name, " | ", what)
        signature = Base.unwrap_unionall(m.sig).parameters
        owner === m && length(signature) >= 2 && tagged(signature[2]) &&
            !callable_formula(signature[1]) && count!(found, key("Val first"))
        code = lowered_code(m)
        n = code === nothing ? 0 : computed_tags(code)
        n > 0 && (found[key("Val(x)")] = get(found, key("Val(x)"), 0) + n)
    end
    for M in tree.modules, name in lifts(M)

        get(definitions(M), Symbol(name), nothing) isa Function ||
            count!(found, string(label(M), " | ", name, " | stale lift"))
    end
    return found
end

# A formula type as the callee of a method: `Formula{ID, …}` with a Symbol identifier. A literal
# tag in the first slot after it selects a variant of the formula and is no `Val`-first method.
function callable_formula(F)
    F = Base.unwrap_unionall(F)
    return F isa DataType && F.name.name === :Formula && !isempty(F.parameters) &&
           F.parameters[1] isa Symbol
end

# The identifier `ID` of a formula type `Formula{ID}` of the type name `name`, or `nothing`.
function formula_identifier(T, name)
    T = Base.unwrap_unionall(T)
    return T isa DataType && T.name === name && !isempty(T.parameters) &&
           T.parameters[1] isa Symbol ? T.parameters[1] : nothing
end

"""
    formula_registry(methods, tree, names)

Formula registry: the identifiers of the formulas of each family, in the four places that
list them.

# Measures

The guard reads each module of `tree` that defines a type `Formula` or a constant
`FORMULAS`, or that has a table `formulas` in its section of the register of `names`,
`test/architecture/names.toml`. An identifier is the Symbol `ID` of `Formula{ID}`, and the
guard collects the identifiers of four places from `methods` and `names`.

- `defaults`: a method of `defaults` of Commons on `Type{Formula{ID}}`.
- `FORMULAS`: an entry of the constant.
- `table`: a key of the table.
- `physics`: a method of the formula itself, as `(f::Formula{ID})(x)` or
  `(f::Formula{ID})()`. A method of a package function outside Commons with `Formula{ID}`
  as its first positional argument counts too. Methods of functions of Base or of Commons
  do not count.

An identifier that one of the four places lists counts under `"<module> | <ID> | <place>"`
for each place where it is missing. `:default` in any of the four counts under
`"<module> | default | router"`. The count is 1.

The guard does not read the reference of a line of the table, the `domain` method of a
formula, or whether a family defines one `Formula`.

# Failure it prevents

An identifier listed in one place and missing from another is a formula that one part of
the package offers and another does not have. `defaults` can accept the options of a
formula with no method to compute it. The error for an unknown identifier prints
`FORMULAS`, which can leave out a formula that exists. `Shunt.Formula{:series}` has its
`defaults` method and its callable in `src/engine/shunt/series.jl`, its entry in
`FORMULAS` and its line in the table.

# Exemptions

- A module without a type `Formula`, a constant `FORMULAS` or a table.
- A family whose `FORMULAS` is empty, without a table or methods.
- A method whose `ID` is no Symbol, as the method of `defaults` that throws for an unknown
  identifier in `src/engine/shunt/Shunt.jl`.
- A keyword sorter.

# A hit asks

Find the identifier and the place of the key.

- `defaults`: write the `defaults` method that gives the options of the formula.
- `FORMULAS`: write the identifier into `FORMULAS` of its family.
- `physics`: write the physics as methods of the formula's own type.
- `table`: bring the hit to the maintainers. The table and its references are theirs.
- `router`: `:default` is the router of `select`, and no formula. Remove it from `defaults`,
  `FORMULAS` and the methods of the formula, and bring a line of the table to the
  maintainers.

Do not write a method of another package function only to pass `physics`, which reads any
method with the formula first, `domain` included. The formula still has no physics.
"""
function formula_registry(methods, tree::PackageTree, names)
    found = Dict{String, Int}()
    register = get(names, "register", Dict{String, Any}())
    C = commons_module(tree)
    defaults = C !== nothing && isdefined(C, :defaults) ? getfield(C, :defaults) : nothing
    for M in tree.modules
        defined = definitions(M)
        path = module_path(tree, M)
        table = get(get(register, path, Dict{String, Any}()), "formulas", Dict{
            String, Any}())
        F = get(defined, :Formula, nothing)
        haskey(defined, :FORMULAS) || F isa Type || !isempty(table) || continue
        name = F isa Type ? Base.unwrap_unionall(F).name : nothing
        declared, physics = Set{Symbol}(), Set{Symbol}()
        for m in methods
            sorts(m) && continue
            signature = Base.unwrap_unionall(m.sig).parameters
            subject = method_subject(m)
            argued = length(signature) >= 2
            if argued && subject === defaults
                T = Base.unwrap_unionall(signature[2])
                T isa DataType && T.name === Type.body.name || continue
                id = formula_identifier(T.parameters[1], name)
                id === nothing || push!(declared, id)
            elseif argued && subject isa Function && value_owner(subject) in tree.modules &&
                   !(C !== nothing && within(value_owner(subject), C, tree.root))
                id = formula_identifier(signature[2], name)
                id === nothing || push!(physics, id)
            else
                # A method of the formula itself, its callable, with arguments or without:
                # physics of the formula.
                id = formula_identifier(signature[1], name)
                id === nothing || push!(physics, id)
            end
        end
        listed = Set{Symbol}(get(defined, :FORMULAS, ()))
        tabled = Set{Symbol}(Symbol(key) for key in keys(table))
        label = path == "" ? module_name(tree, tree.root) : path
        :default in union(declared, listed, tabled, physics) &&
            count!(found, string(label, " | default | router"))
        for id in union(declared, listed, tabled, physics),
            (what, holders) in (
                ("defaults", declared), ("FORMULAS", listed), ("table", tabled),
                ("physics", physics))

            id in holders || count!(found, string(label, " | ", id, " | ", what))
        end
    end
    return found
end

# A field type that admits values of more than one concrete layout: an abstract type, a
# `Union`, a `UnionAll`, a type parameter bounded by `Any`, or a type with such a type among
# its parameters (`Vector{Any}`, `Dict{Symbol, Any}`, `Vector{AbstractCablePart}`). A
# `Union` of concrete types as a parameter is one layout per member, stored inline, and is
# admitted.
loose(F::TypeVar) = F.ub === Any
loose(F::DataType) = isabstracttype(F) || any(loose_parameter, F.parameters)
loose(_) = true

# A parameter of a field type: a type variable is fixed per instance, and a value such as an
# integer or a symbol is no type.
loose_parameter(p::Type) = loose(p)
# A `Union` of concrete types as a parameter is one layout per member, stored inline, and
# is admitted; it is loose when a member is.
loose_parameter(p::Union) = loose_parameter(p.a) || loose_parameter(p.b)
loose_parameter(p::Core.TypeofVararg) = isdefined(p, :T) && loose_parameter(p.T)
loose_parameter(_) = false

"""
    typed_values(tree)

Typed values: the declared type of each field of a package struct, and the types of the
positional arguments of its constructors.

# Measures

Each struct, mutable or not, that a module of the package or a loaded extension defines.
The guard reads the declarations by reflection, and never a stored value.

- A field, under the key `"<module> | <struct> | <field>"`. The guard reports a declared
  type that is abstract, a `Union`, a type with a free parameter such as `Vector`, or a
  parameter of the struct with no bound. It also reports a type that has one of these as
  a parameter, such as `Vector{Real}` or `Dict{Symbol, Any}`.
- A constructor, under the key `"<module> | <struct> | constructor | <file>"`, with the
  number of its positional arguments that have no type or the bound `Any`. A splat counts
  as one argument. A constructor is a method that the package defines and that the name of
  the struct calls with no parameters, `S(...)`. Julia gives a struct without type
  parameters the converting constructor `S(x)`, which counts until an inner constructor
  replaces it.

A parameter of the struct with a bound other than `Any` passes, whatever the bound. So
does a type whose parameter is a parameter of the struct, such as `Vector{T}`, with a
bound or without one. So does a type with a `Union` of passing types as a parameter, such
as `Vector{Union{Int, Float64}}`.

A parameter does not fix the type of the stored value. `PerforatedShape` declares
`holes::H` with `H <: AbstractVector{<:AbstractShape}`, and its vector of holes has an
abstract element type.

# Failure it prevents

Julia reads a field that admits values of more than one layout through a dispatch at run
time. `CoaxialFormulation` types the field of each formula by a parameter, and
`test/engine/compute.jl` measures zero bytes in the frequency loop `solve!` after its
first call.

A constructor argument without a type takes a value of any kind. The error then comes
from `convert`, or from a method that reads the field. `Offset(t::Real)` refuses a string
at the call, with a `MethodError`.

# Exemptions

The guard does not read a method that the code calls with written parameters,
`S{T}(...)`. The inner constructors of a parametric struct are such methods, and so is the
converting constructor that Julia gives it. Keyword arguments are not read either.

# A hit asks

For a field, find what it stores.

- Values of one type: write that type.
- A value whose type varies from one instance to the next, such as a number, a
  cross-section or a formula. Make its type a parameter of the struct, bounded by the
  abstract type of those values. `Region{P, M}` types its cross-section and its material
  that way.
- One of a few behaviors that a method selects: make it a parameter with no field.
  `Packing{L, P}` says with `L` which outline its wires take.

For a constructor, give each positional argument the type of the values that it accepts. A
struct without type parameters that stores a field declares an inner constructor.
"""
function typed_values(tree::PackageTree)
    found = Dict{String, Int}()
    for M in tree.modules, (name, value) in definitions(M)

        value isa Type || continue
        T = Base.unwrap_unionall(value)
        T isa DataType && isstructtype(T) || continue
        key(what) = string(module_name(tree, M), " | ", name, " | ", what)
        for (field, F) in zip(fieldnames(T), T.types)
            loose(F) && count!(found, key(field))
        end
        for m in Base.methods(value)
            m.module in tree.modules || continue
            F = Base.unwrap_unionall(m.sig).parameters[1]
            F isa DataType && F.name === Type.body.name && F.parameters[1] === value ||
                continue
            untyped = count(p -> upper(p) === Any, Base.unwrap_unionall(m.sig).parameters[2:end])
            untyped == 0 && continue
            what = key(string("constructor | ", source_name(tree, m)))
            found[what] = get(found, what, 0) + untyped
        end
    end
    return found
end

# The path of a module below the root, or from its top extension module for an extension.
function module_path(tree::PackageTree, M::Module)
    M === tree.root && return ""
    M in tree.extensions || return module_name(tree, M)
    parts = [nameof(M)]
    # A package extension is a top-level module: its parent is itself.
    while parentmodule(M) !== M && parentmodule(M) in tree.extensions
        M = parentmodule(M)
        pushfirst!(parts, nameof(M))
    end
    return join(parts, ".")
end

# The types that a signature parameter admits: the members of a `Union`, the bound of a type
# variable.
function admitted_types(T)
    T isa Union ? [admitted_types(T.a); admitted_types(T.b)] :
    T isa TypeVar ? admitted_types(T.ub) :
    T isa Core.TypeofVararg ? Any[] : Any[Base.unwrap_unionall(T)]
end

# Names. A name's chunks are its pieces between underscores and case transitions, without
# leading underscores, a leading `@` or a trailing `!`. A piece is lowercase, except that a
# one-letter piece keeps its case. Digits stay with their piece.
function chunks(name)
    text = replace(string(name), r"^[_@]+" => "", r"!$" => "")
    found = String[]
    for part in split(text, '_'; keepempty = false)
        for piece in
            eachmatch(r"[A-Z]+(?=[A-Z][a-z])|[A-Z]?[a-z0-9]+|[A-Z]+[0-9]*|[^\W_]+", part)
            push!(found, length(piece.match) == 1 ? piece.match : lowercase(piece.match))
        end
    end
    return found
end

# The role of the terms in each list of a section of the names file. A preposition is
# sanctioned only as a whole field or keyword name, or as the whole name of a macro.
const ROLES = Dict("verbs" => :verb, "nouns" => :noun, "qualifiers" => :qualifier,
    "symbols" => :symbol, "prepositions" => :preposition)

# The sanctioned terms that a name in `path` may use, with their roles: the global section and
# the sections of the module path's prefixes, root side first.
function vocabulary(names, path)
    found = Dict{String, Symbol}()
    sections = Any[names["global"]]
    parts = split(path, '.'; keepempty = false)
    for i in eachindex(parts)
        section = get(get(names, "modules", Dict()), join(parts[1:i], "."), nothing)
        section === nothing || push!(sections, section)
    end
    for section in sections, (role, entries) in section

        for term in (entries isa AbstractDict ? keys(entries) : entries)
            found[term] = ROLES[role]
        end
    end
    for term in names["shape"]["predicates"]
        found[term] = :predicate
    end
    found[names["shape"]["marker"]] = :marker
    return found
end

# The splits of `name` into terms with the fewest terms. A term matches whole chunks, several
# chunks joined by underscores (a compound) or part of a chunk (a squashed word).
function splits(name, terms)
    text = collect(join(chunks(name), "_"))
    candidates = [collect(term) for term in keys(terms)]
    memo = Dict{Int, Vector{Vector{String}}}()
    function from(i)
        i > length(text) && return [String[]]
        text[i] == '_' && return from(i + 1)
        haskey(memo, i) && return memo[i]
        best = Vector{String}[]
        for term in candidates
            j = i + length(term) - 1
            j <= length(text) && text[i:j] == term || continue
            for rest in from(j + 1)
                option = [String(term); rest]
                if isempty(best) || length(option) < length(first(best))
                    best = [option]
                elseif length(option) == length(first(best))
                    push!(best, option)
                end
            end
        end
        return memo[i] = best
    end
    return from(1)
end

# Every name the package owns: modules below the root, types, functions (macros included),
# constants, struct fields and method keywords, each with its kind, its module path, whether
# the root exports it and its value. A keyword belongs to the module that defines its
# method, which may extend a function of another module. The names Julia or Pkg impose are
# left out; an extension module is no module's submodule, so its own name is never read.
function owned_names(tree::PackageTree, mandated)
    found = NamedTuple{
        (:kind, :path, :name, :exported, :value), Tuple{Symbol, String, Symbol, Bool, Any}}[]
    path(M) = module_path(tree, M)
    exported(M,
        name,
        value) = Base.isexported(tree.root, name) &&
                 isdefined(tree.root, name) && getfield(tree.root, name) === value
    for M in tree.modules
        for name in names(M; all = true)
            (startswith(string(name), "#") || name in (:eval, :include) ||
             string(name) in mandated || name === nameof(M)) && continue
            isdefined(M, name) || continue
            value = getfield(M, name)
            value isa Module && parentmodule(value) === M && value !== M &&
                push!(found,
                    (kind = :module, path = path(M), name,
                        exported = exported(M, name, value), value))
        end
        for (name, value) in definitions(M)
            string(name) in mandated && continue
            kind = value isa Function ? :function : value isa Type ? :type : :constant
            push!(found, (;
                kind, path = path(M), name, exported = exported(M, name, value), value))
            if value isa Type
                # A constant bound to a struct of another module owns none of its fields.
                T = Base.unwrap_unionall(value)
                T isa DataType && isstructtype(T) && parentmodule(T) === M &&
                    for field in fieldnames(T)
                        field isa Symbol && push!(found,
                            (kind = :field, path = path(M), name = field,
                                exported = false, value = nothing))
                    end
            end
            if value isa Function || value isa Type
                for m in Base.methods(value), keyword in Base.kwarg_decl(m)

                    m.module in tree.modules && !endswith(string(keyword), "...") &&
                        push!(found,
                            (kind = :keyword,
                                path = path(parentmodule(m)), name = keyword,
                                exported = false, value = nothing))
                end
            end
        end
    end
    return unique(item -> (item.kind, item.path, item.name), found)
end

# The form of a name, from the roles of its terms: `nothing` when it conforms. `whole` says
# that a preposition may be the whole name: of a field, of a keyword or of a macro.
function form(kind, roles, abstract, whole)
    roles = copy(roles)
    kind === :type && abstract && !isempty(roles) && roles[1] === :marker &&
        popfirst!(roles)
    (isempty(roles) || :marker in roles) && return "form"
    :preposition in roles && return whole && roles == [:preposition] ? nothing : "form"
    if kind === :function
        roles[1] === :predicate &&
            return length(roles) == 2 && !(roles[2] in (:verb, :predicate)) ? nothing :
                   "form"
        roles[1] === :verb &&
            return length(roles) == 1 || roles[2] in (:noun, :symbol) ? nothing : "form"
        (:verb in roles || :predicate in roles) && return "form"
        return length(roles) == 1 || roles[end] in (:noun, :symbol) ? nothing : "form"
    end
    (:verb in roles || :predicate in roles) && return "form"
    kind in (:field, :keyword) && roles == [:qualifier] && return nothing
    return roles[end] in (:noun, :symbol) ? nothing : "form"
end

# The chunks of a module path, without the root's chunks and an extension's `ext`, as the
# context of the names it holds.
function context(tree::PackageTree, path)
    root = Set(chunks(nameof(tree.root)))
    return Set(c for part in split(path, '.'; keepempty = false)
    for c in chunks(part)
    if !(c in root) && c != "ext")
end

"""
    naming_rule(methods, tree, names)

`naming rule`: the names of the modules, functions, types, constants, fields and keywords of
the package, against the terms that `names` sanctions.

# Measures

The guard reads each module below the root module, and each function, macro, type,
constant, struct field and method keyword of a module of `tree`. A keyword belongs to the
module that defines its method. `names` is `test/architecture/names.toml`. A name takes its
terms from the section `global` and from the sections of its module and of its ancestors,
each term with its role. `is`, `has` and the marker `abstract` are terms too.

Each check counts a name once, under the key
`"<check> | <kind> | <module> | <name> | <detail>"`. An example is
`"verbs | function | Earth | compute | compute"`. The module of the root drops out of the
key, and so does a missing detail.

- `terms`: the name splits into terms in exactly one way among its splits with the fewest
  terms. A term matches one chunk, a piece between `_` and case changes, or several chunks
  as a compound such as `line_length`, or part of a chunk. The detail is `unknown` or
  `ambiguous`, or `rejected <word> -> <replacement>` for a word of the section `rejected`
  among the terms, or among the chunks of a name without one split. The checks `shape`,
  `context`, `verbs` and `subject` skip a name without one split.
- `shape`: the split has at most as many terms as the section `shape` sets for its kind, and
  one more after the marker of an abstract type. Its roles have the form of its kind. A
  function is a verb alone or before a noun or a symbol, or `is` or `has` before a term
  other than a verb. It can also be one term, or terms that end in a noun or a symbol. Any
  other name is a noun phrase that ends in a noun or a symbol. A field or a keyword can also
  be one qualifier. The marker can only open an abstract type. A preposition can only be
  the whole name of a macro, or of a field or a keyword. The detail is `length` or `form`.
- `context`: the guard compares the words of a name with the words of its module path. It
  reads the functions, types, constants and modules that the root module does not export.
  The path leaves out the words of the root's name and `ext`. An export by its own module or
  a public declaration does not exempt the name. The detail is the shared words.
- `verbs`: a function outside Commons whose first term is a verb of `global`. The detail is
  the verb.
- `base`: a function whose name Base or Core exports, with one split or without.
- `subject`: a function and a package type that one of its methods takes after the callee
  share a term. A `Union` counts by its members and a type variable by its bound. The guard
  does not read a type inside `Type{…}` or a container. The detail is the shared terms.
- `file`: each term of each section, under `"file | <section> | <term> | <problem>"`. The
  problem `sanctioned twice` is a term that a section repeats, or that `global` or the
  section of an ancestor also lists, and `preposition` a preposition under another role.
  `rejected` is a rejected word, and `unused` a term that the names of the modules of the
  section do not use. A global term other than a verb is `one module` when the names of one
  top-level module alone use it.

# Failure it prevents

A name of words that the maintainers did not sanction gives a concept a second name, which
a reader takes for a second concept. A word that the module path or the type of the subject
already gives is said twice. A function of the package under a name of Base shadows the
function of Base in its module. There, a call of that name on any other value throws a
`MethodError`. `Base.in(m::Tuple{Real, Real}, contour::Contour)` in
`src/basegeometry/contour.jl` is a method of `in`, a point in the region of a contour,
under the name of Base.

# Exemptions

- The names that `shape` lists as mandated, `__init__`, a name that starts with `#`, `eval`,
  `include` and a name that a module imports.
- The name of the root module and of each extension module, and a keyword `kw...`.
- A method of a function of Base or of another package, with its keywords.
- Locals, positional arguments and keys of a named tuple.
- For `context`, a name that the root module exports.
- For `verbs`, a function of Commons or of a module inside it.
- For `base`, a name that Base or Core declares public and does not export, such as
  `front`. Such a name is out of scope in a module of the package, so a function under it
  shadows nothing.

# A hit asks

Find the check of the key. A term, a name and each line of `names.toml` are the
maintainers'. Where a repair needs a new one, bring the hit to them. Before that, try a
method of a function of Base or of a standard library, such as `in` for a point in a
region. The method keeps the meaning of that function exactly.

- `terms` with `rejected`: where the replacement is a function, `==` or the constructor,
  make the code a method of it. A name of the quantity is the maintainers' to give.
- `terms` with `unknown` or `ambiguous`, `shape`, `context` and `subject`: where a function
  of the package means the same, make the code a method of it. Dispatch gives the subject,
  and the namespace gives the context.
- `verbs`: make the function a method of the Commons function of that verb.
- `base`: where the function keeps the meaning of the function of Base, make it a method
  of the function of Base.
- `file`: bring the hit to the maintainers, who keep `names.toml`.
"""
function naming_rule(methods, tree::PackageTree, names)
    found = Dict{String, Int}()
    shape = names["shape"]
    rejected = names["rejected"]
    verbs = keys(names["global"]["verbs"])
    C = commons_module(tree)
    base = Set(string(n) for M in (Base, Core)
    for n in Base.names(M) if Base.isexported(M, n))
    split_of = Dict{Tuple{String, Symbol}, Vector{String}}()
    entry(check,
        item,
        detail = "") = (found[join(
        filter(!isempty, [check, string(item.kind),
            item.path, string(item.name), detail]), " | ")] = 1)
    items = owned_names(tree, shape["mandated"])
    for item in items
        terms = vocabulary(names, item.path)
        options = splits(item.name, terms)
        # The rejected words are looked up among the terms of the name's one split, or among its
        # chunks when it has none, so that a sanctioned compound counts as one term.
        for word in (length(options) == 1 ? only(options) : chunks(item.name))
            haskey(rejected, word) &&
                entry("terms", item, string("rejected ", word, " -> ", rejected[word]))
        end
        item.kind === :function && string(item.name) in base && entry("base", item)
        if length(options) != 1
            entry("terms", item, isempty(options) ? "unknown" : "ambiguous")
            continue
        end
        split_of[(item.path, item.name)] = only(options)
        roles = [terms[t] for t in only(options)]
        abstract = item.value isa Type && isabstracttype(Base.unwrap_unionall(item.value))
        cap = shape[string(item.kind)] + (abstract && roles[1] === :marker ? 1 : 0)
        length(roles) > cap && entry("shape", item, "length")
        whole = item.kind in (:field, :keyword) || startswith(string(item.name), "@")
        length(roles) <= cap && form(item.kind, roles, abstract, whole) !== nothing &&
            entry("shape", item, "form")
        if item.kind in (:function, :type, :constant, :module) && !item.exported
            clash = intersect(Set(c for t in only(options) for c in split(t, '_')), context(tree, item.path))
            isempty(clash) || entry("context", item, join(sort!(collect(clash)), ","))
        end
        if item.kind === :function
            roles[1] === :verb && only(options)[1] in verbs &&
                (C === nothing || !within(parentmodule(item.value), C, tree.root)) &&
                entry("verbs", item, only(options)[1])
        end
    end
    # Compare the terms of each function with the terms of the package types its methods take.
    for item in items
        item.kind === :function && haskey(split_of, (item.path, item.name)) || continue
        own = Set(split_of[(item.path, item.name)])
        for m in Base.methods(item.value),
            p in Base.unwrap_unionall(m.sig).parameters[2:end]

            for T in admitted_types(p)
                T isa DataType && T.name.module in tree.modules || continue
                type_terms = get(split_of, (module_path(tree, T.name.module), T.name.name), String[])
                clash = intersect(own, type_terms)
                isempty(clash) || entry("subject", item, join(sort!(collect(clash)), ","))
            end
        end
    end
    return merge!(found, naming_file(names, split_of))
end

# The file of sanctioned terms. Each term is used by a name in its section's scope and is
# sanctioned once along a module path. No term is a preposition or a rejected word. A global
# noun, qualifier or symbol is used by root names or by names of two top-level modules.
function naming_file(names, split_of)
    found = Dict{String, Int}()
    entry(section, term, problem) = (found[join(("file", section, term, problem), " | ")] = 1)
    users = Dict{String, Set{String}}()
    for ((path, _), terms) in split_of, term in terms

        push!(get!(Set{String}, users, term), path)
    end
    sections = Pair{String, Any}["global" => names["global"]]
    for (path, section) in get(names, "modules", Dict())
        push!(sections, path => section)
    end
    sanctioned(section) = Set(term for (_, entries) in section
    for term in (entries isa AbstractDict ? keys(entries) : entries))
    for (path, section) in sections
        seen = Set{String}()
        above = path == "global" ? Set{String}() :
                union(sanctioned(names["global"]),
            (sanctioned(names["modules"][prefix])
            for prefix in prefixes(path)
            if prefix != path && haskey(names["modules"], prefix))...)
        for (role, entries) in section,
            term in (entries isa AbstractDict ? keys(entries) : entries)

            (term in seen || term in above) && entry(path, term, "sanctioned twice")
            push!(seen, term)
            role != "prepositions" && term in names["shape"]["prepositions"] &&
                entry(path, term, "preposition")
            haskey(names["rejected"], term) && entry(path, term, "rejected")
            paths = get(users, term, Set{String}())
            scope = path == "global" ? paths :
                    Set(p for p in paths if p == path || startswith(p, path * "."))
            isempty(scope) && entry(path, term, "unused")
            path == "global" && role != "verbs" && !isempty(paths) && !("" in paths) &&
                length(Set(first(split(p, '.')) for p in paths)) < 2 &&
                entry(path, term, "one module")
        end
    end
    return found
end

# The module path and its prefixes, root side first.
function prefixes(path)
    (parts = split(path, '.'); [join(parts[1:i], ".") for i in eachindex(parts)])
end

end
