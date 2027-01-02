"""
$(TYPEDEF)

Represent an object, such as a problem or a formulation, that is built from inputs with several
values. A block of [`@parametric`](@ref LineCableModels.Engine.@parametric) or of
[`@formulation`](@ref LineCableModels.Engine.@formulation) with an `in` returns one.

$(TYPEDFIELDS)
"""
struct ParametricBuilder{F, G <: Gridspace}
    "Function that returns the object at a point, a named tuple with one value per input."
    build::F
    "Inputs of the object."
    inputs::G
end

"""
$(TYPEDSIGNATURES)

Show the inputs of a builder, one axis per line, with their values or their limits.
"""
function Base.show(io::IO, ::MIME"text/plain", builder::ParametricBuilder)
    n = length(keys(builder.inputs))
    print(io, "ParametricBuilder with ", n, n == 1 ? " input" : " inputs")
    (; grids) = builder.inputs
    labels = [length(names) == 1 ? string(only(names)) : "($(join(names, ", ")))"
              for (; names) in grids]
    width = maximum(textwidth, labels; init = 0)
    io = IOContext(io, :compact => true, :limit => true)
    for (label, (; names, values)) in zip(labels, grids)
        print(io, "\n  ", rpad(label, width))
        if values isa Bounded
            (; nominal, lower, upper, scale) = values
            print(io, " = ", nominal, " in limits(", lower, ", ", upper,
                scale === :log ? "; scale = :log)" : ")")
        else
            print(io, " in ", length(names) == 1 ? only.(values) : Tuple.(values))
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the expression that evaluates `block`, or one that builds a
[`ParametricBuilder`](@ref) when an input is declared by `in` in the block:

- `name = value in limits(lower, upper)`, or with [`percent`](@ref), is an input with a nominal
  value and its limits, on a line of the block, in a keyword of a call, in an argument of a
  macro or after the semicolon of a named tuple, `(; name = value in limits(lower, upper))`.
- `name in list` is an input that takes each value of the list, on a line of the block, after
  the semicolon of a call or of a named tuple, or as an argument of a function or a macro of
  this package. When `block` is one call, it is an input among the arguments of that call too.
  In any other place it is the test of membership of Julia.
- `(a, b) in list` gives two inputs that change together, in the places of `name in list`. Each
  value of the list is a tuple.

The values and the limits of the inputs are evaluated once, before the lines of the block. The
variables set in the block are local to it. In `name = value in limits(lower, upper)`, `limits`
and `percent` are those of this package, also when another loaded package exports these names.

# Arguments

- `context`: module in which the macros of the block are expanded.
- `block`: block of code, or one call.

# Returns

- An expression for the macro that calls this function.

# Errors

- Throws `ArgumentError` when two inputs have the same name.
- Throws `ArgumentError` when the values or the limits of an input use a variable that is set
  by another line of the block.
"""
function parametric(context::Module, block::Expr)
    # The head of `name = value` that replaces `name in list` among the arguments of `code`, or
    # `nothing` where it is a test of membership.
    function assignment(code)
        code.head === :parameters && return :kw
        code === block ||
            code.head in (:call, :macrocall) && isown(context, code.args[1]) ||
            return nothing
        return code.head === :macrocall ? :(=) : :kw
    end
    lines = block.head === :block ? block.args : Any[block]
    declared = [Pair{Vector{Symbol}, Expr}[] for _ in lines]
    point = gensym(:point)
    body = map(declared, lines) do inputs, line
        code = declare!(inputs, line, point, assignment, :(=))
        # An assignment inside a macro, such as `@views x = y`, is seen in its expansion alone.
        return macroexpand(context, length(code) == 1 ? only(code) : Expr(:block, code...))
    end
    variables = map(assigned, body)
    for k in eachindex(lines), (names, grid) in declared[k], j in eachindex(lines)
        j == k && continue
        for used in intersect(symbols(grid), variables[j])
            throw(ArgumentError("the values of the input `$(join(names, ", "))` use `$used`, " *
                                "which is set in the block; set `$used` before the block"))
        end
    end
    inputs = reduce(vcat, declared)
    names = reduce(vcat, first.(inputs); init = Symbol[])
    for name in names
        count(==(name), names) == 1 && continue
        throw(ArgumentError("two inputs have the name `$name`; declare one of them on a line " *
                            "of its own under another name, and use that name in its place"))
    end
    all(isempty, variables) ||
        pushfirst!(body, Expr(:local, unique(reduce(vcat, variables))...))
    isempty(inputs) && return esc(Expr(:let, Expr(:block), Expr(:block, body...)))
    return esc(Expr(:call, ParametricBuilder, Expr(:->, point, Expr(:block, body...)),
        Expr(:call, Gridspace, last.(inputs)...)))
end

ismembership(code) = Meta.isexpr(code, :call, 3) && code.args[1] in (:in, :∈)

# Whether the left side of `in` is a name, or names in parentheses.
isinput(left) = left isa Symbol || Meta.isexpr(left, :tuple) && all(isinput, left.args)

# Whether `callee`, the function or the macro of a call, is of this package. `name in list` among
# its arguments is an input, because this package does not take a test of membership there.
function isown(context, callee)
    # The first name of `LineCableModels.core`.
    while Meta.isexpr(callee, :.)
        callee = callee.args[1]
    end
    callee isa Symbol && isdefined(context, callee) || return false
    value = getglobal(context, callee)
    value isa Union{Module, Function, DataType, UnionAll} || return false
    owner = value isa Module ? value : parentmodule(value)
    return Base.moduleroot(owner) === Base.moduleroot(@__MODULE__)
end

# Return `code` as a list of expressions, with the value at `point` in place of each input
# declared in it, and append the names and the grid of the inputs to `inputs`. A declaration
# `name in list` becomes an expression with the head `head`, one per name.
function declare!(inputs, code, point, assignment, head)
    code isa Expr || return Any[code]
    if code.head in (:(=), :kw) && code.args[1] isa Symbol && ismembership(code.args[2])
        value, range = code.args[2].args[2:3]
        # Another package of the session can export functions with these names.
        if Meta.isexpr(range, :call) && range.args[1] in (:limits, :percent)
            range = Expr(:call, getfield(@__MODULE__, range.args[1]), range.args[2:end]...)
        end
        names, values, head = [code.args[1]], [value, range], code.head
    elseif ismembership(code) && !isnothing(head) && isinput(code.args[2])
        names, values = targets(code.args[2]), code.args[3:3]
    else
        args = mapreduce(vcat, code.args; init = Any[]) do arg
            return declare!(inputs, arg, point, assignment, assignment(code))
        end
        return Any[Expr(code.head, args...)]
    end
    push!(inputs, names => Expr(:call, Grid, Tuple(names), values...))
    return Any[Expr(head, name, :($point.$name)) for name in names]
end

# The variables that `code` sets, at any depth. The variable of a loop, a comprehension or a
# `let` is a new one, and `name = value` in a call or a tuple is a keyword or a field.
assigned(::Any) = Symbol[]
function assigned(code::Expr)
    (; head, args) = code
    parts = head in (:for, :let) ? args[2:2] :
            head === :generator ? args[1:1] :
            head in (:call, :macrocall, :parameters, :tuple) ?
            map(arg -> Meta.isexpr(arg, :(=)) ? arg.args[2] : arg, args) : args
    within = mapreduce(assigned, vcat, parts; init = Symbol[])
    # `x = 1`, `x += 1` and `x::Float64 = 1`, but not `x .= 1`, which writes into an array.
    sets = head === :function ? !Meta.isexpr(args[1], :tuple) :
           endswith(string(head), '=') && !startswith(string(head), '.')
    return sets ? [targets(args[1]); within] : within
end

# The variables on the left side of an assignment, or the name of a function defined there.
targets(name::Symbol) = [name]
targets(::Any) = Symbol[]
function targets(left::Expr)
    left.head in (:tuple, :parameters) &&
        return mapreduce(targets, vcat, left.args; init = Symbol[])
    left.head in (:(::), :(...), :call, :where) && return targets(left.args[1])
    return Symbol[]
end

# The variables and functions used in an expression, without the names of keywords and fields.
symbols(name::Symbol) = [name]
symbols(::Any) = Symbol[]
function symbols(code::Expr)
    parts = code.head in (:kw, :(=)) ? code.args[2:end] : code.args
    return mapreduce(symbols, vcat, parts; init = Symbol[])
end
