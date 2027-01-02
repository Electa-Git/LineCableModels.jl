"""
    draws(results)
    draws(quantity, results)

Return the random values of a study with [`MonteCarlo`](@ref), of its inputs or of a quantity of
its results.

# Arguments

- `quantity`: function that returns a number or an array of numbers from a result, such as
  `line -> imag.(line.Y)` from a [`LineParameters`](@ref).
- `results`: results of the study.

# Returns

- `draws(results)`: a named tuple with one vector per input with limits. The values are the same
  for each combination of the lists.
- `draws(quantity, results)`: an array with one vector per entry of the quantity. Its axes are those
  of the quantity, of the lists and of the formulas. A function of a vector, such as `mean`, `std`
  or `quantile` of Statistics, is applied to each entry with a dot, `quantile.(y, 0.95)`.

# Errors

- Throws `ArgumentError` for the results of another study.
"""
function draws(results::ParametricResults{<:MonteCarlo})
    # The draws are the last axis of the points.
    points = view(reshape(results.inputs, :, results.study.n), 1, :)
    return map(grid -> [point[only(grid.names)] for point in points], bounded(results.space))
end

function draws(quantity::Function, results::ParametricResults{<:MonteCarlo})
    # `collect` returns an array without axes for a number, which `stack` takes.
    y = stack(collect ∘ quantity, results)
    axis = ndims(y) - ndims(results.formulas)
    return map(collect, eachslice(y; dims = Tuple(setdiff(1:ndims(y), axis))))
end

# The results of another study, for which these two methods throw.
draws(::Function, results::ParametricResults) = draws(results)
function draws(results::ParametricResults)
    throw(ArgumentError("the results of the study $(nameof(typeof(results.study))) have no " *
                        "random draws; compute the problem with the study `MonteCarlo(n)`, or " *
                        "with `LinearError()` for `sobol` and `cor`"))
end

"""
    cor(quantity, results)

Return the correlation of a quantity with each input with limits, from -1 to 1:

```math
\\rho_i = \\frac{\\operatorname{cov}(x_i, y)}{\\sigma_i \\sigma_y}, \\qquad
\\rho_i = \\frac{\\partial y}{\\partial x_i} \\frac{\\sigma_i}{\\sigma_y},
```

over the draws of [`MonteCarlo`](@ref) and for [`LinearError`](@ref), where ``x_i`` is the input,
``y`` the quantity, and ``\\sigma_i`` and ``\\sigma_y`` are their standard deviations. `cor` is the
function of Statistics.

# Arguments

- `quantity`: function that returns a real number or an array of real numbers from a result, such
  as `line -> imag.(line.Y)` from a [`LineParameters`](@ref).
- `results`: results of the study.

# Returns

- A named tuple with one array per input with limits. Its axes are those of the quantity, of the
  lists and of the formulas. Without any of them, it contains numbers.

# Errors

- Throws `ArgumentError` for the results of [`Combinatorial`](@ref).
"""
function Statistics.cor(quantity::Function, results::ParametricResults)
    x = draws(results)
    y = draws(quantity, results)
    return map(x -> cor.(Ref(x), y), x)
end

"""
    sobol(quantity, results)

Return the first-order Sobol index [Sobol2001](@cite) of each input with limits. For independent
inputs, it is the share of the variance of a quantity that is due to this input alone:

```math
S_i = \\frac{\\operatorname{Var}\\left(\\operatorname{E}(y \\mid x_i)\\right)}{\\operatorname{Var}(y)},
```

where ``x_i`` is the input and ``y`` the quantity.

For [`MonteCarlo`](@ref), the ``n`` draws are sorted by the input and split into ``K`` classes
[Plischke2013](@cite), with ``K`` the integer nearest to ``n^{1/3}``. The sizes of the classes
differ by one draw at most. The index is the correlation ratio of the classes, corrected for the
finite number of draws [Kelley1935](@cite):

```math
S_i \\approx \\frac{B - (K - 1) \\dfrac{V - B}{n - K}}{V}, \\qquad
B = \\sum_{k=1}^{K} n_k (\\bar y_k - \\bar y)^2, \\qquad
V = \\sum_{j=1}^{n} (y_j - \\bar y)^2,
```

where ``n_k`` is the number of draws of the class ``k``, ``\\bar y_k`` is their mean and
``\\bar y`` the mean of all draws.

For [`LinearError`](@ref), the quantity is linear in the inputs, and the index is the square of the
correlation that [`cor`](@ref Statistics.cor) returns.

# Arguments

- `quantity`: function that returns a real number or an array of real numbers from a result, such
  as `line -> imag.(line.Y)` from a [`LineParameters`](@ref).
- `results`: results of the study.

# Returns

- A named tuple with one array per input with limits. Its axes are those of the quantity, of the
  lists and of the formulas. Without any of them, it contains numbers.

# Notes

When draws of [`MonteCarlo`](@ref) are rejected, the accepted inputs can depend on each other. The
estimate is then the correlation ratio of the quantity and the input over the accepted draws. It contains
the influence of the inputs that change with this one, and is not the share of this input alone.

The indices of independent inputs have the sum 1 when the quantity is a sum of functions of one
input each. The rest of the variance is due to the interactions of the inputs. The estimate from
the draws can be negative for an input with a small influence. An entry of the quantity that
depends on none of the inputs has no index: its value is `NaN`, or a quotient of rounding errors.

# Errors

- Throws `ArgumentError` for the results of [`Combinatorial`](@ref).
"""
function sobol(quantity::Function, results::ParametricResults)
    x = draws(results)
    y = draws(quantity, results)
    n = results.study.n
    K = round(Int, cbrt(n))
    return map(x) do x
        order = sortperm(x)
        classes = [order[((k - 1) * n ÷ K + 1):(k * n ÷ K)] for k in 1:K]
        return correlation_ratio.(y, Ref(classes))
    end
end

function sobol(quantity::Function, results::ParametricResults{LinearError})
    return map(ρ -> ρ .^ 2, cor(quantity, results))
end

# The correlation ratio of `y`, whose indices are split into `classes`.
function correlation_ratio(y, classes)
    n, K, ȳ = length(y), length(classes), mean(y)
    B = sum(class -> length(class) * (mean(view(y, class)) - ȳ)^2, classes)
    V = sum(y -> (y - ȳ)^2, y)
    return (B - (K - 1) * (V - B) / (n - K)) / V
end
