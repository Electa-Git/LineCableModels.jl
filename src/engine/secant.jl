"""
    secant(f, x₀, x₁, P = (x, y) -> y; rtol, max_evals)

Return a zero of `f` by the secant method. From the two initial values `x₀` and `x₁`, each
iterate is the image under `P` of the root of the line through the last two points:

```math
y_{n+1} = x_n - f(x_n) \\frac{x_n - x_{n-1}}{f(x_n) - f(x_{n-1})}, \\qquad
x_{n+1} = P(x_n, y_{n+1}).
```

The relative step ``|y_{n+1} - x_n| / |x_n|`` is an estimate of the distance of ``x_n`` from
the zero. The method ends where it is at most `rtol`, where ``f(x_n) = 0``, where the line
is flat, where `f` or `P` returns `nothing`, or after `max_evals` evaluations of `f`.

# Arguments

- `f`: the function. It returns its value at a point, or `nothing` at a point where it has
  no value.
- `x₀`, `x₁`: the initial values.
- `P`: the function that returns the iterate of a step from a point and the root of the
  line. It returns `nothing` where the step has no iterate.
- `rtol`: the largest relative step at a zero.
- `max_evals`: the largest number of evaluations of `f`.

# Returns

- A named tuple of the evaluated point with the smallest relative step, with these entries.
  - `x`: the point.
  - `miss`: its relative step, or `Inf` where the method did not compute it.
  - `evaluations`: the number of evaluations of `f`.
"""
function secant(f, x₀, x₁, P = (x, y) -> y; rtol, max_evals)
    f₀ = f(x₀)
    found = (x = x₀, miss = oftype(abs(x₀), Inf))
    evaluations = 1
    f₀ === nothing && return (; found..., evaluations)
    x = x₁
    while evaluations < max_evals
        x === nothing && break
        fx = f(x)
        evaluations += 1
        fx === nothing && break
        y = x - fx * (x - x₀) / (fx - f₀)
        miss = iszero(fx) ? zero(abs(x)) : abs(y - x) / abs(x)
        isfinite(miss) || break
        miss < found.miss && (found = (; x, miss))
        miss <= rtol && break
        x₀, f₀, x = x, fx, P(x, y)
    end
    return (; found..., evaluations)
end
