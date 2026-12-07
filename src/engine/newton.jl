"""
    newton(f, x₀, P = (x, y) -> y; rtol, max_evals)

Return a zero of `f` by Newton's method. From the initial value `x₀`, each iterate is the
image under `P` of the root of the tangent at the last point:

```math
y_{n+1} = x_n - \\frac{f(x_n)}{f'(x_n)}, \\qquad x_{n+1} = P(x_n, y_{n+1}).
```

The relative step ``|y_{n+1} - x_n| / |x_n|`` is an estimate of the distance of ``x_n`` from
the zero. The method ends where it is at most `rtol`, where ``f(x_n) = 0``, where the
tangent is flat, where `f` or `P` returns `nothing`, or after `max_evals` evaluations of
`f`.

# Arguments

- `f`: the function. It returns its value and its derivative at a point, ``(f(x), f'(x))``,
  or `nothing` at a point where it has no value.
- `x₀`: the initial value.
- `P`: the function that returns the iterate of a step from a point and the root of the
  tangent. It returns `nothing` where the step has no iterate.
- `rtol`: the largest relative step at a zero.
- `max_evals`: the largest number of evaluations of `f`.

# Returns

- A named tuple of the evaluated point with the smallest relative step, with these entries.
  - `x`: the point.
  - `miss`: its relative step, or `Inf` where the method did not compute it.
  - `evaluations`: the number of evaluations of `f`.
"""
function newton(f, x₀, P = (x, y) -> y; rtol, max_evals)
    found = (x = x₀, miss = oftype(abs(x₀), Inf))
    x = x₀
    evaluations = 0
    while evaluations < max_evals
        x === nothing && break
        fx = f(x)
        evaluations += 1
        fx === nothing && break
        value, derivative = fx
        y = x - value / derivative
        miss = iszero(value) ? zero(abs(x)) : abs(y - x) / abs(x)
        isfinite(miss) || break
        miss < found.miss && (found = (; x, miss))
        miss <= rtol && break
        x = P(x, y)
    end
    return (; found..., evaluations)
end
