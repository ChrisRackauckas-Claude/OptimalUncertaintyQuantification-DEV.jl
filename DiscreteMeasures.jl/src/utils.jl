"""
    clamp_domain(x::T, lb, ub) where T

Clamp `x` to the closed interval from `lb` to `ub`.

# Arguments
- `x::T`: Value to clamp.
- `lb`: Lower bound.
- `ub`: Upper bound.

# Returns
`x` when `lb <= x <= ub`, otherwise the nearest bound converted to `T`.
"""
function clamp_domain(x::T, lb, ub) where {T}
    ifelse(lb ≤ x ≤ ub, x, ifelse(x < lb, T(lb), ifelse(x > ub, T(ub), x)))
end


"""
    clamp_weight(w::T, maxw::T = one(T)) where T

Clamp a weight to the interval from zero to `maxw`.

# Arguments
- `w::T`: Weight to clamp.
- `maxw::T = one(T)`: Positive upper bound.

# Throws
- `AssertionError`: If `maxw` is not positive.
"""
function clamp_weight(w::T, maxw::T = one(T)) where {T}
    @assert maxw > 0
    clamp_domain(w, zero(T), maxw)
end

""" 
    expectation(f, μ::AbstractDiscreteMeasure)

Compute the weighted expectation of `f` with respect to `μ`.

# Arguments
- `f`: Callable evaluated at each support point. When `send_support_index` is `true`, it
  must accept `(x, i)` instead of only `x`.
- `μ::AbstractDiscreteMeasure`: Measure supplying aligned `support(μ)` and `weights(μ)`.
- `send_support_index::Bool = false`: Pass each support point's one-based index to `f`.

# Returns
The sum of each weight multiplied by `f` evaluated at its corresponding support point.

# Examples
```julia
μ = DiscreteMeasure([1.0, 2.0], [0.25, 0.75])
expectation(identity, μ) # 1.75
```
"""
function expectation(f, μ::AbstractDiscreteMeasure, send_support_index::Bool = false)
    if send_support_index
        return mapreduce(+, enumerate(support(μ)), weights(μ)) do (i, x), w
            w*f(x, i)
        end
    else
        return mapreduce(+, support(μ), weights(μ)) do x, w
            w*f(x)
        end
    end
end

"""
    X, W = _product_measure(x, w)

Utility for combining the support points and weights of independent discrete measure into a product measure. This returns the higher-dimensional support points `X` and the corresponding weights `W`.

# Arguments
- `x`: Iterable of iterables representing the support points for each marginal
- `w`: Iterable of iterables representing the weights for each marginal
"""
function _product_measure(x, w)
    X = vec(map(x->vcat(x...), Iterators.product(x...)))
    W = vec(map(prod, Iterators.product(w...)))

    X, W
end
