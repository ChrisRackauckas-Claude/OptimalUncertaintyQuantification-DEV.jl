module DiscreteMeasures
import Base: ndims, ==, isapprox

"""
    AbstractDiscreteMeasure

Abstract interface for a finite weighted discrete measure.

# Interface

Custom subtypes must implement `support(μ)`, `weights(μ)`, and `Base.ndims(μ)`. The
support and weights must have equal length and corresponding entries must represent the
same atoms. `order(μ)` is provided generically as `length(support(μ))`, and
`expectation(f, μ)` then works for the custom measure without any concrete-type access.

# Examples

```julia
struct MyMeasure{X, W} <: AbstractDiscreteMeasure
    x::X
    w::W
end

support(μ::MyMeasure) = μ.x
weights(μ::MyMeasure) = μ.w
Base.ndims(::MyMeasure) = 1

expectation(identity, MyMeasure([1.0, 2.0], [0.25, 0.75]))
```
"""
abstract type AbstractDiscreteMeasure end

include("utils.jl")
export AbstractDiscreteMeasure, expectation, clamp_domain, clamp_weight

"""
    DiscreteMeasure(x, w)

Construct a discrete measure with support points `x` and weights `w`.

# Arguments
- `x::AbstractVector`: Support points. A one-dimensional measure uses scalar entries;
  a multivariate measure uses equally sized vector-like entries.
- `w::AbstractVector`: Weights paired elementwise with `x`.

# Fields
- `n::Int64`: Dimension of each support point.
- `x`: The support points supplied to the constructor.
- `w`: The corresponding weights.

# Throws
- `AssertionError`: If `x` and `w` have different lengths or multivariate support
  points have inconsistent dimensions.

For a probability measure, weights conventionally sum to one; this constructor does not
renormalize them.

# Example
```julia
x = [1.0, 2.0, 3.0]
w = [0.2, 0.3, 0.5]
dm = DiscreteMeasure(x, w)
```
"""
struct DiscreteMeasure{𝕋,𝕏,𝕎} <: AbstractDiscreteMeasure
    n::Int64
    x::𝕏
    w::𝕎

    function DiscreteMeasure(x::𝕏, w::𝕎) where {𝕋,𝕏<:AbstractVector{𝕋},𝕎<:AbstractVector}
        @assert length(w) == length(x)
        @assert allequal(length, x)
        new{𝕋,𝕏,𝕎}(length(first(x)), x, w)
    end
end

"""
    order(d::DiscreteMeasure)

Return the number of support points in `d`.

This generic interface method is available to every `AbstractDiscreteMeasure` subtype
that implements `support`.
"""
order(d::AbstractDiscreteMeasure) = length(support(d))

""" 
    ndims(d::DiscreteMeasure)

Return the dimension of `d`'s support points.
"""
ndims(d::DiscreteMeasure) = d.n

""" 
    ProductDiscreteMeasure(dms)

Construct a product discrete measure from an array of DiscreteMeasures `dms`, where `dms` are the marginals of the resulting product measure.

# Arguments
- `dms::AbstractVector{<:DiscreteMeasure}`: Marginal discrete measures.

# Fields
- `marginals`: The input marginal measures.
- `x`: Cartesian-product support points.
- `w`: Products of the corresponding marginal weights.

# Example
```julia
x1 = [1.0, 2.0, 3.0]
w1 = [0.3, 0.6, 0.1]
dm1 = DiscreteMeasure(x1, w1)

x2 = [3.0, 4.0]
w2 = [0.4, 0.6]
dm2 = DiscreteMeasure(x2, w2)

pdm = ProductDiscreteMeasure([dm1, dm2])

julia> pdm.x
6-element Vector{Vector{Float64}}:
 [1.0, 3.0]
 [2.0, 3.0]
 [3.0, 3.0]
 [1.0, 4.0]
 [2.0, 4.0]
 [3.0, 4.0]

julia> pdm.w
6-element Vector{Float64}:
 0.12
 0.24
 0.04000000000000001
 0.18
 0.36
 0.06
```
"""
struct ProductDiscreteMeasure{𝕄,𝕏,𝕎} <: AbstractDiscreteMeasure
    marginals::𝕄
    x::𝕏
    w::𝕎

    function ProductDiscreteMeasure(dms::𝕄) where {𝕄<:AbstractVector{<:DiscreteMeasure}}
        x, w = _product_measure(support.(dms), weights.(dms))
        new{𝕄,typeof(x),typeof(w)}(dms, x, w)
    end
end


"""
    ProductDiscreteMeasure(pdms::ProductDiscreteMeasure, dms::DiscreteMeasure)

Construct the product of `pdms` and `dms`.

# Arguments
- `pdms::ProductDiscreteMeasure`: Existing product measure.
- `dms::DiscreteMeasure`: Additional marginal measure.
"""
function ProductDiscreteMeasure(pdms::ProductDiscreteMeasure, dms::DiscreteMeasure)
    x = vcat(support.(marginals(pdms)), [support(dms)])
    w = vcat(weights.(marginals(pdms)), [weights(dms)])

    ProductDiscreteMeasure(DiscreteMeasure.(x, w))
end

"""
    ProductDiscreteMeasure(pdms::ProductDiscreteMeasure, dms::𝕋) where {𝕋 <: AbstractVector{<:DiscreteMeasure}}

Construct the product of `pdms` and each measure in `dms`.

# Arguments
- `pdms::ProductDiscreteMeasure`: Existing product measure.
- `dms::AbstractVector{<:DiscreteMeasure}`: Additional marginal measures.
"""
function ProductDiscreteMeasure(
    pdms::ProductDiscreteMeasure,
    dms::𝕋,
) where {𝕋<:AbstractVector{<:DiscreteMeasure}}
    x = vcat(support.(marginals(pdms)), support.(dms))
    w = vcat(weights.(marginals(pdms)), weights.(dms))

    ProductDiscreteMeasure(DiscreteMeasure.(x, w))
end

function ==(a::T, b::T) where {T<:AbstractDiscreteMeasure}
    n = nfields(a)
    all(getfield.(Ref(a), 1:n) .== getfield.(Ref(b), 1:n))
end

function isapprox(a::T, b::T; kwargs...) where {T<:AbstractDiscreteMeasure}
    n = nfields(a)
    all(isapprox(getfield.(Ref(a), 1:n), getfield.(Ref(b), 1:n); kwargs...))
end


""" 
    marginals(d::ProductDiscreteMeasure)

Return the marginal discrete measures that define `d`.
"""
marginals(d::ProductDiscreteMeasure) = d.marginals

""" 
    ndims(d::ProductDiscreteMeasure)

Return the dimension of `d`'s Cartesian-product support points.
"""
ndims(d::ProductDiscreteMeasure) = length(first(d.x))

""" 
    support(d::AbstractDiscreteMeasure)

Return the support points of `d`.

Custom `AbstractDiscreteMeasure` subtypes must implement this interface method and keep
its result aligned elementwise with `weights(d)`.
"""
support(d::AbstractDiscreteMeasure) = d.x

""" 
    weights(d::AbstractDiscreteMeasure)

Return the weights of `d`.

Custom `AbstractDiscreteMeasure` subtypes must implement this interface method and keep
its result aligned elementwise with `support(d)`.
"""
weights(d::AbstractDiscreteMeasure) = d.w
export DiscreteMeasure, ProductDiscreteMeasure
export support, weights, marginals, order

end
