Consider a measure space $(\mathit{X}, \mathcal{F}, μ)$.

**Case 1: Scalar-valued random variable, Expectation information constraint:**

Let $\theta : \mathit{X} \to \mathbb{R}$ be a scalar-valued random variable.

```julia
using SymbolicOUQ, Symbolics

rand_vars = @random_variables begin
    Independent(θ, bounds = (0.5, 4.0))
end
```

The induced (push-forward) measure on $\mathbb{R}$ by $\theta$ is denoted $\mu_\theta$.

If $\mu_\theta$ is an extremal measure, then $\mu_\theta$ is a discrete measure with a finite number of support points $x_1, x_2, \ldots, x_n$ and weights $w_1, w_2, \ldots, w_n$. 

Example 1:
If $\mu_\theta$ is a discrete measure with 3 support points, this is represented in DiscreteMeasures.jl as the following 1D measure:
```julia
using DiscreteMeasures

x = [1.0, 2.0, 3.0]
w = [0.2, 0.3, 0.5]
μ_θ = DiscreteMeasure(x, w)
```
Note that each of the support points should be within the bounds of the range of the random variable $\theta$.

Now consider an information constraint on this random variable of the form: 

$\mathbb{E}[f(θ)]$ ~ c

where $f: \mathbb{R} \to \mathbb{R}$ is a scalar-valued test function that maps the range of the random variable $\theta$ to a scalar.

```julia
constraint = [
    𝔼(θ^2) ~ 2.0
]
```
Thus, the test function $f(x) = x^2$ where $x$ is the range of the random variable $\theta$.

For a general measure, this expectation is calculated by taking the Lebesgue integral of the test function $f$ with respect to the measure.

For the particular case of a discrete measure $μ_\theta$, the expectation is calculated by taking the weighted sum: 

$\mathbb{E}[f(θ)] = \sum_{i=1}^n f(x_i) w_i$ where $x_i$ are the support points and $w_i$ are the weights of the discrete measure.

One can perform this reduction using the following simplification rule: 

```julia
expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(θ => args)), μ_θ)
```

breaking down the rule for 𝔼(θ^2):

- `~f` captures the test function $f(x) = x^2$ for $x$ is the range of the random variable $\theta$.
- For the given discrete measure, `x` can only take on the 3 values: 1.0, 2.0, 3.0.
- Thus, `args` will be the scalar support values $x_i$ (1.0, 2.0, 3.0 in turn) with θ replaced by these $f(x_i)$, and the weighted sum taken appropriately.   

**Case 2: Scalar-valued random variable, Probabilistic information constraint:**

Consider an information constraint on this random variable of the form: 

$\mathbb{P}$($f(θ)$ ≳ c1) ~ c2

where $f: \mathbb{R} \to \mathbb{R}$ is a scalar-valued test function that maps the range of the random variable $\theta$ to a scalar.

This translates to: 

$\mathbb{E}$($\mathbb{I}_{f(θ) ≳ c1}$) ~ c2

where the indicator function $\mathbb{I}_{f(θ) ≳ c1}$ is 1 if $f(θ) ≳ c1$ and 0 otherwise.

This can be translated in a two-step process:

1. Transform the internal indicator function by introducing one binary indicator variable per support point and adding two indicator constraints per support point. Simplify the 

```julia
constraint = [
    𝔼(θ^2) ~ 2.0
]
```










