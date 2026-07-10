```@meta
CurrentModule = OUQBase
```

# Getting Started

This page walks through the four ingredients of every static OUQ problem and how
they fit together. For a complete, runnable problem across all backends see
[Static OUQ: Flood](@ref); for ODE-valued objectives see
[Dynamic OUQ: Slotine](@ref).

A static OUQ problem is assembled from:

1. a **random-variable map** — the uncertain inputs and their hard bounds;
2. an **information set** — the moment constraints that pin down the admissible
   distributions;
3. an **objective** — a functional of the distribution, written with the
   operators [`𝔼`](@ref) (expectation) or [`ℙ`](@ref) (probability);
4. a **reduction algorithm** — how the infinite-dimensional search is reduced to
   finitely many support points and weights.

## 1. Declare the random variables

[`@random_variables`](@ref) returns an `OrderedDict` mapping a *group symbol* to a
`Num` (an independent variable) or a `Vector{Num}` (a dependent group). Bounds are
mandatory.

```julia
using Symbolics, ModelingToolkit   # `~`, `≲`/`≳`, and @parameters come from here
using OUQBase

rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end
```

Each top-level `Independent(...)` line is a group that is *mutually independent*
of the other groups; passing a vector — `Independent([A, B], bounds = [...])` —
declares one *dependent* group whose members may be correlated.

## 2. Write the information constraints and the objective

Constraints and objectives are ordinary `Symbolics` expressions built from the
random variables and the OUQ operators. The constraints are a vector of
`Equation`s / `Inequality`s; the objective wraps a quantity of interest in
[`𝔼`](@ref) or [`ℙ`](@ref).

```julia
constraints = [𝔼(Q) ~ 1320.42]         # a single mean constraint

Kₛ, Zₘ, Zᵥ = 30.0, 54.5, 50.0
H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

objective = 𝔼(H)                        # or ℙ(H ≳ h) for a probability objective
```

The `≳` / `≲` operators build the symbolic inequalities that [`ℙ`](@ref) expects.

## 3. Assemble the `OUQSystem`

[`OUQSystem`](@ref) couples the objective, constraints, random-variable map and a
reduction algorithm into a single symbolic specification. The two reduction
algorithms are [`WinklerExtremalMeasures`](@ref) (extremal discrete measures with
free support points *and* weights) and [`StengerCanonicalMoments`](@ref)
(canonical-moment parametrisation that satisfies the moment constraints by
construction).

```julia
ouq_sys = OUQSystem(;
    objective,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = WinklerExtremalMeasures(),
)
```

## 4. Compile to an `OUQProblem` and solve

[`OUQProblem`](@ref) lowers the system to a concrete optimisation model. The
second positional argument selects the backend:

- `OptimizationLang(Oracle())` — an `Optimization.OptimizationProblem` whose
  objective/constraints are compiled callables (an "oracle");
- `OptimizationLang(Symbolic())` — an `Optimization.OptimizationProblem` built
  symbolically through ModelingToolkit;
- `JuMPLang()` — a `JuMP` model (algebraic; the backend that attains extremal
  probabilities via an indicator MIP).

```julia
using Optimization, OptimizationMOI, Ipopt

ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Symbolic()))
sol = solve(
    ouq_prob.optim_model,
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0),
)
sol.objective   # the OUQ bound
```

`OptimizationLang` models are solved with `Optimization.solve`; `JuMPLang` models
are solved with JuMP's own `set_optimizer` / `optimize!` / `objective_value`. Not
every (objective × reduction × backend) combination is meaningful — the
[Static OUQ: Flood](@ref) tutorial lays out the capability matrix and shows each
backend end-to-end.
