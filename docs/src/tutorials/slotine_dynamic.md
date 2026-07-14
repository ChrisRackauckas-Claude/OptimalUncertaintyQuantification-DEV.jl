```@meta
CurrentModule = OUQDiffEq
```

# Dynamic OUQ: Slotine

Dynamic OUQ bounds a functional of an **ODE solution** when the initial condition
is uncertain. The objective is written in terms of the state *at chosen
observation times*, and OUQ optimises over all initial-condition distributions
consistent with the given moment constraints.

The code below is taken from the package tests
[`OUQDiffEq.jl/test/slotine_ode_in_loop.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQDiffEq.jl/test/slotine_ode_in_loop.jl)
(pointwise flow map) and
[`OUQDiffEq.jl/test/slotine_reachability.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQDiffEq.jl/test/slotine_reachability.jl)
(reachability flow map), which are the executable source of truth.

## The model

A two-state nonlinear system (a Slotine–Li style example):

```math
\dot{x} = -y - 1.5\,x^2 - 0.5\,x^3 - 0.5, \qquad \dot{y} = 3x - y.
```

The initial conditions ``x_0, y_0`` are uncertain, each lying in ``(0.8, 1.2)``
with mean ``1.0``. We ask for the worst-case probability that the second state
dips below ``-3.1`` at ``t = 2.5``:

```math
\max_{\mu \in \mathcal{A}} \; \mathbb{P}_\mu\big(y(2.5) \le -3.1\big).
```

## 1. Define the ODE (ModelingToolkit)

```julia
using ModelingToolkit
using OUQBase, OUQDiffEq
using ModelingToolkit: t_nounits as t, D_nounits as D

vars = @variables begin
    x(t)
    y(t)
end

model_eqns = [
    D(x) ~ -y - 1.5 * x^2 - 0.5 * x^3 - 0.5
    D(y) ~ 3 * x - y
]

@named model = System(model_eqns, t, vars, [])
```

## 2. Declare the uncertain initial conditions

The uncertain inputs are the *initial values* of the states, declared with
[`@random_variables`](@ref OUQBase.@random_variables) exactly as in the static
case, together with their moment constraints:

```julia
rand_vars = @random_variables begin
    Independent(x0, bounds = (0.8, 1.2))
    Independent(y0, bounds = (0.8, 1.2))
end

constraints = [
    𝔼(x0) ~ 1.0
    𝔼(y0) ~ 1.0
]
```

## 3. Write the objective with `EvalAt`

Dynamic objectives refer to the state at a specific time through the
ModelingToolkit `EvalAt` operator: `EvalAt(τ)(state)` denotes the value of
`state` at time `τ`. It composes with the OUQ operators [`𝔼`](@ref OUQBase.𝔼) and
[`ℙ`](@ref OUQBase.ℙ):

```julia
objective_probability = ℙ(EvalAt(2.5)(y) ≲ -3.1)
objective_expectation = 𝔼(EvalAt(2.5)(y))
```

Observation times must be **numeric** — a symbolic time is rejected, because the
flow map is only evaluated / enclosed at pinned time slices.

## 4. Choose a flow map and build the `OUQIVPModel`

The [`OUQIVPModel`](@ref) ties the ODE system to (a) the map from ODE states to
their uncertain or deterministic initial values (`u0map`), (b) the time span, and
(c) a **flow-map algorithm** — the object that turns an initial condition into the
observed state at time `τ`.

There are two flow maps:

- [`PointwiseSolveFlowmapAlgorithm`](@ref) — solves the ODE once per support point
  of the candidate measure. Exact up to the ODE solver tolerances.
- [`ReachabilityFlowmapAlgorithm`](@ref) — encloses the whole solution set with a
  reachability method (e.g. TaylorModels' `TMJets`): one reachability solve at
  construction, then fast per-support evaluation of the enclosure.

```julia
using OrdinaryDiffEqRosenbrock   # provides Rodas5P

u0map = Dict(x => x0, y => y0)   # state ⇒ its uncertain initial value
flowmap_alg = PointwiseSolveFlowmapAlgorithm(Rodas5P(); abstol = 1e-8, reltol = 1e-8)
ivp_model = OUQIVPModel(model; u0map, tspan = (0.0, 5.0), flowmap_alg)
```

## 5. Assemble and solve — the `sense` keyword

The dynamic system is built like any [`OUQSystem`](@ref OUQBase.OUQSystem), passing
the `OUQIVPModel` as `model`. Only `StengerCanonicalMoments` with the
`OptimizationLang(Oracle())` backend is supported for dynamic problems (the flow
map is a numeric callable, incompatible with the algebraic/symbolic backends).

The optimisation direction is set explicitly with `sense` — there is no hard-coded
sign. For the *worst-case* (maximum) probability, pass `Optimization.MaxSense`:

```julia
using Optimization, OptimizationBBO

ouq_sys = OUQSystem(;
    objective = objective_probability,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)

ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Oracle()); sense = Optimization.MaxSense)

sol = solve(
    ouq_prob.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters = 1000, maxtime = 100.0, verbose = false,
)
sol.objective    # ≈ 0.29 with the pointwise flow map
```

The `sense` keyword is required at *construction*, not just at solve time: for the
reachability flow map it selects a direction-conservative resolution of the
interval-valued enclosure (see [Dynamic OUQ Internals](@ref) and §8).

## 6. Compound and expectation objectives

Several `EvalAt` terms — at different times and on different states — can appear in
one objective; each is lowered independently and the compound objective is reduced
node by node, exactly as in the static case:

```julia
ouq_sys_compound = OUQSystem(;
    objective = 𝔼(EvalAt(2.5)(y)) + 𝔼(EvalAt(4.0)(y)) + 𝔼(EvalAt(4.5)(x)),
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_compound = OUQProblem(ouq_sys_compound, OptimizationLang(Oracle()))
```

Expectation objectives (`𝔼(EvalAt(τ)(state))`) work with no extra effort — they
share the same lowering as the probability objective.

## 7. Mixed uncertain / deterministic initial conditions

Not every state needs to be uncertain. Map the deterministic states to a numeric
value and the uncertain ones to random variables; the induced measure only carries
the uncertain dimensions. Here `x` is uncertain and `y` starts at a fixed `1.0`:

```julia
rand_vars_mixed = @random_variables begin
    Independent(x0m, bounds = (0.8, 1.2))
end
constraints_mixed = [𝔼(x0m) ~ 1.0]

ivp_model_mixed =
    OUQIVPModel(model; u0map = Dict(x => x0m, y => 1.0), tspan = (0.0, 5.0), flowmap_alg)

ouq_sys_mixed = OUQSystem(;
    objective = objective_probability,
    model = ivp_model_mixed,
    constraints = constraints_mixed,
    random_variable_map = rand_vars_mixed,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_mixed =
    OUQProblem(ouq_sys_mixed, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
```

## 8. Reachability flow map and its conservatism

Swapping the flow map to [`ReachabilityFlowmapAlgorithm`](@ref) encloses the
trajectory set with a Taylor-model reachability solve. Everything else is
identical:

```julia
using TaylorModels, ReachabilityAnalysis

flowmap_alg = ReachabilityFlowmapAlgorithm(
    TMJets(abstol = 1e-4, orderT = 4, orderQ = 2, adaptive = true),
)
ivp_model = OUQIVPModel(model; u0map, tspan = (0.0, 5.0), flowmap_alg)

ouq_sys = OUQSystem(;
    objective = objective_probability,   # ℙ(EvalAt(2.5)(y) ≲ -3.1)
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
```

Because the flow map returns an *interval* enclosure rather than a point, the
probability is resolved conservatively **in the direction of `sense`**: under
`MaxSense` an event counts if it is *possibly* true (over-approximation), so the
reachability probability upper-bounds the exact (pointwise) one; under `MinSense`
it counts only if *certainly* true, giving a lower bound. The two therefore
bracket the exact value:

```math
\mathbb{P}_{\text{certainly}} \;\le\; \mathbb{P}_{\text{exact}} \;\le\;
\mathbb{P}_{\text{possibly}}.
```

This conservatism extends to *compound* objectives — `1 - ℙ(A)`,
`𝔼(EvalAt(τ₁)(y)) - 𝔼(EvalAt(τ₂)(x))`, and so on: the 𝔼/ℙ terms stay
interval-valued, interval arithmetic carries a guaranteed enclosure through the
surrounding expression, and the collapse to a number happens once, at the
objective root, in the direction of `sense`. So a subtracted term automatically
contributes its *opposite* bound, as a valid bound of the whole expression
requires (see [Dynamic OUQ Internals](@ref)).

The reachability path additionally requires **one distinct random variable per
uncertain state** (so the initial set is a hyperrectangle); sharing a random
variable across states is accepted by the pointwise path but rejected by the
reachability path.

!!! warning "Reachability point-evaluation is an approximate surrogate"
    Point-evaluating the TMJets flowpipe *in the initial-condition variables* is
    not a certified flow-map query: the Taylor-model remainder validates the time
    direction, but the spatial polynomial truncation is not covered. Containment
    violations grow like `O(radius^(orderQ+1))` toward the corners of the initial
    set. Raise `orderQ` / tighten `abstol` for accuracy, or use
    [`PointwiseSolveFlowmapAlgorithm`](@ref) (exact up to ODE-solver tolerances)
    when certified per-support bounds are needed. The sense-conservative resolvers
    above are exact *relative to this surrogate*. See the
    [`ReachabilityFlowmapAlgorithm`](@ref) docstring and
    [Dynamic OUQ Internals](@ref) for the full discussion.
