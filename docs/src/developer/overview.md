```@meta
CurrentModule = OUQBase
```

# Architecture Overview

A tour of how a user-level OUQ problem turns into a numeric optimisation problem.
The running example is the flood model from
[`OUQBase.jl/test/FloodProblem/Q_only.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/test/FloodProblem/Q_only.jl)
(see the [Static OUQ: Flood](@ref) tutorial). The dynamic (ODE) pipeline is
covered separately in [Dynamic OUQ Internals](@ref).

## 0. Package layout

The repository is a workspace of four packages, each owning a slice of the
pipeline:

| Package              | Owns                                                                                                                              |
| -------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| **OUQBase**          | The symbolic interface ([`@random_variables`](@ref), [`OUQSystem`](@ref), [`OUQProblem`](@ref)) and the two static reductions plus their three optimisation backends. |
| **OUQDiffEq**        | Dynamic OUQ: [`OUQIVPModel`](@ref OUQDiffEq.OUQIVPModel), the `EvalAt` lowering, and the flow-map evaluators.                      |
| **CanonicalMoments** | `RawMomentSequence`, `CanonicalMomentSequence`, `DiscreteMeasureTransform1`, and the support/weight algorithms.                    |
| **DiscreteMeasures** | `DiscreteMeasure` / `ProductDiscreteMeasure` plus `expectation`, `support`, `weights`, `marginals`.                               |

`OUQBase` re-exports the public support/weight algorithm selectors of
`CanonicalMoments` (`PolyRootsSupportAlg`, `PolyWeightAlg`, `EigvalSupportAlg`,
`EigvecWeightAlg`), so end users do not depend on `CanonicalMoments` directly.

## 1. What the user writes

```julia
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end
constraints = [𝔼(Q) ~ 1320.42]

H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)
objective_expectation = 𝔼(H)
objective_probability = ℙ(H ≳ h)

ouq_sys = OUQSystem(;
    objective      = objective_expectation,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg  = StengerCanonicalMoments(),
    parameters     = pars,
)
```

Five conceptual ingredients: a **random-variable map**, an **information set**
(moment constraints), an **objective** built from the operators [`𝔼`](@ref) /
[`ℙ`](@ref), a **reduction algorithm**, and optional ModelingToolkit
**parameters**. (Dynamic problems add a sixth: a `model` — an
[`OUQIVPModel`](@ref OUQDiffEq.OUQIVPModel) — passed to `OUQSystem`.)

## 2. Symbolic operators (`𝔼`, `ℙ`)

Defined in
[`OUQBase.jl/src/operators.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/operators.jl).
[`𝔼`](@ref) and [`ℙ`](@ref) are `Symbolics.Operator` singletons (`𝔼_` / `ℙ_`).
They construct ordinary `Symbolics.term` nodes — there is no special "expectation
type" flowing through the IR; expectations are unevaluated symbolic terms whose
head is `𝔼_` / `ℙ_`. `ouq_substitute_filter` / `ouq_is_atomic` teach the
SymbolicUtils traversal to recurse *into* these operators.

`process_objective` (in
[`interface.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/interface.jl))
inspects the top operator and wraps the objective as `ExpectationObjective` or
`ProbabilityObjective`.

## 3. Building the `OUQSystem`

[`OUQSystem(; …)`](@ref) does two things at construction:

1. `objective = process_objective(objective)` — wraps it in the right objective
   type.
2. `reduction_data = create_reduction_data(constraints, random_variable_map,
   reduction_alg)` — dispatches on the reduction algorithm and builds the
   populated reduction-data object (`WinklerReductionData` or
   `StengerReductionData`).

The reduction data is where the **per-group maps** that the rest of the package
consumes are built. Every map is keyed by the same *randvargroup* symbol:
`Symbol(:_, name)` for an independent variable (`:_Q`), and the concatenation of
member names for a dependent group (`:_QKₛ`). The keys come from
[`@random_variables`](@ref) and are never invented downstream; `var_to_randvargroup`
(in
[`populate_reduction_data.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/populate_reduction_data.jl))
enforces that a variable belongs to exactly one group.

The fields of the reduction data are documented under
[Internal Data Structures](@ref); briefly they are `constraints_map`,
`discrete_measure_map`, `decision_vars_map`, and the flat `decision_vars`
(Stenger additionally stores `support_alg` / `weight_alg`).

## 4. Building the `OUQProblem`

```julia
ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Oracle()))
sol      = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited())
```

[`OUQProblem`](@ref) forwards to `construct_optimization_problem(ouq_sys,
parammap, backend; kwargs...)`, a thin wrapper (in
[`canonical_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/canonical_optim.jl))
that re-dispatches on the three axes stored on the system:

```
construct_optimization_problem(ouq_sys, reduction_data, parammap, backend, model)
                                          │                        │        │
       ┌──────────────────────────────────┘                        │        │
       ├─ WinklerReductionData                                      │        │
       └─ StengerReductionData                                      │        │
                        ┌───────────────────────────────────────────┘        │
                        ├─ OptimizationLang{Oracle}                           │
                        ├─ OptimizationLang{Symbolic}          ┌───────────────┘
                        └─ JuMPLang                            ├─ nothing   (static)
                                                              └─ OUQIVPModel (dynamic → OUQDiffEq)
```

The implemented static combinations:

| Reduction | Backend                       | Notes                                                                                             |
| --------- | ----------------------------- | ------------------------------------------------------------------------------------------------- |
| Winkler   | `OptimizationLang{Symbolic}`  | [`winkler_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/winkler_optim.jl); hard moment + `Σw = 1` constraints (Ipopt) |
| Winkler   | `OptimizationLang{Oracle}`    | same file; compiled objective/constraint oracles                                                   |
| Winkler   | `JuMPLang`                    | [`jump_lang.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/jump_lang.jl); 𝔼 algebraic NLP, ℙ indicator-MIP |
| Stenger   | `OptimizationLang{Symbolic}`  | [`canonical_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/canonical_optim.jl); 𝔼 (ℙ uses `isless` indicators) |
| Stenger   | `OptimizationLang{Oracle}`    | same file; closure evaluates the measure numerically per candidate                                 |
| Stenger   | `JuMPLang`                    | `jump_lang.jl`; requires the algebraic `PolyRoots`/`PolyWeight` recovery (eigen variant errors)   |

### 4a. The Symbolic path (Stenger + Optimization)

In
[`canonical_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/canonical_optim.jl):

1. **Discrete-measure map.** `reduction_data.discrete_measure_map[k]` holds, per
   group, a `DiscreteMeasure` whose weights `w` and supports `x` are *symbolic
   expressions in the free canonical moments* (the `decision_vars`), produced by
   `CanonicalMoments.DiscreteMeasureTransform1`. The `support_alg` / `weight_alg`
   knobs select how those expressions are computed.
2. **Reduce the objective.** `reduce_compound_objective(ouq_sys)` walks the
   objective with a `SymbolicUtils.Postwalk`, applying `expectation_rewrite_rule`
   to every `𝔼(f)` node — replacing it with `expectation(single_support →
   substitute(f, vars ⇒ single_support), induced_measure)`. `process_expression`
   resolves which groups appear in `f` and assembles the induced
   `DiscreteMeasure` / `ProductDiscreteMeasure`. Compound objectives reduce node
   by node.
3. **MTK + Optimization handoff.** The reduced objective is fed to
   `OptimizationSystem` with the `decision_vars` as unknowns and the parameters,
   then `mtkcompile`-d to an `OptimizationProblem` (start = box midpoints).

### 4b. The Oracle path (Stenger)

Skips the symbolic substitution: it builds a **closure** `objective_f(candidate,
ps)` that, per optimiser call, runs each group's canonical moments through its
`DiscreteMeasureTransform1` to get a numeric measure, combines them into a
`ProductDiscreteMeasure`, and returns `expectation(ouq_obj_f, joint_law)`. This
is the path OUQDiffEq reuses via `compile_oracle_optimization_problem`. For
`ProbabilityObjective`s it is the only `OptimizationLang` path that *solves* to
the extremal value (with a global, box-constrained optimiser — the Symbolic path
constructs the `isless`-indicator problem but smooth solvers cannot cross the
indicator jumps); the JuMP indicator-MIP is the other solving backend, for the
algebraic Stenger variant.

### 4c. The Winkler paths

The decision variables are the raw supports `x_<group>_i` and weights
`w_<group>_i` themselves (no canonical-moment transform). The moment constraints
plus a `Σ w = 1` normalisation are added explicitly. For the Optimization
backends, `reduce_winkler_constraints` reuses `expectation_rewrite_rule` for the
constraint LHS. For JuMP, expectation objectives are bridged algebraically, and
probability objectives are encoded with one binary indicator per support point and
a pair of on/off indicator constraints (`convert_inequality_to_jump_leq_lhs` /
`convert_objective!` in
[`jump_lang.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/jump_lang.jl)).

## 5. Solving

`OUQProblem.optim_model` is either an `Optimization.OptimizationProblem` (solved
with `Optimization.solve(model, solver; kwargs...)`) or a
`JuMP.GenericModel{Float64}` (solved with `set_optimizer` / `optimize!` /
`objective_value`). `debug_info` carries intermediate artefacts (the compiled
objective/constraint callables, decision-variable metadata, etc.).

## 6. File map

| File | Role |
| ---- | ---- |
| [`OUQBase.jl/src/OUQBase.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/OUQBase.jl) | Module: includes + re-exports |
| [`OUQBase.jl/src/operators.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/operators.jl) | `𝔼`, `ℙ` operators; `ouq_is_atomic` / `ouq_substitute_filter` |
| [`OUQBase.jl/src/interface.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/interface.jl) | `@random_variables`, `OUQSystem`, `OUQProblem`, backends, dispatch |
| [`OUQBase.jl/src/populate_reduction_data.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/populate_reduction_data.jl) | Reduction-data construction; `process_expression`, group-key helpers |
| [`OUQBase.jl/src/optimization_problems/canonical_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/canonical_optim.jl) | Stenger symbolic + oracle; `reduce_compound_objective`, `expectation_rewrite_rule`, `compile_oracle_optimization_problem` |
| [`OUQBase.jl/src/optimization_problems/winkler_optim.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/winkler_optim.jl) | Winkler symbolic + oracle; constraint reduction |
| [`OUQBase.jl/src/optimization_problems/jump_lang.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/optimization_problems/jump_lang.jl) | JuMP backend for both reductions; 𝔼 NLP + ℙ indicator-MIP |
| [`OUQBase.jl/test/FloodProblem/Q_only.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/test/FloodProblem/Q_only.jl) | The flood example used throughout these docs |
