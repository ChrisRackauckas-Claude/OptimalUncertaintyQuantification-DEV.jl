# Architecture Overview

A tour of how a user-level OUQ problem turns into a numeric optimisation
problem. The running example throughout is
[`OUQBase.jl/test/FloodProblem/full_independent.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/test/FloodProblem/full_independent.jl).

## 0. Package layout

The repository is a workspace of three packages. Each owns a distinct slice of
the pipeline:

| Package              | Owns                                                                                                                                          |
| -------------------- | --------------------------------------------------------------------------------------------------------------------------------------------- |
| **OUQBase**          | Symbolic interface (`@random_variables`, `AdmissibleSet`, `OUQSystem`, `OUQProblem`) and the two reduction transformations.                   |
| **CanonicalMoments** | `RawMomentSequence`, `CanonicalMomentSequence`, `StieltjesTransform`, `DiscreteMeasureTransform1`, and the support/weight algorithms.         |
| **DiscreteMeasures** | `DiscreteMeasure` / `ProductDiscreteMeasure` plus `expectation`, `support`, `weights`, `marginals`.                                           |

OUQBase reexports the public symbols of CanonicalMoments
(`PolyRootsSupportAlg`, `EigvalSupportAlg`, `PolyWeightAlg`, `EigvecWeightAlg`),
so end users do not need to depend on CanonicalMoments directly.

## 1. What the user writes

```julia
rand_vars = @random_variables begin
    Independent(Q,  bounds = (160.0, 3580.0))
    Independent(Kₛ, bounds = (12.55, 47.45))
    Independent(Zᵥ, bounds = (49.0, 51.0))
    Independent(Zₘ, bounds = (54.0, 55.0))
end

constraints = [𝔼(Q) ~ 1320.42, 𝔼(Q^2) ~ 2.1632e6, …]
admissible_set = AdmissibleSet(rand_vars, constraints)

H = (Q/(300*Kₛ*NaNMath.sqrt((Zₘ-Zᵥ)/5000)))^(3/5)
objective_expectation = 𝔼(H)
objective_probability = ℙ(H ≳ h)

ouq_sys = OUQSystem(; objective = objective_expectation,
                      admissible_set,
                      reduction_alg = StengerCanonicalMoments(),
                      parameters    = pars)
```

Five conceptual ingredients: a **random variable map**, an **information set**
(moment constraints), an **objective** built from the operators `𝔼` / `ℙ`, a
**reduction algorithm**, and optional MTK **parameters**.

## 2. Symbolic operators (`𝔼`, `ℙ`)

Defined in [`OUQBase.jl/src/operators.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/operators.jl). Both are
`Symbolics.Operator` singletons. They construct ordinary `Symbolics.term`
nodes — there is no special "expectation type" floating through the IR;
expectations are simply unevaluated symbolic terms whose head is `𝔼_` / `ℙ_`.

`process_objective` ([`interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl)) inspects the
top operator and tags the objective as either `ExpectationObjective` or
`ProbabilityObjective`.

## 3. Building the `OUQSystem`

[`OUQSystem(; …)`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl) does two things at
construction:

1. `objective = process_objective(objective)` — wraps in the right
   `ObjectiveType`.
2. `reduction_data = ReductionData(admissible_set, reduction_alg)` — this is
   where the **per-group maps** that the rest of the package consumes get
   built. `reduction_data` is "the populated `reduction_alg`" (same type, but
   with its `OrderedDict` fields filled in).

The OUQSystem then exposes four read-only views, which are also the named
exports of the package:

| Accessor              | Type                                              | What it holds                                                              |
| --------------------- | ------------------------------------------------- | -------------------------------------------------------------------------- |
| [`random_variable_map`](@ref) | `OrderedDict{Symbol, Union{Num,Vector{Num}}}`     | group symbol → its `Num` (independent) or `Vector{Num}` (dependent group)  |
| [`constraints_map`](@ref)     | `OrderedDict{Symbol, Vector{Eq/Ineq}}`            | group symbol → constraints that only involve variables in that group       |
| [`raw_moments_map`](@ref)     | `OrderedDict{Symbol, RawMomentSequence}`          | group symbol → numeric raw-moment vector with bounds (canonical only)      |
| [`p_free_map`](@ref)          | `OrderedDict{Symbol, Vector{Num}}`                | group symbol → free decision variables `p_free<group>_i` (canonical only)  |

For the flood example the **group key** of an independent variable is
`Symbol(:_, nameof(var))`, so `random_variable_map` has keys
`:_Q, :_Kₛ, :_Zᵥ, :_Zₘ`. This is set up by the
[`@random_variables`](@ref) macro (`_build_independent_expr` in
[`interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl)).

### 3a. `constraints_map`

[`create_constraints_map`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/discrete_measures.jl)
walks each constraint, requires it to mention exactly one group (single random
variable check via `get_ordered_group_names(...; ensure_singleton=true)`), and
appends it to that group's bucket. After this pass the four `𝔼(Q)`,
`𝔼(Q^2)`, … constraints land under `:_Q`, the two `𝔼(Kₛ)`-style constraints
land under `:_Kₛ`, and so on.

### 3b. `raw_moments_map`

Built by
[`create_raw_moments_map`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)
which calls
[`RawMomentSequence(random_var, constraints)`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl).
For each constraint in a group:

1. `get_raw_moment_order` strips the leading `𝔼` and the `^n` to recover the
   moment order (`𝔼(Q^2) ~ … ⇒ 2`).
2. The RHS is unwrapped to a Float via `SymbolicUtils.unwrap_const`. Symbolics
   v7 wraps numeric literals in symbolic constants, so this unwrap is required
   at the numeric boundary — same trick is used when extracting `n` from
   `Q^n`.
3. The order indexes into a `fill(NaN, num_group_cons)` vector — any hole
   raises `"Raw moments have holes"`.
4. Bounds come from `getbounds(random_var)`.

For `Q` this yields `RawMomentSequence([1320.42, 2.1632e6], 160.0, 3580.0)`.

### 3c. `p_free_map`

For each group with `n_constraints` moment equations,
[`create_free_variable_vec`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)
creates `n_supports = n_constraints + 1` new `Num`s named
`p_free<group>_i` with `bounds = (1e-5, 1.0)`. These are the **decision
variables of the optimisation** in the canonical-moment formulation. (Hard
bounds on the box `(1e-5, 1)` come from the canonical-moment parametrisation;
see CanonicalMoments.jl.)

## 4. Building the `OUQProblem`

```julia
ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())
sol      = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited())
```

`OUQProblem` ([`interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl)) just
forwards to `construct_optimization_problem`, which dispatches on four axes:

```
(ouq_sys.objective, ouq_sys.reduction_data, optimisation_language, oracle_or_symbolic)
   │                  │                      │                      │
   ├─ Expectation     ├─ WinklerExtremalM…   ├─ JuMPModel           ├─ Symbolic
   └─ Probability     └─ StengerCanonical…   └─ OptimizationModel   └─ Oracle
```

Not all 16 cells are implemented. The current matrix:

| Reduction      | Language          | Symbolic                                              | Oracle                                                  |
| -------------- | ----------------- | ----------------------------------------------------- | ------------------------------------------------------- |
| Winkler        | JuMP              | ✅ ([`winkler_extremal_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl)) | —                                                       |
| Winkler        | Optimization      | ✅ probability only ([`winkler_extremal_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl)) | —                                                       |
| Stenger        | JuMP              | ✅ ([`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)) | —                                                       |
| Stenger        | Optimization      | ✅ expectation ([`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)); probability errors | ✅ ([`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)) |

### 4a. The Symbolic path (illustrated for Stenger + Optimization)

For
`construct_optimization_problem(... ExpectationObjective, StengerCanonicalMoments, OptimizationModel, Symbolic)`
in
[`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl):

1. **Discrete-measure map.**
   `discrete_measure_map` walks `constraints_map(ouq_sys)`. For each group it
   builds a `CanonicalMoments.DiscreteMeasureTransform1(raw_moments_map[k])`
   functor and applies it to `p_free_map[k]`, returning a `DiscreteMeasure`
   whose weights `w` and supports `x` are **symbolic expressions in the
   `p_free_<group>_i`** decision variables. (The `support_alg` / `weight_alg`
   knobs — `EigvalSupportAlg`/`EigvecWeightAlg` by default or
   `PolyRootsSupportAlg`/`PolyWeightAlg` for the analytic variant — select how
   CanonicalMoments.jl computes those expressions.)
2. **Process the objective.** `process_expression` collects ordered group
   names for variables appearing inside the objective, flattens the
   corresponding random variables, and assembles an
   `induced_discrete_measure` — a `DiscreteMeasure` if the objective touches
   one group, a `ProductDiscreteMeasure` if more than one (mutual independence
   across groups).
3. **Reduce `𝔼(f)`.** A SymbolicUtils `@rule` walks the expression and
   replaces every `𝔼(f)` with
   `expectation(single_support → substitute(f, vars ⇒ single_support),
   induced_discrete_measure)`. For the flood `𝔼(H)` the result is a closed
   symbolic expression in the `p_free*` decision variables and the design
   parameter `h`.
4. **MTK + Optimization handoff.** The reduced objective is fed to
   `OptimizationSystem` with the `p_free*` as unknowns and `ouq_sys.parameters`
   as parameters, then `mtkcompile`-d to an `OptimizationProblem`. The `u0`
   defaults to the midpoint of each variable's bounds.

The Winkler/JuMP path is structurally similar but the decision variables are
the raw weights / supports themselves (no canonical-moment transform), and the
moment constraints are added explicitly to the JuMP model — see
`convert_to_JuMP_constraint!` and `add_weight_constraints!` in
[`winkler_extremal_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl).
Probability objectives are encoded with one binary indicator per support point
and a pair of indicator constraints (on / off complement) inside
`convert_objective!`.

### 4b. The Oracle path (Stenger only)

For
`construct_optimization_problem(... StengerCanonicalMoments, OptimizationModel, Oracle)`
in
[`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl) —
this path skips the symbolic substitution of expectations entirely. It instead
builds a **closure** `objective_f(p_frees_cand, ps)` that at every optimiser
call:

1. Partitions the flat candidate vector into one row per group (either
   `reshape`/`transpose` when all groups have the same length, else a
   `view`-based split).
2. Runs each row through its `DiscreteMeasureTransform1` to get a numeric
   `DiscreteMeasure` for that group.
3. Combines them into a `ProductDiscreteMeasure` (or returns the lone
   `DiscreteMeasure` if there's a single group).
4. Returns `expectation(ouq_obj_f, joint_law)`, where `ouq_obj_f` was
   pre-substituted with the design-parameter defaults so it depends only on
   the support point.

This is currently the only path that supports `ProbabilityObjective` for
Stenger — `Symbolic` errors out in `canonical_moments.jl`.

Parameter handling here is a deliberate shortcut: parameter values are merged
from MTK defaults plus a user-supplied `parammap` and `substitute`-d into the
objective immediately, so the resulting `OptimizationFunction` takes no
parameter vector.

## 5. End-to-end pointer

For the flood `full_independent.jl` problem with `StengerCanonicalMoments` and
`Oracle`:

```
@random_variables ─┐
constraints       ─┼─► AdmissibleSet
                   │
StengerCanonicalMoments() ──► ReductionData ──► populates
                                                  constraints_map  : group ⇒ [𝔼-equations]
                                                  raw_moments_map  : group ⇒ RawMomentSequence(μ₁,μ₂,…; lb,ub)
                                                  p_free_map       : group ⇒ [p_free<group>_i, …]   ← decision vars
                                                                                  │
OUQSystem(...) ◄──────────────────────────────────────────────────────────────────┘
   │
   │   OUQProblem(ouq_sys, OptimizationModel(), Oracle())
   ▼
construct_optimization_problem
   │   ── builds per-group DiscreteMeasureTransform1 functors
   │   ── builds joint_law_pdm(p_frees) closure (numeric ProductDiscreteMeasure)
   │   ── wraps `expectation(ouq_obj_f, joint_law_pdm(p))` as OptimizationFunction
   ▼
OptimizationProblem  ──► solve(...)
```

## 6. File map

| File                                                                                                                                                                                                  | Role                                                                          |
| ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------- |
| [`OUQBase.jl/src/OUQBase.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/OUQBase.jl)                                                                     | Module: includes + re-exports                                                 |
| [`OUQBase.jl/src/operators.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/operators.jl)                                                                 | `𝔼`, `ℙ` symbolic operators; `ouq_is_atomic` / `ouq_substitute_filter`        |
| [`OUQBase.jl/src/interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl)                                                                 | `@random_variables`, `AdmissibleSet`, `OUQSystem`, `OUQProblem`, dispatch     |
| [`OUQBase.jl/src/reduction_transformations/discrete_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/discrete_measures.jl)                   | Generic discrete-measure construction; `create_constraints_map`               |
| [`OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl)   | Winkler reduction; JuMP backends; probability indicator encoding              |
| [`OUQBase.jl/src/reduction_transformations/canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)                   | Stenger canonical-moment reduction; symbolic + oracle backends                |
| [`OUQBase.jl/test/FloodProblem/full_independent.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/test/FloodProblem/full_independent.jl)                       | The 4-variable flood example used throughout these docs                       |
| [`OUQBase.jl/test/FloodProblem/Q_only.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/test/FloodProblem/Q_only.jl)                                           | Minimal 1-variable variant; shows the full `OUQProblem` → `solve` path        |
