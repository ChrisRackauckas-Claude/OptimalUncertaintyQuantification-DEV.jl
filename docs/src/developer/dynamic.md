```@meta
CurrentModule = OUQDiffEq
```

# Dynamic OUQ Internals

`OUQDiffEq` extends the static pipeline ([Architecture Overview](@ref)) to
objectives that depend on the solution of an ODE. It reuses OUQBase's reduction
machinery unchanged and adds three pieces: a **flow-map abstraction**, an
**`EvalAt` lowering**, and a **sense-conservative objective reduction**. The
user-facing story is in [Dynamic OUQ: Slotine](@ref); this page is the
architecture.

## The problem shape

The uncertain inputs are (a subset of) the ODE's **initial conditions**. An
[`OUQIVPModel`](@ref) stores three things (in
[`interface.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQDiffEq.jl/src/interface.jl)):

- `problem::ODEProblem` — the compiled SciML problem;
- `u0map` — a map from each ODE state to either a random variable (uncertain) or a
  numeric value (deterministic);
- `flowmap_alg::AbstractOUQFlowmapAlgorithm` — how to turn an initial condition
  into the observed state at a time `τ`.

The `OUQIVPModel(system; u0map, tspan, flowmap_alg)` constructor `mtkcompile`s the
system, reads each uncertain variable's bounds via `getbounds`, and uses the box
midpoint as the nominal ODE initial condition; the original `u0map` (with random
variables intact) is retained for the reduction.

## The flow-map abstraction

Two subtypes of [`AbstractOUQFlowmapAlgorithm`](@ref):

| Algorithm                              | Mechanism                                                             | Cost                                    | Accuracy                          |
| -------------------------------------- | -------------------------------------------------------------------- | --------------------------------------- | --------------------------------- |
| [`PointwiseSolveFlowmapAlgorithm`](@ref) | Re-solves the ODE for each support point (`remake` + `solve`).       | one ODE solve per support point         | exact up to ODE-solver tolerances |
| [`ReachabilityFlowmapAlgorithm`](@ref)   | Encloses the whole solution set once (e.g. `TMJets`), then evaluates the Taylor-model enclosure per support. | one reachability solve at construction  | approximate surrogate (see below) |

Both are unified behind a single opaque call term (in
[`flowmap.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQDiffEq.jl/src/flowmap.jl)):

```julia
evalat_f(τ, evaluator, StateRef(state), u0_values...)
```

- **Pointwise** `evalat_f` remakes the ODE problem with the uncertain states set
  to `u0_values`, solves, and returns `sol(τ; idxs = state)`.
- **Reachability** `evalat_f` places `u0_values` into the (full-dimensional)
  initial box, normalises the point into the Taylor model's `[-1, 1]ⁿ` domain, and
  evaluates the pre-computed state enclosure — returning an **interval**.

`StateRef` wraps the symbolic state so it embeds as constant data in the term
rather than being traced; the uncertain random variables become the term's
*symbolic* arguments, so OUQBase's substitution flows through them unchanged.

## The `EvalAt` lowering

A dynamic objective is written with `EvalAt(τ)(state)` (a ModelingToolkit
operator). Reduction proceeds in two symbolic passes:

1. `extract_evalat_terms` walks the objective and collects the distinct
   `(state, τ)` pairs (recursing through `𝔼`/`ℙ`, `Equation`/`Inequality`, and
   const wrappers). Times must be numeric — a symbolic `τ` is rejected.
2. `build_flowmap_evaluators` builds, per unique time slice, the evaluator
   appropriate to the flow-map algorithm (a single shared evaluator for pointwise;
   one Taylor-model evaluator per time slice for reachability, plus the flowpipe).
3. `lower_evalat` rewrites every `state(τ)` term into
   `evalat_f(τ, evaluator_for(τ), StateRef(state), uncertain_rvs...)`.

## Sense-conservative objective reduction

`reduce_dynamic_objective(ouq_sys, dependency_expr, lower, sense)` (in
[`dynamic.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQDiffEq.jl/src/optimization_problems/dynamic.jl))
is the dynamic counterpart of OUQBase's `reduce_compound_objective`, differing in
three ways:

1. **The measure is inferred from `dependency_expr`** (the sum of the uncertain
   initial-condition random variables), not from the `𝔼`/`ℙ` body — because the
   body contains opaque `evalat_f` calls, not the raw random variables.
2. **The body is `lower`-ed** (EvalAt → `evalat_f`) *before* supports are
   substituted.
3. **Interval enclosures are collapsed conservatively for `sense` — once, at the
   objective root.**

That last point is the crux for the reachability flow map, whose `evalat_f`
returns an interval. The `𝔼`/`ℙ` nodes themselves stay *interval-valued*: a `ℙ`
condition in `≤`-normal form (`Δ ≤ 0`) is mapped through `indicator_enclosure(Δ)
= [certainly, possibly]` (with `possibly_indicator(Δ) = inf(Δ) ≤ 0`,
`certainly_indicator(Δ) = sup(Δ) ≤ 0`), and an `𝔼` integrand keeps its raw
enclosure. Ordinary interval arithmetic (`Interval <: Real`) then carries a
guaranteed enclosure through the *whole compound expression*, and a single
resolution is applied at the root:

| `sense`    | Root collapse of the (interval-valued) reduced objective |
| ---------- | --------------------------------------------------------- |
| `MaxSense` | `interval_upper_value(v) = sup(v)` (over-approximation)    |
| `MinSense` | `interval_lower_value(v) = inf(v)` (under-approximation)   |

Collapsing at the root rather than per node is what makes negative-polarity
compounds sound: maximizing `𝔼(a) − 𝔼(b)` needs `sup(a) − inf(b)` — which
interval subtraction delivers — not the per-node `sup(a) − sup(b)`; `1 − ℙ(A)`
likewise resolves `A` with the correct endpoint automatically. The cost is
standard interval dependency widening when the same node value is reused
(`𝔼(x) − 𝔼(x)` has the enclosure's width rather than being 0) — conservative,
never direction-reversed.

For a bare `ℙ` objective the root collapse reproduces the familiar semantics
exactly (root `sup` of `Σ wᵢ·[certᵢ, possᵢ]` is the *possibly* probability, root
`inf` the *certainly* one), so for a fixed candidate measure the reachability
probability brackets the exact (pointwise) one:
`ℙ_certainly ≤ ℙ_exact ≤ ℙ_possibly`. Flipping the inequality direction (`≲` vs
`≳`) flips the `≤`-normal form automatically, and the complementary resolutions
partition the mass (`possibly(≲) + certainly(≳) = 1`). This is why `sense` must be
fixed at *construction*, not just at solve time. The pointwise flow map is
unaffected by all of this: its `evalat_f` returns exact Floats, no interval is
ever created, and the root collapse is the identity.

## Backend support and guards

Dynamic problems are compiled only for `StengerReductionData` with
`OptimizationLang(Oracle())` — the flow map is a numeric callable, incompatible
with the algebraic (`JuMPLang`) and symbolic-derivative backends, which error
informatively. The final compilation reuses OUQBase's
`compile_oracle_optimization_problem`, so the resulting `OptimizationProblem` is
solved exactly like a static oracle problem.

The reachability path additionally requires **one distinct random variable per
uncertain state**, so the initial set is a hyperrectangle; a shared random variable
is accepted by the pointwise path but rejected (with a "hyperrectangle" error) by
the reachability path.

## Rigor caveat (reachability)

Point-evaluating the TMJets flowpipe *in the initial-condition variables* is not a
certified flow-map query. The Taylor-model remainder validates the **time**
direction, but the flow map's **spatial** polynomial truncation is not covered by
the remainder. Empirically (the slotine example) containment violations grow from
~1e-10 at the domain centre to `O(radius^(orderQ+1))` at the corners of the initial
set (≈5e-3 at `orderQ = 2`; ≈5e-5 at `orderQ = 4`, `abstol = 1e-10`,
non-adaptive). The sense-conservative resolvers above are exact *relative to this
surrogate enclosure*, not to the true trajectory. For accuracy, raise `orderQ` /
tighten `abstol`; for certified per-support bounds, use
[`PointwiseSolveFlowmapAlgorithm`](@ref). This is documented on the
[`ReachabilityFlowmapAlgorithm`](@ref) docstring; a fuller treatment lives in the
project's flow-map certification notes.
