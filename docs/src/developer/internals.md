```@meta
CurrentModule = OUQBase
```

# Internal Data Structures

An [`OUQSystem`](@ref) stores its `reduction_data` — a `WinklerReductionData` or
`StengerReductionData` (both subtypes of `AbstractReductionData`) — which holds the
per-group maps the rest of the pipeline consumes. This page documents those
fields. The running example is the one-variable flood problem from
[`OUQBase.jl/test/FloodProblem/Q_only.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/test/FloodProblem/Q_only.jl)
with a single mean constraint `𝔼(Q) ~ 1320.42`.

## The randvargroup key

Every map is **keyed by the same group symbol**:

- an independent variable `x` → `Symbol(:_, :x) == :_x`;
- a dependent group `Independent([A, B], …)` → the concatenation `:_AB`, with a
  `Vector{Num}` value instead of a `Num`.

The keys are produced by [`@random_variables`](@ref) and never invented
downstream. `var_to_randvargroup` (in
[`populate_reduction_data.jl`](https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl/blob/main/OUQBase.jl/src/populate_reduction_data.jl))
enforces that each variable belongs to exactly one group. The leading underscore
avoids collision with the variable's own `nameof`.

## The reduction-data fields

Both reduction types share four fields; `StengerReductionData` adds two more.

| Field                  | Type                                                       | What it holds                                                                                     |
| ---------------------- | --------------------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| `constraints_map`      | `OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}` | group ⇒ the information constraints that mention only that group's variables.                     |
| `discrete_measure_map` | `OrderedDict{Symbol, DiscreteMeasure}`                    | group ⇒ its symbolic `DiscreteMeasure` (supports & weights are symbolic in the decision vars).    |
| `decision_vars_map`    | `OrderedDict{Symbol, Vector{Num}}`                        | group ⇒ the decision variables introduced for that group.                                         |
| `decision_vars`        | `Vector{Num}`                                             | the flat concatenation of all groups' decision variables — the optimiser's unknowns.              |
| `support_alg`\*        | `<: AbstractSupportAlg`                                   | *(Stenger only)* algorithm recovering support points from canonical moments.                      |
| `weight_alg`\*         | `<: AbstractWeightAlg`                                    | *(Stenger only)* algorithm recovering weights from canonical moments.                             |

The two reductions differ entirely in **what the `discrete_measure_map` entries
and `decision_vars` are**.

### Winkler — supports and weights are the decision variables

For `WinklerReductionData`, each group's `DiscreteMeasure` is built from **fresh
symbolic decision variables**: the support coordinates `x_<group>_i` (bounded by
the variable's own bounds) and the weights `w_<group>_i` (bounded `(0, 1)`). There
are `n_supports = length(constraints_map[group]) + 1` of them. With one constraint
on `Q`, that is two support points:

```julia
# reduction_data.discrete_measure_map[:_Q]  ⇒  DiscreteMeasure with
#   supports = [x_Q_1, x_Q_2]      (bounds (160.0, 3580.0))   ← fresh decision vars
#   weights  = [w_Q_1, w_Q_2]      (bounds (0.0,   1.0))      ← fresh decision vars
```

The moment equations and a per-group normalisation `sum(weights) == 1` are added
to the optimiser explicitly (they are *not* satisfied automatically).

### Stenger — free canonical moments are the decision variables

For `StengerReductionData`, each group's `DiscreteMeasure` has supports and weights
that are **closed-form expressions in the free canonical moments** (the decision
variables), produced by `CanonicalMoments.DiscreteMeasureTransform1` from that
group's moment sequence:

```julia
# reduction_data.discrete_measure_map[:_Q]  ⇒  DiscreteMeasure with
#   supports = [f₁(p…), f₂(p…)]     ← expressions in the free canonical moments
#   weights  = [g₁(p…), g₂(p…)]
```

The exact form of the `fᵢ`, `gᵢ` depends on the `(support_alg, weight_alg)` pair:

- `EigvalSupportAlg` / `EigvecWeightAlg` (default) — supports/weights come from a
  Jacobi-matrix eigen-decomposition; the expressions contain `eigvals`/`eigvecs`
  calls and are opaque to algebraic backends (this is why `JuMPLang` rejects the
  eigen variant).
- `PolyRootsSupportAlg` / `PolyWeightAlg` (the analytic variant) — closed-form
  root-finding / partial-fraction expressions, which *are* algebraic and work with
  `JuMPLang`.

Because the canonical-moment parametrisation satisfies the moment constraints **by
construction**, no explicit moment constraints are added to the optimiser; the box
on the free moments is the only feasibility region.

## Invariants

- Every map on a given reduction data has the **same set of keys**.
- `decision_vars == reduce(vcat, values(decision_vars_map))` — the flat vector is
  exactly the per-group vectors concatenated in group order.
- Constraint splitting (global `constraints` → per-group `constraints_map`) happens
  inside `create_constraints_map`; a constraint touching more than one group raises
  there.
- Canonical moments cannot represent a dependent group:
  `create_reduction_data(..., StengerCanonicalMoments())` on a `Vector{Num}` group
  raises *"not independent"*.

## How the maps are consumed

`construct_optimization_problem` (see [Architecture Overview](@ref)) reads
`discrete_measure_map` and `decision_vars` to build the objective:
`process_expression` combines the per-group measures into a
`ProductDiscreteMeasure` when the objective spans multiple groups (or returns the
lone `DiscreteMeasure`), and `reduce_compound_objective` /
`expectation_rewrite_rule` rewrite every `𝔼(f)` against that joint measure. The
Winkler path additionally consumes `constraints_map` to emit the explicit moment +
normalisation constraints.
