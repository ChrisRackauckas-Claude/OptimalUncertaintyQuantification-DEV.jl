# Internal Data Structures

The four `OrderedDict`s an `OUQSystem` exposes for downstream code. Every map
is **keyed by the same group symbol** (`Symbol(:_, var_name)` for an
independent variable, `Symbol(:_, var1, var2, …)` for a dependent group), so
they line up by key. Examples below assume the four-variable flood problem
in
[`OUQBase.jl/test/FloodProblem/full_independent.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/test/FloodProblem/full_independent.jl)
with two moment equations per variable (`𝔼(Q)`, `𝔼(Q^2)`, …).

| Accessor              | Type                                                          | What it holds                                                                                          | Example for `:_Q` (flood)                                                                       |
| --------------------- | ------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------- |
| [`random_variable_map`](@ref) | `OrderedDict{Symbol, Union{Num, Vector{Num}}}`                | group ⇒ its `Num` (independent group) or `Vector{Num}` (dependent group of correlated vars)            | `:_Q => Q`  *(a `Num`; a dependent example would be `:_QKₛ => [Q, Kₛ]`)*                        |
| [`constraints_map`](@ref)     | `OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}`    | group ⇒ moment / probability constraints that mention only variables of that group                    | `:_Q => [𝔼(Q) ~ 1320.42, 𝔼(Q^2) ~ 2.1632e6]`                                                  |
| [`raw_moments_map`](@ref)     | `OrderedDict{Symbol, CanonicalMoments.RawMomentSequence}`     | group ⇒ numeric raw-moment vector + support bounds. **Stenger only**; `nothing` for Winkler            | `:_Q => RawMomentSequence([1320.42, 2.1632e6], 160.0, 3580.0)`                                  |
| [`p_free_map`](@ref)          | `OrderedDict{Symbol, Vector{Num}}`                            | group ⇒ free decision variables of the canonical-moment optimisation, each bounded `(1e-5, 1.0)`. **Stenger only**; `nothing` for Winkler. Length = `length(constraints) + 1` | `:_Q => [p_free_Q_1, p_free_Q_2, p_free_Q_3]`                                                   |

Full flood example (every group, populated):

```julia
random_variable_map = OrderedDict(
    :_Q  => Q,
    :_Kₛ => Kₛ,
    :_Zᵥ => Zᵥ,
    :_Zₘ => Zₘ,
)

constraints_map = OrderedDict(
    :_Q  => [𝔼(Q)  ~ 1320.42, 𝔼(Q^2)  ~ 2.1632e6],
    :_Kₛ => [𝔼(Kₛ) ~ 30.0,    𝔼(Kₛ^2) ~ 949.137],
    :_Zᵥ => [𝔼(Zᵥ) ~ 50.0,    𝔼(Zᵥ^2) ~ 7501.0/3.0],
    :_Zₘ => [𝔼(Zₘ) ~ 54.5,    𝔼(Zₘ^2) ~ 8911.0/3.0],
)

raw_moments_map = OrderedDict(
    :_Q  => RawMomentSequence([1320.42, 2.1632e6],    160.0, 3580.0),
    :_Kₛ => RawMomentSequence([30.0,    949.137],     12.55, 47.45),
    :_Zᵥ => RawMomentSequence([50.0,    7501.0/3.0],  49.0,  51.0),
    :_Zₘ => RawMomentSequence([54.5,    8911.0/3.0],  54.0,  55.0),
)

p_free_map = OrderedDict(
    :_Q  => [p_free_Q_1,  p_free_Q_2,  p_free_Q_3],
    :_Kₛ => [p_free_Kₛ_1, p_free_Kₛ_2, p_free_Kₛ_3],
    :_Zᵥ => [p_free_Zᵥ_1, p_free_Zᵥ_2, p_free_Zᵥ_3],
    :_Zₘ => [p_free_Zₘ_1, p_free_Zₘ_2, p_free_Zₘ_3],
)
```

## Invariants

- Every map present on a given `OUQSystem` has the **same set of keys** — if a
  group exists in `random_variable_map` it must exist in every other map the
  algorithm populates.
- Keys come from `@random_variables` and are never invented downstream; if you
  need a new key you must declare a new random-variable group at the symbolic
  level.
- The constraint splitting (global `AdmissibleSet.constraints` → per-group
  `constraints_map`) happens inside the reduction transformation, not in
  `AdmissibleSet` itself, so constraints that touch multiple groups raise
  there.

## Notes on the keys

- The leading underscore (`:_Q`) is intentional and produced by the
  [`@random_variables`](@ref) macro to avoid collision with the variable's own
  `nameof`.
- For a dependent group declared as `Independent([Q, Kₛ], bounds=…)` the key is
  `Symbol(:_, :Q, :Kₛ) == :_QKₛ` and the value is `Vector{Num}` instead of
  `Num`; in that case canonical moments is **not** applicable —
  `create_raw_moments_map` errors with *"Group is not independent, cannot use
  canonical moments"*.
- A single random variable can belong to **only one** group; `get_group_name`
  (in
  [`OUQBase.jl/src/interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl))
  enforces this.

## A fifth, derived map: `discrete_measure_map`

Not stored on `OUQSystem` — `discrete_measure_map` is a **function** (not a
field) that you call to materialise the per-group discrete measure on demand
inside `construct_optimization_problem`. Same key set as the four maps above.

```julia
discrete_measure_map(ouq_sys::OUQSystem,
                     reduction_alg::AbstractReductionAlgorithm,
                     oracle_or_symbolic::OracleOrSymbolic
                     ) :: OrderedDict{Symbol, DiscreteMeasures.DiscreteMeasure}
```

There is no abstract method body — `discrete_measure_map` is declared as a
generic in
[`interface.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/interface.jl)
and the concrete methods live next to each reduction. Dispatch matrix:

| Dispatch                                                                       | Definition                                                                                                                                                                                                                                                | What it returns                                                                                                                                                                                                                              |
| ------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `(ouq_sys, ::WinklerExtremalMeasures, ::Symbolic)`                             | [`discrete_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/discrete_measures.jl)                                                                                          | Fresh symbolic decision vars per support: `x_<group>_i` bounded by the variable's bounds, `w_<group>_i` bounded `(0.0, 1.0)`                                                                                                                 |
| `(ouq_sys, ::WinklerExtremalMeasures, ::Oracle)`                               | [`discrete_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/discrete_measures.jl)                                                                                          | `@error "Not implemented"`                                                                                                                                                                                                                   |
| `(ouq_sys, ::StengerCanonicalMoments, ::Symbolic)`                             | [`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)                                                                                          | Each group's `(w, x)` produced by `DiscreteMeasureTransform1(raw_moments_map[k])(p_free_map[k]; support_alg, weight_alg)` — symbolic in the `p_free*`                                                                                        |
| `(ouq_sys, ::StengerCanonicalMoments, ::Oracle)`                               | *not defined*                                                                                                                                                                                                                                              | Oracle path bypasses this and applies the same `DiscreteMeasureTransform1` functors numerically inside the objective closure (see [`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)) |

`n_supports` per group is always `length(constraints_map[k]) + 1`. With 2
moment constraints per variable in the flood example, that's **3 support
points per group**.

### Example — Winkler symbolic, `:_Q` (3 supports)

```julia
discrete_measure_map(ouq_sys, ouq_sys.reduction_data, Symbolic())  # ::WinklerExtremalMeasures

# :_Q ⇒ DiscreteMeasure with
#   supports = [x_Q_1, x_Q_2, x_Q_3]      bounds (160.0, 3580.0)   ← fresh decision vars
#   weights  = [w_Q_1, w_Q_2, w_Q_3]      bounds (0.0,   1.0)      ← fresh decision vars
```

These `x_*` / `w_*` are themselves the decision variables of the optimisation.
The moment equations `𝔼(Q) ~ 1320.42` and `𝔼(Q^2) ~ 2.1632e6` are added
explicitly to the model, along with one `sum(weights) == 1` constraint per
group.

### Example — Stenger symbolic, `:_Q` (3 supports)

```julia
discrete_measure_map(ouq_sys, ouq_sys.reduction_data, Symbolic())  # ::StengerCanonicalMoments

# :_Q ⇒ DiscreteMeasure with
#   supports = [f₁(p_free_Q_1, p_free_Q_2, p_free_Q_3),    # closed-form expressions
#               f₂(p_free_Q_1, p_free_Q_2, p_free_Q_3),    # built by DiscreteMeasureTransform1
#               f₃(p_free_Q_1, p_free_Q_2, p_free_Q_3)]    # using raw_moments_map[:_Q]
#   weights  = [g₁(p_free_Q_1, p_free_Q_2, p_free_Q_3),
#               g₂(p_free_Q_1, p_free_Q_2, p_free_Q_3),
#               g₃(p_free_Q_1, p_free_Q_2, p_free_Q_3)]
```

The `p_free*` (each bounded `(1e-5, 1)`) are the only decision variables. The
exact form of the `fᵢ`, `gᵢ` depends on the `(support_alg, weight_alg)` pair
on the reduction:

- `EigvalSupportAlg() / EigvecWeightAlg()` (default) — supports/weights come
  from a Jacobi-matrix eigen-decomposition; expressions are larger and contain
  `eigvals` / `eigvecs` calls inside.
- `PolyRootsSupportAlg() / PolyWeightAlg()` (the `..._analytic` variant in the
  flood tests) — closed-form root-finding / partial-fraction expressions.

In both Stenger variants the moment equations are satisfied **by
construction** thanks to the canonical-moment parametrisation, so no explicit
moment constraints are added to the optimiser; the `(1e-5, 1)` box on the
`p_free*` is the only feasibility region.

### How callers use the result

After receiving `_discrete_measure_map`, callers feed it to `process_expression`,
which combines the per-group measures into a `ProductDiscreteMeasure` when the
objective touches multiple groups (or returns the lone `DiscreteMeasure` for the
1-group case). A SymbolicUtils `@rule` then rewrites every `𝔼(f)` (and, in the
Winkler path, every `ℙ(cond)`) against that joint measure — see the
`expectation_rule = @rule 𝔼(~f) => …` blocks in
[`canonical_moments.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/canonical_moments.jl)
and
[`winkler_extremal_measures.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/src/reduction_transformations/winkler_extremal_measures.jl).
