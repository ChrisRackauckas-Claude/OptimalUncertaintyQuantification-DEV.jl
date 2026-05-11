# OUQBase.jl — Internal Data Structures

The four `OrderedDict`s an `OUQSystem` exposes for downstream code. Every map
is **keyed by the same group symbol** (`Symbol(:_, var_name)` for an
independent variable, `Symbol(:_, var1, var2, …)` for a dependent group), so
they line up by key. Examples below assume the four-variable flood problem
in [test/FloodProblem/full_independent.jl](test/FloodProblem/full_independent.jl)
with two moment equations per variable (`𝔼(Q)`, `𝔼(Q^2)`, …).

| Accessor              | Type                                                          | What it holds                                                                                          | Example for `:_Q` (flood)                                                                       |
| --------------------- | ------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------- |
| `random_variable_map` | `OrderedDict{Symbol, Union{Num, Vector{Num}}}`                | group ⇒ its `Num` (independent group) or `Vector{Num}` (dependent group of correlated vars)            | `:_Q => Q`  *(a `Num`; a dependent example would be `:_QKₛ => [Q, Kₛ]`)*                        |
| `constraints_map`     | `OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}`    | group ⇒ moment / probability constraints that mention only variables of that group                    | `:_Q => [𝔼(Q) ~ 1320.42, 𝔼(Q^2) ~ 2.1632e6]`                                                  |
| `raw_moments_map`     | `OrderedDict{Symbol, CanonicalMoments.RawMomentSequence}`     | group ⇒ numeric raw-moment vector + support bounds. **Stenger only**; `nothing` for Winkler            | `:_Q => RawMomentSequence([1320.42, 2.1632e6], 160.0, 3580.0)`                                  |
| `p_free_map`          | `OrderedDict{Symbol, Vector{Num}}`                            | group ⇒ free decision variables of the canonical-moment optimisation, each bounded `(1e-5, 1.0)`. **Stenger only**; `nothing` for Winkler. Length = `length(constraints) + 1` | `:_Q => [p_free_Q_1, p_free_Q_2, p_free_Q_3]`                                                   |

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

## Notes on the keys

- The leading underscore (`:_Q`) is intentional and produced by the
  [`@random_variables`](src/interface.jl#L3) macro to avoid collision with the
  variable's own `nameof`.
- For a dependent group declared as `Independent([Q, Kₛ], bounds=…)` the key is
  `Symbol(:_, :Q, :Kₛ) == :_QKₛ` and the value is `Vector{Num}` instead of
  `Num`; in that case canonical moments is **not** applicable —
  `create_raw_moments_map` errors with *"Group is not independent, cannot use
  canonical moments"*.
- A single random variable can belong to **only one** group; `get_group_name`
  ([interface.jl:178](src/interface.jl#L178)) enforces this.

## A fifth, derived map: `discrete_measure_map`

Not stored on `OUQSystem` but computed on demand inside
`construct_optimization_problem`; same key set as the four above.

| Type                                                | What it holds                                                                                                  | Example for `:_Q` (Stenger, 2 moment constraints ⇒ 3 supports)                                                    |
| --------------------------------------------------- | -------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------- |
| `OrderedDict{Symbol, DiscreteMeasures.DiscreteMeasure}` | group ⇒ a discrete measure whose weights and supports are **symbolic expressions** in the decision variables | `:_Q => DiscreteMeasure(x = f(p_free_Q_1, p_free_Q_2, p_free_Q_3), w = g(p_free_Q_1, p_free_Q_2, p_free_Q_3))` |

Under **Winkler** the weights/supports are *fresh symbolic variables*
(`x_Q_1, w_Q_1, …`) and the moment constraints are added explicitly to the
optimiser. Under **Stenger** they are *closed-form symbolic functions of
`p_free*`* via `CanonicalMoments.DiscreteMeasureTransform1`, so the moment
constraints are satisfied by construction and the free `(1e-5, 1)` box is the
only feasibility region the optimiser has to respect.
