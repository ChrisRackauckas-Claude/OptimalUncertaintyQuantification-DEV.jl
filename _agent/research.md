# Research: ModelingToolkit `EvalAt` Functionality

## What is `EvalAt`?

`EvalAt` is a symbolic operator in ModelingToolkit.jl (listed alongside `Differential`, `Pre`, `Initial`, `Shift`, `ShiftIndex`) used in **dynamic optimization problems**. It evaluates system states/expressions at specific time points.

## Syntax

```julia
EvalAt(time_point)(expression)
```

- `EvalAt(ti)(x)` -- evaluates state variable `x` at time `ti`, returning `x(ti)`
- Works with parameters (returns them unchanged)
- Works with derivatives: `EvalAt(ti)(D(x))` evaluates `D(x)` at time `ti`

## Primary Use Case: Parameter Estimation

The main documented use is constructing least-squares cost functions by comparing model predictions at specific times against observed data:

```julia
# Define costs comparing model output at specific times to data
costs_pe = [abs2(EvalAt(ti)(x_pe) - data_pe[i])
            for (i, ti) in enumerate(ts_pe)]

@mtkcompile sys_pe = System(eqs_pe, t; costs = costs_pe)
```

## Use in Constraints

Can also be used in optimization constraints to pin a variable to a value at a specific time:

```julia
EvalAt(0.5)(x) ~ 2.0   # x must equal 2.0 at t=0.5
```

## Backend-Specific Behavior

Different dynamic optimization backends handle `EvalAt` differently when evaluation times don't align with collocation points:

| Backend      | Behavior |
|-------------|----------|
| **JuMP**     | Throws an error asking to adjust `dt` if evaluation times don't match collocation points exactly |
| **CasADi**   | Uses linear interpolation between collocation points for cost evaluations at intermediate times |
| **InfiniteOpt** | Automatically adds support points for the evaluation times, handling mismatched grids gracefully |

## Where It Lives

- Exported from `ModelingToolkit.jl`
- Listed as a custom operator in the [Symbolic variables API docs](https://docs.sciml.ai/ModelingToolkit/dev/API/variables/)
- Tutorial: [Solving Dynamic Optimization Problems](https://docs.sciml.ai/ModelingToolkit/dev/tutorials/dynamic_optimization/)
- Note: The formal docstring is currently missing from the API docs build

## Status in This Project

Currently, OUQBase.jl uses `Symbolics.evaluate()` and `substitute()` for evaluating symbolic expressions at numeric values. `EvalAt` is a higher-level operator designed for dynamic optimization contexts (ODE-constrained optimization) rather than general symbolic substitution.
