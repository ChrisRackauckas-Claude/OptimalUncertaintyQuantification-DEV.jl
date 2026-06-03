# Getting Started

This page walks through posing a minimal OUQ problem end-to-end.

## 1. Declare the random variables

`@random_variables` returns an `OrderedDict` mapping a *group symbol* to a
`Num` (independent variable) or `Vector{Num}` (dependent group). Bounds are
mandatory.

```julia
using OUQBase

rv_map = @random_variables begin
    Independent(x, bounds = (0.0, 1.0))
    Independent(y, bounds = (-2.0, 2.0))
end
```

## 2. Build the admissible set

`AdmissibleSet` couples the random-variable map with information constraints
(equations or inequalities expressed symbolically).

```julia
using Symbolics
@variables x y
admissible = AdmissibleSet(rv_map, [Symbolics.Inequality(x + y, 1.0, <=)])
```

## 3. Pick a reduction algorithm and assemble the system

```julia
alg = WinklerExtremalMeasures()
sys = OUQSystem(admissible, alg)
```

## 4. Compile to an `OUQProblem` and solve

```julia
prob = OUQProblem(sys, objective; backend = JuMPModel)
solve(prob)
```

For a fully worked example see
[`OUQBase.jl/test/FloodProblem/full_independent.jl`](https://github.com/juliahub/OptimalUncertaintyQuantification.jl/blob/main/OUQBase.jl/test/FloodProblem/full_independent.jl).
