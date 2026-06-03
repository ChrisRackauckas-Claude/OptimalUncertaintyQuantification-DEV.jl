```@meta
CurrentModule = OUQBase
```

# OptimalUncertaintyQuantification.jl

Tools for posing and solving **Optimal Uncertainty Quantification (OUQ)** problems
in Julia. The repository is a workspace of three packages:

| Package              | Role                                                                                |
| -------------------- | ----------------------------------------------------------------------------------- |
| **OUQBase**          | Symbolic interface for OUQ problems: `@random_variables`, `AdmissibleSet`, `OUQSystem`, `OUQProblem`, and the reduction algorithms `WinklerExtremalMeasures` / `StengerCanonicalMoments`. |
| **CanonicalMoments** | Canonical-moment representations of measures and the support/weight algorithms used by `StengerCanonicalMoments`. |
| **DiscreteMeasures** | Discrete-measure primitives consumed by the reduction transformations.              |

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/juliahub/OptimalUncertaintyQuantification.jl")
```

## Where to go next

- **Tutorials** — start with [Getting Started](tutorials/getting_started.md).
- **API** — generated reference for each package (`@autodocs`).
- **Developer Docs** — architecture overview for contributors.
