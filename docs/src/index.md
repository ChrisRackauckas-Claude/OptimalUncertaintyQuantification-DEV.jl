```@meta
CurrentModule = OUQBase
```

# OptimalUncertaintyQuantification.jl

Tools for posing and solving **Optimal Uncertainty Quantification (OUQ)** problems
in Julia.

Given only *partial* knowledge of the probability distribution of some uncertain
inputs — typically a few moment constraints together with hard bounds — OUQ
computes the tightest possible bounds on a quantity of interest by optimising over
*every* distribution consistent with that knowledge:

```math
\underline{Q} \;=\; \inf_{\mu \in \mathcal{A}} \mathbb{E}_\mu[q]
\qquad
\overline{Q} \;=\; \sup_{\mu \in \mathcal{A}} \mathbb{E}_\mu[q]
```

where ``\mathcal{A}`` is the *admissible set* of distributions compatible with the
available information. The key result (Owhadi et al., 2013) is that these
infinite-dimensional programs reduce to finite-dimensional ones over *discrete*
measures with a bounded number of support points — the **reduction** this package
implements.

## The workspace

The repository is a Julia workspace of four packages:

| Package              | Role                                                                                                                                                      |
| -------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **OUQBase**          | The user-facing symbolic interface: [`@random_variables`](@ref), [`OUQSystem`](@ref), [`OUQProblem`](@ref), the objective operators [`𝔼`](@ref) / [`ℙ`](@ref), and the reduction algorithms [`WinklerExtremalMeasures`](@ref) / [`StengerCanonicalMoments`](@ref). |
| **OUQDiffEq**        | Dynamic OUQ: objectives that depend on the solution of an ODE at chosen times ([`OUQIVPModel`](@ref OUQDiffEq.OUQIVPModel) and the `EvalAt` operator), with pointwise and reachability flow maps. |
| **CanonicalMoments** | Canonical-moment representations of measures and the support/weight algorithms behind `StengerCanonicalMoments`.                                          |
| **DiscreteMeasures** | Discrete-measure primitives (`DiscreteMeasure`, `ProductDiscreteMeasure`, `expectation`) consumed by the reductions.                                       |

`OUQBase` re-exports the public support/weight algorithm selectors of
`CanonicalMoments` (`PolyRootsSupportAlg`, `PolyWeightAlg`, `EigvalSupportAlg`,
`EigvecWeightAlg`), so end users normally only need to depend on `OUQBase` (and
`OUQDiffEq` for dynamic problems).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/SciML/OptimalUncertaintyQuantification-DEV.jl")
```

## Where to go next

- **[Getting Started](@ref)** — the smallest end-to-end static OUQ problem.
- **[Static OUQ: Flood](@ref)** — the flood-model benchmark across all three
  optimisation backends (Oracle, Symbolic, JuMP).
- **[Dynamic OUQ: Slotine](@ref)** — an ODE objective with uncertain initial
  conditions; pointwise vs. reachability flow maps.
- **API** — the generated reference for each package.
- **Developer Docs** — the [Architecture Overview](@ref) of how a symbolic
  problem becomes a numeric optimisation problem, the
  [Internal Data Structures](@ref), and the [Dynamic OUQ Internals](@ref).
- **[SciML Style Guide](https://github.com/SciML/SciMLStyle)** — shared coding and documentation conventions.

## References

The algorithm and its "moment class" / canonical-moment forms:

1. Owhadi, H., Scovel, C., Sullivan, T. J., McKerns, M., and Ortiz, M.,
   "Optimal Uncertainty Quantification," *SIAM Review*, 55(2), 2013, 271–345.
   [doi:10.1137/10080782X](https://doi.org/10.1137/10080782X)
2. Stenger, J., Gamboa, F., Keller, M., and Iooss, B., "Optimal Uncertainty
   Quantification of a Risk Measurement from a Thermal-Hydraulic Code Using
   Canonical Moments," *Int. J. Uncertainty Quantification*, 10(1), 2020.
   [doi](https://doi.org/10.1615/Int.J.UncertaintyQuantification.2020030800)

!!! note "Distribution statement"
    DISTRIBUTION STATEMENT A. Approved for public release: distribution
    unlimited. Case Number: AFRL-2024-5455. Cleared 10/2/2024.
