using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using Test
using OptimizationBBO

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [𝔼(Q) ~ 1320.42]

Kₛ = 30.0
Zₘ = 54.5
Zᵥ = 50.0

H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

objective_expectation = 𝔼(H)

# Design parameter: 
pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

runs = ouq_method_matrix(;
    objectives = [:expectation, :probability],
    reduction_algs = [:winkler, :canonical, :canonical_analytic],
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    ok = ouq_cases(;
        objectives = [:expectation, :probability],
        reduction_algs = [:canonical, :canonical_analytic],
        backends = [:optimization_oracle, :optimization_symbolic],
    ),
)

objectives = (;
    expectation = objective_expectation,
    probability = objective_probability,
)

reduction_algs = (;
    winkler = WinklerExtremalMeasures(),
    canonical = StengerCanonicalMoments(),
    canonical_analytic = StengerCanonicalMoments(;
        support_alg = PolyRootsSupportAlg(),
        weight_alg = PolyWeightAlg(),
    ),
)

parammaps = (; default = nothing)
expectations = (;
    expectation_solution_digits2 = 2.08,
    probability_solution_digits2 = 0.17,
)
tags = [:fast, :flood, :independent]
notes = String[]

OUQBenchmarkBuilder(
    :flood_q_only,
    :flood;
    random_variable_map = rand_vars,
    constraints = constraints,
    objectives = objectives,
    reduction_algs = reduction_algs,
    runs = runs,
    parameters = pars,
    parammaps = parammaps,
    expectations = expectations,
    tags = tags,
    notes = notes,
)
