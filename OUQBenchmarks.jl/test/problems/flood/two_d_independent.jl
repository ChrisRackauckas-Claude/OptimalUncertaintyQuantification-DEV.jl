using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using Test
using OptimizationBBO

# Case3: Q and Kₛ are independent, while Zᵥ and Zₘ form one dependent group
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
    Independent(Kₛ, bounds = (12.55, 47.45))
    Independent(
        [Zᵥ, Zₘ],
        bounds = [
            (49.0, 51.0), # Zᵥ
            (54.0, 55.0), # Zₘ
        ],
    )
end

constraints = [
    𝔼(Q) ~ 1320.42
    𝔼(Kₛ) ~ 30.0
    𝔼(Zᵥ) ~ 50.0
    𝔼(Zₘ) ~ 54.5
    𝔼(Q^2) ~ 2.1632e6
    𝔼(Kₛ^2) ~ 949.137
    𝔼(Zᵥ^2) ~ 7501.0 / 3.0
    𝔼(Zₘ^2) ~ 8911.0 / 3.0
    #=     
        𝔼(Q^3) ~ 4.18e9
        𝔼(Kₛ^3) ~ 31422.3
        𝔼(Zᵥ^3) ~ 125050.0
        𝔼(Zₘ^3) ~ 647569.0/4.0 =#
]

H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

objective_expectation = 𝔼(H)

# Design parameter: 
pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

runs = ouq_method_matrix(;
    objectives = [:expectation, :probability],
    reduction_algs = [:winkler, :canonical],
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    unsupported = ouq_cases(;
        objectives = [:expectation, :probability],
        reduction_algs = [:canonical],
        backends = [:optimization_oracle, :optimization_symbolic, :jump],
    ),
)

objectives = (;
    expectation = objective_expectation,
    probability = objective_probability,
)

reduction_algs = (;
    winkler = WinklerExtremalMeasures(),
    # NOTE: Cannot use canonical moments because Zᵥ and Zₘ form a dependent group.
    canonical = StengerCanonicalMoments(),
)

parammaps = (; default = nothing)
expectations = (;)
tags = [:flood, :dependent_group]
notes = ["Cannot use canonical moments because Zᵥ and Zₘ form a dependent group."]

OUQBenchmarkBuilder(
    :flood_2d_independent,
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
