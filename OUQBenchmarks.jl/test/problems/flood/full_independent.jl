using Symbolics, ModelingToolkit
using OUQBase
using Test
using OptimizationBBO

# Case2: Q, Kₛ, Zᵥ, and Zₘ are all independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
    Independent(Kₛ, bounds = (12.55, 47.45))
    Independent(Zᵥ, bounds = (49.0, 51.0))
    Independent(Zₘ, bounds = (54.0, 55.0))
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

H = (Q / (300 * Kₛ * sqrt((Zₘ - Zᵥ) / 5000)))^(3 / 5)

objective_expectation = 𝔼(H)

# Design parameter: 
pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

methods = ouq_method_matrix(;
    objectives = [:expectation, :probability],
    algorithms = [:winkler, :canonical, :canonical_analytic],
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    ok = ouq_cases(;
        objectives = [:expectation, :probability],
        algorithms = [:canonical, :canonical_analytic],
        backends = [:optimization_oracle, :optimization_symbolic],
    ),
)

objectives = (;
    expectation = objective_expectation,
    probability = objective_probability,
)

algorithms = (;
    winkler = WinklerExtremalMeasures(),
    canonical = StengerCanonicalMoments(),
    canonical_analytic = StengerCanonicalMoments(;
        support_alg = PolyRootsSupportAlg(),
        weight_alg = PolyWeightAlg(),
    ),
)

parammaps = (; default = nothing, h3 = Dict(h => 3.0))
expectations = (; expectation_solution_digits2 = 2.51)
tags = [:flood, :independent]
notes = String[]

@register_ouq_benchmark :flood_full_independent :flood
