using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [
    𝔼(Q) ~ 1320.42
]

admissible_set = AdmissibleSet(rand_vars, constraints)

Kₛ = 30.0
Zₘ = 54.5
Zᵥ = 50.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = 𝔼(H)

ENV["JULIA_DEBUG"] = "SymbolicOUQ"

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = StengerCanonicalMoments())

# Also just OptimizationModel() works 
ouq_prob = OUQProblem(ouq_sys, OptimizationModel(oracle_form = false))

using OptimizationBBO
sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited())

@test isapprox(sol.objective, 2.08, atol=1e-2)
