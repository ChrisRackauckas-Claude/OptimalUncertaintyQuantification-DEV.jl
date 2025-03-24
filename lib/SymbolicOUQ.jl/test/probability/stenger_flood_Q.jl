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

# Design parameter: 
h = 2.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = ℙ(H ≳ h)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = WinklerExtremalMeasures())

ENV["JULIA_DEBUG"] = "SymbolicOUQ"
ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
#print(ouq_prob.optim_model)


using Gurobi, JuMP

solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)#, "OutputFlag" => 0)
set_optimizer(ouq_prob.optim_model, solver)
optimize!(ouq_prob.optim_model)

@test isapprox(objective_value(ouq_prob.optim_model), 0.17, atol = 0.01)

solution_summary(ouq_prob.optim_model)

value(ouq_prob.optim_model[:w_Q_1])
value(ouq_prob.optim_model[:w_Q_2])
value(ouq_prob.optim_model[:x_Q_1])
value(ouq_prob.optim_model[:x_Q_2])
 



