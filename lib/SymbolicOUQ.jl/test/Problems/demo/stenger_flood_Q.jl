using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [𝔼(Q) ~ 1320.42]

admissible_set = AdmissibleSet(rand_vars, constraints)

Kₛ = 30.0
Zₘ = 54.5
Zᵥ = 50.0

# Design parameter: 
h = 2.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective_expectation = 𝔼(H)
objective_probability = ℙ(H ≳ h)

ouq_sys_expectation_winkler = OUQSystem(;
    objective = objective_expectation,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
)
ouq_sys_probability_winkler = OUQSystem(;
    objective = objective_probability,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
)

ENV["JULIA_DEBUG"] = "SymbolicOUQ"
ouq_prob = OUQProblem(ouq_sys_expectation_winkler, JuMPModel(), Symbolic())
print(ouq_prob.optim_model)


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

#= JuMP model looks like: 
Min w_Q_1*on1 + w_Q_2*on2
Subject to
 in_con_Q1_on - (2.0 + (-0.034768162717021094 * (x_Q_1 ^ 0.6))) = 0
 in_con_Q1_off - (-2.0000000001 + (0.034768162717021094 * (x_Q_1 ^ 0.6))) = 0
 in_con_Q2_on - (2.0 + (-0.034768162717021094 * (x_Q_2 ^ 0.6))) = 0
 in_con_Q2_off - (-2.0000000001 + (0.034768162717021094 * (x_Q_2 ^ 0.6))) = 0
 w_Q_1 + w_Q_2 = 1
 w_Q_1*x_Q_1 + w_Q_2*x_Q_2 = 1320.42
 on1 --> {in_con_Q1_on ≤ 0}
 on2 --> {in_con_Q2_on ≤ 0}
 !on1 --> {in_con_Q1_off ≤ 0}
 !on2 --> {in_con_Q2_off ≤ 0}
 w_Q_1 ≥ 0
 w_Q_2 ≥ 0
 x_Q_1 ≥ 160
 x_Q_2 ≥ 160
 w_Q_1 ≤ 1
 w_Q_2 ≤ 1
 x_Q_1 ≤ 3580
 x_Q_2 ≤ 3580
 on1 binary
 on2 binary
=#
