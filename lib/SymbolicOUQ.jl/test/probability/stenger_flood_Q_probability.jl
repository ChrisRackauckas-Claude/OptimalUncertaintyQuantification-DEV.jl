using Symbolics, ModelingToolkit
using SymbolicOUQ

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
h = 3.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = ℙ(H ≳ h)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg=WinklerExtremalMeasures())

ENV["JULIA_DEBUG"] = "SymbolicOUQ"
#ouq_prob = OUQProblem(ouq_sys, WinklerExtremalMeasures())


# %% 
exportall(SymbolicOUQ)
condition = only(arguments(objective))
var_to_group_map = map_expression_to_group(condition, ouq_sys)
random_variable_group = ouq_sys.admissible_set.random_variable_map[only(values(var_to_group_map))]
discrete_measure = discrete_measure_map[only(values(var_to_group_map))]  


reduction_data = ReductionData(ouq_sys, WinklerExtremalMeasures())
(; constraints_map, discrete_measure_map) = reduction_data

using JuMP

m = Model()
objective_random_variables = get_variables(condition)
objective_var_groups =  map_vars_to_group.(objective_random_variables, Ref(ouq_sys.admissible_set.random_variable_map))















#=

print(ouq_prob.optim_model)

using Gurobi, JuMP

solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)#, "OutputFlag" => 0)
set_optimizer(ouq_prob.optim_model, solver)
optimize!(ouq_prob.optim_model)

objective_value(ouq_prob.optim_model)
solution_summary(ouq_prob.optim_model)
value(ouq_prob.optim_model[:w_Q1])
value(ouq_prob.optim_model[:w_Q2])
value(ouq_prob.optim_model[:x_Q1])
value(ouq_prob.optim_model[:x_Q2])
 =#



