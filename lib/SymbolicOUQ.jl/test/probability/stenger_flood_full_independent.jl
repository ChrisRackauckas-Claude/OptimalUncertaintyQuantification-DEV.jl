using Symbolics, ModelingToolkit
using SymbolicOUQ

# Case1: Q is independent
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
    𝔼(Zᵥ^2) ~ 7501.0/3.0
    𝔼(Zₘ^2) ~ 8911.0/3.0
    𝔼(Q^3) ~ 2.1632e6*30.0
    𝔼(Kₛ^3) ~ 949.137*30.0
    𝔼(Zᵥ^3) ~ 7501.0/3.0*30.0
    𝔼(Zₘ^3) ~ 8911.0/3.0*30.0
]

admissible_set = AdmissibleSet(rand_vars, constraints)

# Design parameter: 
h = 2.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = ℙ(H ≳ h)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = WinklerExtremalMeasures())

ENV["JULIA_DEBUG"] = "SymbolicOUQ"
ouq_prob = OUQProblem(ouq_sys)
print(ouq_prob.optim_model)
 

# %% 
(; optim_model, ouq_sys, optim_to_jump_dict) = _deb_1
exportall(SymbolicOUQ)
using DiscreteMeasures

# %% 
condition = only(arguments(ouq_sys.objective))
group_names = get_group_names(condition, ouq_sys; ensure_singleton = false)

random_variable_group = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
group_name = Symbol(group_names...)
support_to_jump_binary_dict = typeof(optim_to_jump_dict)()



#discrete_measure = ProductDiscreteMeasure([discrete_measure_map(ouq_sys)[:_Q]])
# This needs to be different for length == 1 vs not
discrete_measure = ProductDiscreteMeasure([discrete_measure_map(ouq_sys)[group_name] for group_name in group_names])
for i in 1:order(discrete_measure)
end

i = 1





jump_on_var = @variable(optim_model, binary = true)
var_name = Symbol(:x, group_name, i, :_on)
set_name(jump_on_var, String(var_name)) # Binary indicator variable: 1 if support point i satisified probability condition
optim_model[var_name] = jump_on_var

support_to_jump_binary_dict[support(discrete_measure)[i]] = jump_on_var

function add_indicator_constraint_for_support!(jump_on_var; off_constraint = false)
    cons_var_name = off_constraint ? :_off : :_on

    # Having a random_variable_group as Vector{Num} works perfectly
    symbolic_constraint = substitute(condition, Dict(random_variable_group .=> support(discrete_measure)[i]))
    jump_constraint_lhs = only(map(identity, substitute(convert_inequality_to_jump_leq_lhs(symbolic_constraint, complement = off_constraint), optim_to_jump_dict)))
    
    # Issue is that the indicator constraint has to be linear! 
    jump_constraint_lhs_var = @variable(optim_model)
    jump_constraint_lhs_var_name = Symbol(:in_con, group_name, i, cons_var_name)
    set_name(jump_constraint_lhs_var, String(jump_constraint_lhs_var_name))
    optim_model[jump_constraint_lhs_var_name] = jump_constraint_lhs_var

    @constraint(optim_model, jump_constraint_lhs_var == jump_constraint_lhs)

    @debug "Jump $(cons_var_name) constraint for $var_name : $jump_constraint_lhs <= 0.0"
    if off_constraint
        @constraint(optim_model, !jump_on_var --> {jump_constraint_lhs_var <= 0.0})
    else
        @constraint(optim_model, jump_on_var --> {jump_constraint_lhs_var <= 0.0})
    end
end




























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
 



