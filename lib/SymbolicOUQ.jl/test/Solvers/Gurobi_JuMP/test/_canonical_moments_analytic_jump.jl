using SymbolicOUQ
using Gurobi
using Test
using JuMP
using ModelingToolkit
import ModelingToolkit: get_variables
# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "Flood Q only"
ouq_sys = expectation_canonical_moments_problems_analytic[name]

#ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic()) TODO: 
oracle_or_symbolic = Symbolic()

optim_model = JuMP.Model()
_discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
function extract_decision_vars(_discrete_measure_map)
    _vals = values(_discrete_measure_map)
    _weights = weights.(_vals)
    _supports = support.(_vals)

    _weights_vars = reduce(vcat, get_variables.(reduce(vcat, _weights; init = Num[])))
    _supports_vars = reduce(vcat, get_variables.(reduce(vcat, _supports; init = Num[])))
    unique(vcat(_weights_vars, _supports_vars))
end

@variable(optim_model, x1)
@constraint(optim_model, abs(x1) <= 1)
@objective(optim_model, Min, x1)

solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0, "OutputFlag" => 0)
set_optimizer(optim_model, solver)
optimize!(optim_model)

using Ipopt
solver = optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
set_optimizer(optim_model, solver)
optimize!(optim_model)
solution_summary(optim_model)

weight_vars_to_jump_dict = add_optim_vars!(optim_model, weight_vars)
support_vars_to_jump_dict = add_optim_vars!(optim_model, support_vars)

optim_to_jump_dict = merge(weight_vars_to_jump_dict, support_vars_to_jump_dict)

_constraints_map = constraints_map(ouq_sys)
for group_name in keys(_constraints_map)
    @debug "Adding constraints for $group_name"
    for constraint in _constraints_map[group_name]
        convert_to_JuMP_constraint!(optim_model, constraint, _discrete_measure_map[group_name], ouq_sys.admissible_set.random_variable_map[group_name], optim_to_jump_dict)
    end
end
for group_name in keys(_discrete_measure_map)
    @debug "Adding weight constraints for $group_name"
    add_weight_constraints!(optim_model, _discrete_measure_map[group_name], optim_to_jump_dict)
end

convert_objective!(optim_model, ouq_sys, ouq_sys.objective, oracle_or_symbolic, optim_to_jump_dict)





function construct_optimization_problem(ouq_sys::OUQSystem{ExpectationObjective, StengerCanonicalMoments}, ::JuMPModel, oracle_or_symbolic::Symbolic; kwargs...)
    objective = ouq_sys.objective
    p_frees_vec = reduce(vcat, values(p_free_map(ouq_sys)))
    # Somewhat repetitive code: 
    @debug "Objective: $objective._obj"

    _discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
    
    group_names, constituent_random_variables, induced_discrete_measure = process_expression(objective._obj, ouq_sys, _discrete_measure_map, oracle_or_symbolic; ensure_singleton = false)
    group_name = Symbol(group_names...)
    @debug "Group names: $group_names"
    @debug "Constituent random variables: $constituent_random_variables"

    expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)
    reduced_objective = simplify(objective._obj; rewriter = expectation_rule)
    @debug "Symbolics reduced objective: $reduced_objective"
    @named opt_sys = OptimizationSystem(reduced_objective, p_frees_vec, []; kwargs...)
    sys = structural_simplify(opt_sys)
    u0_map = map(v -> 0.5*(ModelingToolkit.getbounds(v)[1] .+ ModelingToolkit.getbounds(v)[2]), unknowns(sys))

    opt_prob = OptimizationProblem(sys, u0_map, []; kwargs...)
end