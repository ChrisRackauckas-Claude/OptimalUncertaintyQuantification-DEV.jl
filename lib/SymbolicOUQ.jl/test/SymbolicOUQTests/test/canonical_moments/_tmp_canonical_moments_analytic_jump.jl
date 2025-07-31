using SymbolicOUQ
using Gurobi
using Test
using JuMP
using ModelingToolkit
import ModelingToolkit: get_variables

exportall(SymbolicOUQ)

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl"))

name = "Flood Q only"
ouq_sys = expectation_canonical_moments_problems_analytic[name]
#ouq_sys = expectation_canonical_moments_problems[name]
#ouq_sys = probability_canonical_moments_problems_analytic[name]

ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Symbolic())

#ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic()) TODO: 
oracle_or_symbolic = Symbolic()


optim_model = JuMP.Model()
_discrete_measure_map =
    discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
_symbolic_decision_vars = extract_decision_vars(_discrete_measure_map)
optim_to_jump_dict = add_optim_vars!(optim_model, _symbolic_decision_vars)

ENV["JULIA_DEBUG"] = SymbolicOUQ
ENV["JULIA_DEBUG"] = "all"

convert_objective!(
    optim_model,
    ouq_sys,
    ouq_sys.objective,
    oracle_or_symbolic,
    optim_to_jump_dict,
)
print(optim_model)

#= solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)#, "OutputFlag" => 0)
set_optimizer(optim_model, solver)
optimize!(optim_model)
solution_summary(optim_model) =#


group_names, constituent_random_variables, induced_discrete_measure = process_expression(
    ouq_sys.objective._obj,
    ouq_sys,
    _discrete_measure_map,
    oracle_or_symbolic;
    ensure_singleton = false,
)
x_cm = induced_discrete_measure.x
w_cm = induced_discrete_measure.w

# Winkler for comparison: 
ouq_sys = expectation_winkler_problems[name]
_discrete_measure_map =
    discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
group_names, constituent_random_variables, induced_discrete_measure = process_expression(
    ouq_sys.objective._obj,
    ouq_sys,
    _discrete_measure_map,
    oracle_or_symbolic;
    ensure_singleton = false,
)
x_winkler = induced_discrete_measure.x
w_winkler = induced_discrete_measure.w

using DiscreteMeasures
expectation_rule = @rule 𝔼(~f) => expectation(
    (single_support) ->
        substitute(~f, Dict(constituent_random_variables .=> single_support)),
    induced_discrete_measure,
)
reduced_objective = simplify(ouq_sys.objective._obj; rewriter = expectation_rule)

winkler_to_CM_dict = Dict(vcat(x_winkler, w_winkler) .=> vcat(x_cm, w_cm))
cm_obj = substitute(reduced_objective ~ 0.0, winkler_to_CM_dict)

# Test for particular p_free values:
p_free_test_dict = Dict(_symbolic_decision_vars .=> [0.0, 0.3393])
cm_obj_test = substitute(cm_obj, p_free_test_dict)

cm_obj_test_full = substitute(Main._deb_1, p_free_test_dict)
function objective_f(p_free_vec)
    p_free_dict = Dict(_symbolic_decision_vars .=> p_free_vec)
    substitute(cm_obj_test, p_free_dict)
end

using IntervalArithmetic
x_cm_interval = Interval(x_cm)


ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
print(ouq_prob.optim_model)







objective = ouq_sys.objective
condition = only(arguments(objective._obj))
@debug "Probability condition: $condition"

_discrete_measure_map =
    discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)

group_names, constituent_random_variables, induced_discrete_measure = process_expression(
    condition,
    ouq_sys,
    _discrete_measure_map,
    oracle_or_symbolic;
    ensure_singleton = false,
)
@debug "Group names: $group_names"
@debug "Constituent variable group: $constituent_random_variables"

group_name = Symbol(group_names...)
support_to_symbolic_on_var_dict = OrderedDict()








solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100)#, "Presolve" => 0)#, "OutputFlag" => 0)
set_optimizer(optim_model, solver)
optimize!(optim_model)
solution_summary(optim_model)
value(optim_model[:p_free_Q_1])
value(optim_model[:p_free_Q_2])






using Ipopt
solver = optimizer_with_attributes(Ipopt.Optimizer)#, "print_level" => 0)
set_optimizer(optim_model, solver)
optimize!(optim_model)
solution_summary(optim_model)




function construct_optimization_problem(
    ouq_sys::OUQSystem{ExpectationObjective,StengerCanonicalMoments},
    parammap,
    ::JuMPModel,
    oracle_or_symbolic::Symbolic;
    kwargs...,
)
    objective = ouq_sys.objective
    p_frees_vec = reduce(vcat, values(p_free_map(ouq_sys)))
    # Somewhat repetitive code: 
    @debug "Objective: $objective._obj"

    _discrete_measure_map =
        discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)

    group_names, constituent_random_variables, induced_discrete_measure =
        process_expression(
            objective._obj,
            ouq_sys,
            _discrete_measure_map,
            oracle_or_symbolic;
            ensure_singleton = false,
        )
    group_name = Symbol(group_names...)
    @debug "Group names: $group_names"
    @debug "Constituent random variables: $constituent_random_variables"

    expectation_rule = @rule 𝔼(~f) => expectation(
        (single_support) ->
            substitute(~f, Dict(constituent_random_variables .=> single_support)),
        induced_discrete_measure,
    )
    reduced_objective = simplify(objective._obj; rewriter = expectation_rule)
    @debug "Symbolics reduced objective: $reduced_objective"
    @named opt_sys = OptimizationSystem(reduced_objective, p_frees_vec, []; kwargs...)
    sys = structural_simplify(opt_sys)
    u0_map = map(
        v -> 0.5*(ModelingToolkit.getbounds(v)[1] .+ ModelingToolkit.getbounds(v)[2]),
        unknowns(sys),
    )

    opt_prob = OptimizationProblem(sys, u0_map, []; kwargs...)
end
