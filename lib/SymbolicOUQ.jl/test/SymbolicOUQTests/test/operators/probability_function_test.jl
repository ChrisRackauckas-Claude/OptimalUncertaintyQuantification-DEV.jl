using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test
using DomainSets
import Symbolics: unwrap

exportall(SymbolicOUQ)

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "Flood 2D"
ouq_sys = probability_winkler_problems[name]

obj_vars = get_variables(condition)

objective = ouq_sys.objective
# First do symbolic form with probabilistic objective functions: 
condition = only(arguments(ouq_sys.objective._obj))
@debug "Objective: $objective.objective"

oracle_or_symbolic = Symbolic()
_discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
group_names, constituent_random_variables, induced_discrete_measure = process_expression(condition, ouq_sys, _discrete_measure_map, oracle_or_symbolic; ensure_singleton = false)

# Specify different rewriter rule based on method: 
expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)
reduced_objective = simplify(objective._obj; rewriter = expectation_rule)




@debug "Group names: $group_names"
@debug "Constituent variable group: $constituent_random_variables"
group_name = Symbol(group_names...)


condition_f = (x) -> Symbolics.evaluate(condition, Dict(only(obj_vars) => x))

function foo(x)
    return Symbolics.evaluate(condition, Dict(only(obj_vars) => x))
end

foo(4.2)

# This is wrong: 
condition_f(4.2)

# Set membership MWE: 
using Symbolics
#using SymbolicUtils
@variables x
eqn = x ~ 0.5

res = substitute(eqn, Dict(x => 0.4))
SymbolicUtils.evaluate(substitute(eqn, Dict(x => 0.4)))

is_less(x, eqn) = x < eqn.rhs ? true : false
function is_less(x, eqn)
    if x < eqn.rhs
        return true
    else
        return false
    end
end

is_less(0.4, eqn)

using DomainSets
condition_f = (x_cand) -> substitute(res, Dict(x => x_cand))
domain = IndicatorFunction{Float64}(condition_f)

@register_symbolic _is_in_domain(x, domain::Domain)
_is_in_domain(val, domain::Domain) = Int(val ∈ domain)# ? 1.0 : 0.0

_is_in_domain(0.4, domain)


substitute(_is_in_domain(H, domain_obj), Dict(H => 0.5))

symbolic_check = _is_in_domain(x, domain_obj)

subs = Dict(x => 0.5)
substituted_check = substitute(symbolic_check, subs)

res = condition_f(4.2)
Int(res)






# Note indicator function defines a domain which is already defined by condtion, so may be unnecessary? 
# No it defines an inequality, it is nicer to do with domain sets. 


function construct_optimization_problem(ouq_sys::OUQSystem{<:ProbabilityObjective, WinklerExtremalMeasures}, ::OptimizationModel, ::Oracle; kwargs...)
end

@debug "Objective: $objective.objective"
    
_discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)

group_names, constituent_random_variables, induced_discrete_measure = process_expression(objective._obj, ouq_sys, _discrete_measure_map, oracle_or_symbolic; ensure_singleton = false)

@debug "Group names: $group_names"
@debug "Constituent variable group: $constituent_random_variables"
group_name = Symbol(group_names...)


group_names = get_group_names(ouq_sys.objective._obj, ouq_sys; ensure_singleton = false)
constituent_random_variables = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
num_groups = length(get_group_names(ouq_sys.objective._obj, ouq_sys; ensure_singleton = false))