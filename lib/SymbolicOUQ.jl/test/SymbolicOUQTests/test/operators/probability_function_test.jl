using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test
using DomainSets
import Symbolics: unwrap
using DiscreteMeasures

exportall(SymbolicOUQ)

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "BMI"
ouq_sys = probability_winkler_problems[name]
ENV["JULIA_DEBUG"] = "all"

objective = ouq_sys.objective

# First do symbolic form with probabilistic objective functions: 
extract_condition_rule = @rule ℙ(~condition) => ~condition
condition = simplify(objective._obj; rewriter = extract_condition_rule)  

# Symbolics.evaluate(condition, Dict(constituent_random_variables .=> <values>)
# gives the result of the indicator function 
@debug "Objective: $objective.objective"

oracle_or_symbolic = Symbolic()
_discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
group_names, constituent_random_variables, induced_discrete_measure = process_expression(condition, ouq_sys, _discrete_measure_map, oracle_or_symbolic; ensure_singleton = false)

## In the exact case, we are using the Symbolic.evaluate function 
reduced_objective = expectation((single_support) -> Symbolics.evaluate(condition, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)
@debug "Symbolics reduced objective: $reduced_objective"

# Constraints: 
_constraints_map = constraints_map(ouq_sys)
_reduced_constraints = Equation[] # Currently only equalities. Should extend to Inequalities trivially in symbolics, but JuMP requires more work. 
for group_name in keys(_constraints_map)
    @debug "Adding constraints for $group_name"
    for constraint in _constraints_map[group_name]
        push!(_reduced_constraints, get_reduced_symbolic_constraint(constraint, _discrete_measure_map[group_name], ouq_sys.admissible_set.random_variable_map[group_name]))
    end
end

function get_reduced_symbolic_constraint(constraint::Union{Equation, Inequality}, discrete_measure::Union{DiscreteMeasure, ProductDiscreteMeasure}, random_variable_group::Union{Num, Vector{Num}})
    @debug "Original constraint: $constraint"
    @debug "Random variable group: $random_variable_group"

    expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(random_variable_group .=> args)), discrete_measure)
    reduced_constraint = simplify(constraint; rewriter = expectation_rule)
    @debug "Symbolics reduced constraint: $reduced_constraint"
    return reduced_constraint
end

# Weights constraints: 
_weight_constraints = Equation[]
for group_name in keys(_discrete_measure_map)
    @debug "Adding weight constraints for $group_name"
    push!(_weight_constraints, sum(weights(_discrete_measure_map[group_name])) ~ 1.0)
end

_symbolic_decision_vars = extract_decision_vars(_discrete_measure_map)

debug_info = Dict(:induced_discrete_measure => induced_discrete_measure,
                :reduced_objective => reduced_objective,
                :decision_vars => _symbolic_decision_vars,
                :_discrete_measure_map => _discrete_measure_map)

return optim_model, debug_info







@named opt_sys = OptimizationSystem(reduced_objective, p_frees_vec, []; kwargs...)
sys = structural_simplify(opt_sys)
u0_map = map(v -> 0.5*(ModelingToolkit.getbounds(v)[1] .+ ModelingToolkit.getbounds(v)[2]), unknowns(sys))
debug_info = Dict(:induced_discrete_measure => induced_discrete_measure, 
                    :reduced_objective => reduced_objective,
                    :decision_vars => p_frees_vec,
                    :_discrete_measure_map => _discrete_measure_map
                    )
opt_prob = OptimizationProblem(sys, u0_map, []; kwargs...)
return opt_prob, debug_info


expectation_rule = @rule ~condition => expectation((single_support) -> Symbolics.substitute(~condition, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)


x_supp_1 = induced_discrete_measure.x[1]

single_support_test = [0.5, 0.5]
expectation_rule = @rule ~condition => expectation((single_support) -> Symbolics.substitute(~condition, Dict(constituent_random_variables .=> single_support_test)), induced_discrete_measure)
reduced_objective = simplify(condition; rewriter = expectation_rule)

expectation((single_support) -> Symbolics.evaluate(condition, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)

Symbolics.fast_substitute(condition, Dict(constituent_random_variables .=> single_support_test))





# CVAR rule: 
# For OUQCertificationProblem 
probability_rule = @rule ℙ(~f) => CVAR(~f, induced_discrete_measure, threshold = 0.02)
CVAR(~f, induced_discrete_measure, threshold = 0.02)

# Approximations rules: SmoothApproximations.jl
probability_rule = @rule ℙ(~f) => 𝔼(~𝟙(~f))

# Exact rule: 
probability_rule = @rule ℙ(~f) => 𝔼(~𝟙(~f))
expectation_rule = @rule 𝟙(~f) => if_else((single_support) -> substitute(~f, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)

# Mapping R(num_supports, num_weights) -> R 

# Specify different rewriter rule based on method: 
expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(constituent_random_variables .=> single_support)), induced_discrete_measure)
reduced_objective = simplify(objective._obj; rewriter = expectation_rule)

# Work with this: 
indicator: R, 1D_set -> {0, 1} 

R² -> R # Smooth 

indicator: R^2 -> {0, 1}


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


function construct_optimization_problem(ouq_sys::OUQSystem{<:ProbabilityObjective, WinklerExtremalMeasures}, ::OptimizationModel, ::Symbolic; kwargs...)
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