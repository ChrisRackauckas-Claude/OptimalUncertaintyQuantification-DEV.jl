using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test
using DomainSets
import Symbolics: unwrap

exportall(SymbolicOUQ)

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "Flood Q only"
ouq_sys = probability_winkler_problems[name]

condition = only(arguments(ouq_sys.objective._obj))
obj_vars = get_variables(condition)

condition_f = (x) -> substitute(condition, Dict(only(obj_vars) => x))
domain_obj = IndicatorFunction{Float64}(condition_f)
_is_in_domain(val, domain::Domain) = val ∈ domain ? 1.0 : 0.0
@register_symbolic _is_in_domain(x, domain::Domain)

res = condition_f(4.2)
Int(res)






# Note indicator function defines a domain which is already defined by condtion, so may be unnecessary? 
# No it defines an inequality, it is nicer to do with domain sets. 


function construct_optimization_problem(ouq_sys::OUQSystem{<:ProbabilityObjective, WinklerExtremalMeasures}, ::OptimizationModel, ::Oracle; kwargs...)
end

group_names = get_group_names(ouq_sys.objective._obj, ouq_sys; ensure_singleton = false)
constituent_random_variables = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
num_groups = length(get_group_names(ouq_sys.objective._obj, ouq_sys; ensure_singleton = false))