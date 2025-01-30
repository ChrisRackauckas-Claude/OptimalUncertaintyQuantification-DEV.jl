using SymbolicOUQ
using JuMP 
using DiscreteMeasures

exportall(SymbolicOUQ)
ENV["JULIA_DEBUG"] = "all"

function create_optimization_problem(ouq_sys::OUQSystem, ::typeof(JuMP.Model()))
end

optimization_problem = JuMP.Model()

constraints_map = create_constraints_map(ouq_sys.admissible_set)

dm_map = create_discrete_measure_map(ouq_sys.admissible_set)

all_weights = reduce(vcat, weights.(values(dm_map)))
all_supports = reduce(vcat, support.(values(dm_map)))

optim_vars = reduce(vcat, [weights.(values(dm_map)) ; support.(values(dm_map))])
all_bounds = getbounds.(optim_vars)
function get_finite_bounds(optim_vars; min_bound = 1e-10, max_bound = 1e10)
    @debug "Making bounds finite: min_bound = $min_bound, max_bound = $max_bound"
    lower_bound = map(x -> x[1] != -Inf ? x[1] : min_bound, all_bounds)
    upper_bound = map(x -> x[2] != Inf ? x[2] : max_bound, all_bounds)
    return lower_bound, upper_bound
end


lower_bounds, upper_bounds = get_finite_bounds(optim_vars)


JuMP.@variable(optimization_problem, jump_vars[1:length(optim_vars)])


set_lower_bound.(jump_vars, lower_bounds)
set_upper_bound.(jump_vars, upper_bounds)

optim_vars_sub = Dict(optim_vars[i] => jump_vars[i] for i in 1:length(optim_vars))

function convert_constraint(constraint::Equation, optimization_problem::JuMP.Model, optim_vars_sub::Dict{Num, JuMP.VariableRef}, reduction_algorithm::AbstractReductionAlgorithm)
end

c1 = admissible_set.constraints[2]