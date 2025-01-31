using SymbolicOUQ
using JuMP 
using DiscreteMeasures
using OrderedCollections

exportall(SymbolicOUQ)
ENV["JULIA_DEBUG"] = "all"

constraints_map = create_constraints_map(ouq_sys.admissible_set)
dm_map = create_discrete_measure_map(ouq_sys.admissible_set)

function create_optimization_problem(ouq_sys::OUQSystem, ::typeof(JuMP.Model()))
end



optimization_problem = JuMP.Model()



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

optim_vars_sub = OrderedDict(optim_vars[i] => jump_vars[i] for i in 1:length(optim_vars))

function convert_constraint(constraint_map::OrderedDict{Symbol, Vector{Equation}}, discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}, optimization_problem::JuMP.Model, optim_vars_sub::OrderedDict{Num, JuMP.VariableRef}, reduction_algorithm::AbstractReductionAlgorithm)
end

constraints_map = create_constraints_map(admissible_set)

c1 = admissible_set.constraints[2].lhs
dm = dm_map[:_θ]
dependent_rand_vars = admissible_set.random_variable_map[:_θ]

expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(dependent_rand_vars .=> args)), dm)
c1_exp = expectation_rule(c1)


#= expectation_rule = @rule 𝔼(~x) => ~x

expectation(~x->~x, dm)

expectation_rule = @rule 𝔼(~f) => expectation(eval(build_function(~f, θ)), dm)
# Note: All you need to do is the functional form inside E
# Nothing to do with random variables or symbolic variables at all.
# Just need to lambda function inside.

expectation(θ->θ, dm)
expectation(θ->θ^2, dm)

numeric_function = eval(build_function(θ^2, θ))
numeric_function(1.0)

expectation(numeric_function, dm)

numeric_function = eval(toexpr(θ^2))
c1_exp = expectation_rule(c1)

expectation(a->a, dm)

x = [
    [1.0, 2.0, 2.5],
    [3.0, 4.0, 5.0]
]

w = [
    [10.0, 20.0, 25],
    [30.0, 40.0, 6.0]
]

_3ddm = DiscreteMeasure(x, w)

#pdm = ProductDiscreteMeasure([dm, dm])
dms = DiscreteMeasure.(x, w)
expectation(a->a, _3ddm)


numeric_function2(e, args) = substitute(e, Dict(get_variables(e) .=> args))
numeric_function2(θ^2, 2.0)
 =#

#expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, 
