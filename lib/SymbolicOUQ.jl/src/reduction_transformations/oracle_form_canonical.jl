using CanonicalMoments
using OrderedCollections
using ModelingToolkit

using SymbolicOUQ
exportall(SymbolicOUQ)

function discrete_measure_map(ouq_sys::OUQSystem, reduction_alg::StengerCanonicalMoments, oracle_or_symbolic::Oracle, )
    transformed_discrete_measure_map = OrderedDict{Symbol, DiscreteMeasure}()
    raw_moments_map = raw_moments_map(ouq_sys)
    p_free_map = p_free_map(ouq_sys)
    for (k, v) in constraints_map(ouq_sys)
        transform_functor = DiscreteMeasureTransform1(raw_moments_map[k])
        transformed_discrete_measure_map[k] = transform_functor(p_free_map[k]; support_alg = reduction_alg.support_alg, weight_alg = reduction_alg.weight_alg)
    end
    return transformed_discrete_measure_map
end

kwargs = (;)

function construct_optimization_problem(ouq_sys::OUQSystem{ExpectationObjective, StengerCanonicalMoments}, ::OptimizationModel, ::Oracle; kwargs...)
end

_constraints_map = constraints_map(ouq_sys)
_raw_moments_map = raw_moments_map(ouq_sys)

#process_expression(objective, ouq_sys, discrete_measure_map)
# Copying the code in process_expression for performance: 
expression = ouq_sys.objective
ensure_singleton = false

get_variables(ouq_sys.objective)
get_variables(objective)
get_variables(expression)

@debug "Processing expression: $expression"
group_names = get_group_names(expression._obj, ouq_sys; ensure_singleton)
@btime if length(group_names) == 1
    induced_discrete_measure = (discrete_measure_vec) -> _discrete_measure_vec[1]
else
    induced_discrete_measure = ProductDiscreteMeasure([_discrete_measure_vec[i] for i in 1:length(group_names)])
end

@btime [_discrete_measure_vec[i] for i in 1:length(group_names)]
@btime map(i -> _discrete_measure_vec[i], 1:length(group_names)) # Slower than for loop

#constituent_random_variables = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
#@debug "Constituent random variables: $constituent_random_variables"

#= if length(group_names) == 1 # Single random variable
    induced_discrete_measure = discrete_measure_map[group_name]
else # Multiple random variables
    induced_discrete_measure = ProductDiscreteMeasure([discrete_measure_map[_group_name] for _group_name in group_names])
end  

return group_names, constituent_random_variables, induced_discrete_measure =#
# Note that we don't even need to calculate all the transformed measures, only the ones the objective is composed of: 


_p_free_map = p_free_map(ouq_sys)
group_num_rand_vars = map(length, values(_p_free_map))
if all(x -> x == group_num_rand_vars[1], group_num_rand_vars)
    partition = (p_frees_cand) -> reshape(p_frees_cand, length(group_num_rand_vars),group_num_rand_vars[1])
else
    partition = (p_frees_cand) -> [view(p_frees_cand, 1:cumsum(group_num_rand_vars)[i]) for i in 1:length(group_num_rand_vars)]
end

objective = ouq_sys.objective
p_frees_vec = reduce(vcat, values(p_free_map(ouq_sys)))
p_frees_cand = fill(0.5, length(p_frees_vec))

# These follow the same order: 
transform_functors_vec = map(DiscreteMeasureTransform1, values(_raw_moments_map))



# Hot loop: 
_partitioned_p_frees = partition(p_frees_cand)
_discrete_measure_vec = [f(row) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
induced_discrete_measure = ProductDiscreteMeasure([discrete_measure_map[_group_name] for _group_name in group_names])

# Slightly worse that above and similar variants: 
#@btime map(i -> transform_functors_vec[i](view(_partitioned_p_frees, i,:)), 1:size(_partitioned_p_frees, 1))


i = 1
_group_name1 = group_names[i]
# Getting productdiscrete measure is much more expensive so don't do unless required: 
@btime ProductDiscreteMeasure([_discrete_measure_vec[i]])
@btime _discrete_measure_vec[i]

group_names = [:_Q]


# Also for kicks compare against a substitute: 

