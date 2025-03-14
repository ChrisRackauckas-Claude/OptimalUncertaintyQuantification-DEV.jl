using CanonicalMoments
using OrderedCollections
using ModelingToolkit

import SymbolicUtils.Rewriters: Chain
import Symbolics: wrap
import CanonicalMoments: RawMomentSequence


function get_raw_moment_order(equation::Union{Equation, Inequality}, random_var::Num)
    remove_expectation_rule = @rule 𝔼(~f) => ~f
    extract_moment_rule = @rule ^(~base, ~exponent) => ~exponent
    combined_rule = Chain([remove_expectation_rule, extract_moment_rule])
    _eq = simplify(equation, combined_rule)
    if Symbolics.wrap(_eq.lhs) === random_var
        return 1
    end
    order = _eq.lhs
    if !isa(order, Int64)
        error("Equation $(equation) is not a raw moment equation of the form: 𝔼(Q^n) ~ <Float64> where n is an Integer")
    end
    return order
end

function CanonicalMoments.RawMomentSequence(random_var::Num, constraints::Vector{Union{Equation, Inequality}})
    num_group_cons = length(constraints)
    raw_moment_sequence = fill(NaN, num_group_cons)
    for (i, constraint) in enumerate(constraints)
        raw_moment_sequence[get_raw_moment_order(constraint, random_var)] = constraint.rhs
    end
    !any(isnan, raw_moment_sequence) || error("Raw moments have holes")
    lb, ub = getbounds(random_var)
    return RawMomentSequence(raw_moment_sequence, lb, ub)
end

function create_raw_moments_map(admissible_set::AbstractAdmissibleSet)
    constraints_map = create_constraints_map(admissible_set)# Reuse existing? 
    raw_moments_map = OrderedDict{Symbol, RawMomentSequence}()
    for (k, v) in constraints_map
        length(admissible_set.random_variable_map[k]) == 1 || error("Group is not independent, cannot use canonical moments")
        random_var = only(admissible_set.random_variable_map[k])
        raw_moments_map[k] = RawMomentSequence(random_var, v)
    end
    return raw_moments_map
end

# This creates the optimization decision variables for the canonical moment problem.
# Some code repetition with create_discrete_measure but keeping both makes sense because of the need to provide correct bounds for supports in discrete_measure case.  
function create_free_variable_vec(group_name::Symbol, n_supports::Int64)
    p_frees = Num[]
    for i in 1:n_supports
        p_free_name = Symbol(:p_free, group_name, :_, i)
        push!(p_frees, only(Symbolics.@variables $p_free_name, [bounds = (0.0, 1.0)]))
    end
    return p_frees
end

""" 
Single function to return all 4 maps: 
- constraints_map::OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}. Maps group to vector of constraints. 
- raw_moments_map::OrderedDict{Symbol, CanonicalMomentsRawMomentSequence}. Maps group to raw moment sequence. 
- p_free_map::OrderedDict{Symbol, Vector{Num}}. Maps group to vector of free decision variables of the optimization problem. 
- transformed_discrete_measure_map::OrderedDict{Symbol, DiscreteMeasures.DiscreteMeasure}. Maps group to (transformed) discrete measure, where the weights and supports are a function of the free decision variables. 
"""
function create_canonical_moment_maps(admissible_set::AbstractAdmissibleSet, reduction_alg::StengerCanonicalMoments)
    constraints_map = create_constraints_map(admissible_set)
    raw_moments_map = create_raw_moments_map(admissible_set)
    p_free_map = OrderedDict{Symbol, Vector{Num}}()
    transformed_discrete_measure_map = OrderedDict{Symbol, DiscreteMeasure}()
    for (k, v) in constraints_map
        n_supports = length(v) + 1
        @debug "Creating a free decision variable vector for $k of length $n_supports"
        p_free = create_free_variable_vec(k, n_supports)
        p_free_map[k] = p_free
        transform_functor = DiscreteMeasureTransform1(raw_moments_map[k])
        transformed_discrete_measure_map[k] = transform_functor(p_free; support_alg = reduction_alg.support_alg, weight_alg = reduction_alg.weight_alg)
    end
    return constraints_map, raw_moments_map, p_free_map, transformed_discrete_measure_map
end
