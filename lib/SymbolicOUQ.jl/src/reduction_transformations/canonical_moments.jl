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

function create_discrete_measure_map(admissible_set::AbstractAdmissibleSet, ::StengerCanonicalMoments)
    constraints_map = create_constraints_map(admissible_set)
    dm_map = OrderedDict{Symbol, DiscreteMeasure}()
    for (k, v) in constraints_map
        n_supports = length(v) + 1
        @debug "Creating discrete measure for $k with $n_supports supports"
        dm_map[k] = create_discrete_measure(k, admissible_set.random_variable_map[k], n_supports)
    end
    return dm_map
end
