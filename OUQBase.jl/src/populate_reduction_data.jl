
"""
    process_expression(expression, ouq_sys::OUQSystem, discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}; ensure_singleton=true, ensure_all = false)

Given an expression involving one or more random variables, return the following: 
- `group_names`: The names of all the random variable groups the expression is composed of.
- `constituent_random_variables`: A vector of all the random variables the expression is composed of.
- `induced_discrete_measure`: This is the discrete measure induced by the `constituent_random_variables`.
If the expression is composed of a single random variable, a `DiscreteMeasure` is returned. 
If the expression is composed of multiple random variables, this is the joint law and due to mutual independence of groups, a `ProductDiscreteMeasure` is returned.
- `ensure_singleton`: If true, the expression is expected to depend on a single random variable and the output is a vector of length 1. 
- `ensure_all`: If true, the expression is expected to depend on all the random variables in the admissible set and the output is a vector of the same length as `ouq_sys.admissible_set.random_variable_map`. 
The Lebesgue integral of the expression is taken with respect to this `induced_discrete_measure`.
""" # Only symbolic because oracle form needs more performant version. 
function process_expression(
    expression,
    ouq_sys::OUQSystem,
    discrete_measure_map::OrderedDict{Symbol,DiscreteMeasure},
    ::Symbolic;
    ensure_singleton=false,
    ensure_all=false,
)
    @debug "Processing expression: $expression"
    group_names = get_ordered_group_names(expression, ouq_sys; ensure_singleton, ensure_all)
    # Since group_names is ordered constituent random variables is also ordered. 
    constituent_random_variables = reduce(
        vcat,
        ouq_sys.admissible_set.random_variable_map[group_name] for
        group_name in group_names
    )
    @debug "Constituent random variables: $constituent_random_variables"
    if length(group_names) == 1 # Single random variable
        induced_discrete_measure = discrete_measure_map[only(group_names)]
    else # Multiple random variables
        induced_discrete_measure = ProductDiscreteMeasure([
            discrete_measure_map[_group_name] for _group_name in group_names
        ])
    end
    return group_names, constituent_random_variables, induced_discrete_measure
end


#########################
# TO CHECK: 
########################
function get_group_name(var, admissible_set::AdmissibleSet)
    group_name = [k for (k, v) in admissible_set.random_variable_map if var in Set(v)]
    length(group_name) == 1 || throw(
        ArgumentError("A random variable can only belong to one random variable group. $(var) belongs to $(group_name)"),
    )
    return only(group_name)
end
# Given a rand variable, get the name of the group it belongs to:
function get_group_name(var, ouq_sys::OUQSystem)
    return get_group_name(var, ouq_sys.admissible_set)
end

function get_ordered_group_names(
    expression,
    admissible_set::AdmissibleSet;
    ensure_singleton=true,
    ensure_all=false,
)

    vars = Symbolics.get_variables(expression; is_atomic = ouq_is_atomic)
    vars = filter(v -> !ModelingToolkit.isparameter(v), vars)

    if ensure_singleton
        @assert length(vars) == 1 "Expression $expression has multiple random variables $vars. Disable `ensure_singleton` if this is intended."
        return unique([get_group_name(only(vars), admissible_set)])
    else
        @debug "Expression $expression has multiple random variables $vars"
        unordered_group_names = Set([get_group_name(var, admissible_set) for var in vars])
        if ensure_all
            @assert isequal(
                unordered_group_names,
                Set(keys(admissible_set.random_variable_map)),
            ) "Expression $expression does not depend on all random variables in the admissible set."
            return keys(admissible_set.random_variable_map)
        else
            return [
                _group_name for _group_name in keys(admissible_set.random_variable_map) if
                _group_name in unordered_group_names
            ]
        end
    end
end
"""
    get_ordered_group_names(expression, ouq_sys::OUQSystem; ensure_singleton=true)
Given an expression (function or equation involving random variables), get the names of all the groups of random variables it depends on. 
The order should be the same as that of `ouq_sys.admissible_set.random_variable_map`
- `ensure_singleton`: If true, the expression is expected to depend on a single random variable and the output is a vector of length 1. 
- `ensure_all`: If true, the expression is expected to depend on all the random variables in the admissible set and the output is a vector of the same length as `ouq_sys.admissible_set.random_variable_map`. 
"""
function get_ordered_group_names(
    expression,
    ouq_sys::OUQSystem;
    ensure_singleton=true,
    ensure_all=false,
)
    return get_ordered_group_names(
        expression,
        ouq_sys.admissible_set;
        ensure_singleton,
        ensure_all,
    )
end

function extract_decision_vars(_discrete_measure_map)
    _vals = values(_discrete_measure_map)
    _weights = weights.(_vals)
    _supports = support.(_vals)

    # `get_variables` returns a set per expression; collect each set before
    # concatenating so the result is a flat variable list, not a vector of sets.
    _weights_vars = reduce(
        vcat,
        collect.(
            Symbolics.get_variables.(
                reduce(vcat, _weights; init=Num[]);
                is_atomic = ouq_is_atomic,
            ),
        );
        init = Any[],
    )
    _supports_vars = reduce(
        vcat,
        collect.(
            Symbolics.get_variables.(
                reduce(vcat, _supports; init=Num[]);
                is_atomic = ouq_is_atomic,
            ),
        );
        init = Any[],
    )
    # Should be `Num`s not `BasicSymbolic`s
    wrap.(unique(vcat(_weights_vars, _supports_vars)))
end

# Note: This only works for discrete measures not product discrete measures. 
function map_weights_supports_to_canonical_moments(
    discrete_measure_winkler,
    discrete_measure_cm,
)
    @assert isa(discrete_measure_winkler, DiscreteMeasure) &&
            isa(discrete_measure_cm, DiscreteMeasure) "This function only works for discrete measures not product discrete measures."
    weights_supports_dict = Dict(
        reduce(vcat, [discrete_measure_winkler.w, discrete_measure_winkler.x]) .=>
            reduce(vcat, [discrete_measure_cm.w, discrete_measure_cm.x]),
    )
    return weights_supports_dict
end