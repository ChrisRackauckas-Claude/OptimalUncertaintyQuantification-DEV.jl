# Helper functions:
function var_to_randvargroup(var, random_variable_map)
    randvargroups = [k for (k, v) in random_variable_map if var in Set(v)]
    length(randvargroups) == 1 || throw(
        ArgumentError("A random variable can only belong to one randvargroup. $(var) belongs to $(randvargroups)"),
    )
    return only(randvargroups)
end

function expression_to_randvargroups(
    expression,
    random_variable_map;
    ensure_singleton = true,
    ensure_coverage = false,
)

    vars = Symbolics.get_variables(expression; is_atomic = ouq_is_atomic)
    vars = filter(v -> !ModelingToolkit.isparameter(v), vars)

    if ensure_singleton
        @assert length(vars) == 1 "Expression $expression has multiple random variables $vars. Disable `ensure_singleton` if this is intended."
        return unique([var_to_randvargroup(only(vars), random_variable_map)])
    else
        @debug "Expression $expression has multiple random variables $vars"
        unordered_randvargroups = Set([var_to_randvargroup(var, random_variable_map) for var in vars])
        if ensure_coverage
            @assert isequal(
                unordered_randvargroups,
                Set(keys(random_variable_map)),
            ) "Expression $expression does not depend on all random variables in the random variable map."
            return keys(random_variable_map) # return this because it is ordered
        else
            return [
                randvargroup for randvargroup in keys(random_variable_map) if randvargroup in unordered_randvargroups
            ]
        end
    end
end

#########################################################################
# Logic to construct reduction_data maps: 
# 1. constraints_map 
# Populate reduction data maps:
function create_constraints_map(random_variable_map, constraints)
    constraints_map = OrderedDict(
        var => Union{Equation,Inequality}[] for var in keys(random_variable_map)
    )
    for c in constraints
        randvargroups = expression_to_randvargroups(
            c,
            random_variable_map;
            ensure_singleton = true,
            ensure_coverage = false,
        )
        push!(constraints_map[only(randvargroups)], c)
    end
    return constraints_map
end


# 2. discrete_measure_map 

# Creates a DiscreteMeasure for a randvargroup with `n_supports` supports.
# The supports `x` and weights `w` are vectors of symbolic variables.
function create_discrete_measure(
    randvargroup::Symbol,
    random_variable::Num,
    n_supports::Int64,
)
    supports = Num[]
    weights = Num[]

    # Don't use symbolic arrays!
    # Each of these is a vector of vectors
    for i = 1:n_supports
        weight_name = Symbol(:w, randvargroup, :_, i)
        support_name = Symbol(:x, randvargroup, :_, i)
        push!(
            supports,
            only(Symbolics.@variables $support_name, [bounds = getbounds(random_variable)]),
        )
        push!(weights, only(Symbolics.@variables $weight_name, [bounds = (0.0, 1.0)]))
    end

    return DiscreteMeasure(supports, weights)
end

function create_discrete_measure(
    randvargroup::Symbol,
    random_variables::Vector{Num},
    n_supports::Int64,
)
    supports = Vector{Num}[]
    weights = Num[]

    # Each of these is a vector of vectors
    for i = 1:n_supports
        weight_name = Symbol(:w, randvargroup, :_, i)
        single_supports_vec = Num[]
        for (j, var) in enumerate(random_variables)
            support_name = Symbol(:x, randvargroup, :_, i, :_, nameof(var))
            push!(
                single_supports_vec,
                only(Symbolics.@variables $support_name, [bounds = getbounds(var)]),
            )
        end
        push!(weights, only(Symbolics.@variables $weight_name, [bounds = (0.0, 1.0)]))
        push!(supports, single_supports_vec)
    end

    return DiscreteMeasure(supports, weights)
end

function create_discrete_measure_map(
    random_variable_map,
    constraints_map,
    ::WinklerExtremalMeasures,
)
    dm_map = OrderedDict{Symbol,DiscreteMeasure}()
    for (randvargroup, constraints) in constraints_map
        n_supports = length(constraints) + 1
        @debug "Creating discrete measure for $randvargroup with $n_supports supports"
        dm_map[randvargroup] = create_discrete_measure(
            randvargroup,
            random_variable_map[randvargroup],
            n_supports,
        )
    end
    return dm_map
end

#########################
# TO CHECK: 
########################

# Each constraint is assigned to the independent random variable it is part of.
# Currently, each constraint can only be defined in terms of a single random variable.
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
