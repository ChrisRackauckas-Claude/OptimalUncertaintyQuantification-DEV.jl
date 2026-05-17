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
    constraints,
    ::WinklerExtremalMeasures,
)
    n_supports = length(constraints) + 1
    supports = Num[]
    weight_vars_vec = Num[]
    support_vars_vec = Num[]

    # Don't use symbolic arrays!
    # Each of these is a vector of vectors
    for i = 1:n_supports
        weight_name = Symbol(:w, randvargroup, :_, i)
        support_name = Symbol(:x, randvargroup, :_, i)
        support_var =
            only(Symbolics.@variables $support_name, [bounds = getbounds(random_variable)])
        weight_var = only(Symbolics.@variables $weight_name, [bounds = (0.0, 1.0)])
        push!(supports, support_var)
        push!(support_vars_vec, support_var)
        push!(weight_vars_vec, weight_var)
    end

    return DiscreteMeasure(supports, weight_vars_vec), vcat(weight_vars_vec, support_vars_vec)
end
#=

Naming convention for supports and weights with multiple random variables in a group. 
If you have 2 random variables x_a, x_b with 3 supports (each is 2 dimensional - giving 6 variables), plus 3 weights. Total 9. 
              b
              ^
              |
        x_2_b |        ● support 2 = (x_2_a, x_2_b), weight w_2
              |
        x_3_b |   ● support 3 = (x_3_a, x_3_b), weight w_3
              |
        x_1_b |             ● support 1 = (x_1_a, x_1_b), weight w_1
              |
              +---------------------------------> a
                    x_3_a   x_2_a      x_1_a

=#

function create_discrete_measure(
    randvargroup::Symbol,
    random_variables::Vector{Num},
    constraints,
    ::WinklerExtremalMeasures,
)
    n_supports = length(constraints) + 1
    supports = Vector{Num}[]
    weight_vars_vec = Num[]
    support_vars_vec = Num[]

    # Each of these is a vector of vectors
    for i = 1:n_supports
        weight_name = Symbol(:w, randvargroup, :_, i)
        single_supports_vec = Num[]
        for (j, var) in enumerate(random_variables)
            support_name = Symbol(:x, randvargroup, :_, i, :_, nameof(var))
            support_var = only(Symbolics.@variables $support_name, [bounds = getbounds(var)])
            push!(single_supports_vec, support_var)
            push!(support_vars_vec, support_var)
        end
        push!(weight_vars_vec, only(Symbolics.@variables $weight_name, [bounds = (0.0, 1.0)]))
        push!(supports, single_supports_vec)
    end

    return DiscreteMeasure(supports, weight_vars_vec), vcat(weight_vars_vec, support_vars_vec)
end

function create_discrete_measure(
    randvargroup::Symbol,
    random_variable::Num,
    constraints,
    alg::StengerCanonicalMoments,
)
    num_group_cons = length(constraints)
    raw_moment_sequence = fill(NaN, num_group_cons)
    for constraint in constraints
        order = get_raw_moment_order(constraint, random_variable)
        1 <= order <= num_group_cons || error("Raw moments have holes")
        # Symbolics v7 stores numeric equation sides as symbolic constants; the
        # raw moment sequence is numeric, so unwrap constants at this boundary.
        raw_moment_sequence[order] = SymbolicUtils.unwrap_const(constraint.rhs)
    end
    !any(isnan, raw_moment_sequence) || error("Raw moments have holes")

    lb, ub = getbounds(random_variable)
    raw_moments = RawMomentSequence(raw_moment_sequence, lb, ub)
    p_free_vars = Num[]
    for i in 1:(num_group_cons + 1)
        p_free_name = Symbol(:p_free, randvargroup, :_, i)
        push!(p_free_vars, only(Symbolics.@variables $p_free_name, [bounds = (1e-5, 1.0)]))
    end

    transform_functor = DiscreteMeasureTransform1(raw_moments)
    discrete_measure = transform_functor(
        p_free_vars;
        support_alg = alg.support_alg,
        weight_alg = alg.weight_alg,
    )
    return discrete_measure, p_free_vars
end

function create_discrete_measure(
    randvargroup::Symbol,
    random_variables::Vector{Num},
    constraints,
    ::StengerCanonicalMoments,
)
    error("Group is not independent, cannot use canonical moments")
end

function create_discrete_measure_map(
    random_variable_map,
    constraints_map,
    alg::AbstractReductionAlgorithm,
)
    discrete_measure_map = OrderedDict{Symbol,DiscreteMeasure}()
    decision_vars_map = OrderedDict{Symbol,Vector{Num}}()
    for (randvargroup, constraints) in constraints_map
        @debug "Creating discrete measure for $randvargroup with $(length(constraints) + 1) supports"
        discrete_measure, decision_vars = create_discrete_measure(
            randvargroup,
            random_variable_map[randvargroup],
            constraints,
            alg,
        )
        discrete_measure_map[randvargroup] = discrete_measure
        decision_vars_map[randvargroup] = decision_vars
    end
    return discrete_measure_map, decision_vars_map
end

# For canonical moments: raw_moments_map, p_free_map: 
function get_raw_moment_order(constraint, random_var)
    remove_expectation_rule = @rule 𝔼(~f) => ~f
    extract_moment_rule = @rule ^(~base, ~exponent) => ~exponent
    combined_rule = Chain([remove_expectation_rule, extract_moment_rule])
    _eq = Symbolics.simplify(constraint; rewriter=combined_rule)
    if Symbolics.wrap(_eq.lhs) === random_var
        return 1
    end
    # Symbolics v7 can leave literal powers as symbolic constants after the
    # rewrite from 𝔼(Q^n) to n, so unwrap before validating the moment order.
    order = SymbolicUtils.unwrap_const(_eq.lhs)
    if !isa(order, Integer)
        error("Equation $(constraint) is not a raw moment equation of the form: 𝔼(Q^n) ~ <Float64> where n is an Integer")
    end
    return Int(order)
end

function create_raw_moments_map(random_variable_map, constraints_map)
    raw_moments_map = OrderedDict{Symbol,RawMomentSequence}()
    for (randvargroup, constraints) in constraints_map
        length(random_variable_map[randvargroup]) == 1 ||
            error("Group is not independent, cannot use canonical moments")
        random_var = only(random_variable_map[randvargroup])
        num_group_cons = length(constraints)
        raw_moment_sequence = fill(NaN, num_group_cons)
        for constraint in constraints
            order = get_raw_moment_order(constraint, random_var)
            1 <= order <= num_group_cons || error("Raw moments have holes")
            # Symbolics v7 stores numeric equation sides as symbolic constants; the
            # raw moment sequence is numeric, so unwrap constants at this boundary.
            raw_moment_sequence[order] = SymbolicUtils.unwrap_const(constraint.rhs)
        end
        !any(isnan, raw_moment_sequence) || error("Raw moments have holes")
        lb, ub = getbounds(random_var)
        raw_moments_map[randvargroup] = RawMomentSequence(raw_moment_sequence, lb, ub)
    end
    return raw_moments_map
end

#######################################################
# For compound expressions: 

"""
    process_expression(expression, ouq_sys::OUQSystem; ensure_singleton = false, ensure_coverage = false)

Map an expression to the randvargroups it depends on, the corresponding
constituent random variables, and the induced discrete measure used when
reducing integrals over the expression. A single randvargroup returns its
`DiscreteMeasure`; multiple independent randvargroups are combined into a
`ProductDiscreteMeasure`.

Returns `(randvargroups, constituent_random_variables, induced_discrete_measure)`:
- `randvargroups::Vector{Symbol}`: ordered randvargroup keys from `ouq_sys.random_variable_map`.
- `constituent_random_variables::Vector{Num}`: flattened random variables from those groups, in the same order.
- `induced_discrete_measure::Union{DiscreteMeasure,ProductDiscreteMeasure}`: the measure to integrate against.

For example, if `random_variable_map` contains `:_Q => Q` and `:_K => K`, then
`process_expression(Q / K, ouq_sys)` returns `[:_Q, :_K]`, `[Q, K]`, and the
product measure formed from the two independent group measures.
"""
function process_expression(
    expression,
    ouq_sys::OUQSystem;
    ensure_singleton=false,
    ensure_coverage=false,
)
    @debug "Processing expression: $expression"
    random_variable_map = ouq_sys.random_variable_map
    discrete_measure_map = ouq_sys.reduction_data.discrete_measure_map
    randvargroups = collect(expression_to_randvargroups(
        expression,
        random_variable_map;
        ensure_singleton,
        ensure_coverage,
    ))
    # Since randvargroups is ordered, constituent random variables is also ordered.
    # `init = Num[]` makes scalar and vector randvargroups flatten to `Vector{Num}`.
    constituent_random_variables = reduce(
        vcat,
        random_variable_map[randvargroup] for randvargroup in randvargroups;
        init = Num[],
    )
    @debug "Constituent random variables: $constituent_random_variables"
    if length(randvargroups) == 1 # Single randvargroup
        induced_discrete_measure = discrete_measure_map[only(randvargroups)]
    else # Multiple random variables
        induced_discrete_measure = ProductDiscreteMeasure([
            discrete_measure_map[randvargroup] for randvargroup in randvargroups
        ])
    end
    return randvargroups, constituent_random_variables, induced_discrete_measure
end
