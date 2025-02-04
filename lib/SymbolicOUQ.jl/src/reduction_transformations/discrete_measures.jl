# Creates a 1D DiscreteMeasure (dispatches on Num vs Vector{Num}) with `n_supports` supports. The supports `x` and weights `w` are vectors of symbolic variables.
function create_discrete_measure(ind_var_name::Symbol, random_variable::Num, n_supports::Int64)
    support_name = Symbol(:x, ind_var_name)
    weight_name = Symbol(:w, ind_var_name)

    decision_vars = Symbolics.@variables  begin
        $support_name[1:n_supports], [bounds = getbounds(random_variable)]
        $weight_name[1:n_supports], [bounds = (0.0, 1.0)]
    end
    decision_vars = Symbolics.scalarize(decision_vars)    
    return DiscreteMeasure(decision_vars[1], decision_vars[2])
end

function create_discrete_measure(ind_var_name::Symbol, random_variables::Vector{Num}, n_supports::Int64)
    @error "Not implemented for dependent random variables"
end

# Each constraint is assigned to the independent random variable it is part of.
# Currently, each constraint can only be defined in terms of a single random variable.
function create_constraints_map(admissible_set::AbstractAdmissibleSet) # TODO: rite in terms of map_vars_to_group
    constraints_map = OrderedDict(var => Union{Equation, Inequality}[] for var in keys(admissible_set.random_variable_map))
    for c in admissible_set.constraints
        matches = [k for (k,v) in admissible_set.random_variable_map if isequal(only(get_variables(c)), v)] # Only specifies that constraints should be in terms of a single random variable.
        length(matches) == 1 || throw(ArgumentError("Constraint $c can only be formulated in terms of random variables specifed in the `symbolic_measure`"))
        push!(constraints_map[only(matches)], c)
    end
    return constraints_map
end

# Var is after calling get_variables(expression)
function map_var_to_group(var::Num, random_variable_map::OrderedDict{Symbol, Union{Num, Vector{Num}}})
    matches = [k for (k,v) in random_variable_map if isequal(var, v)]
    length(matches) == 1 || throw(ArgumentError("A random variable can only belong to one random variable group"))
    return only(matches)
end

function map_expression_to_group(expression::Union{Num, Symbolics.BasicSymbolic}, random_variable_map::OrderedDict{Symbol, Union{Num, Vector{Num}}}; ensure_singleton=true)
    if ensure_singleton
        vars = get_variables(expression)
        @assert length(vars) == 1
        return OrderedDict(only(vars) => map_var_to_group(only(vars), random_variable_map))
    else
        vars = get_variables(expression)
        @debug "Expression $expression has multiple random variables $vars"
        return OrderedDict(var => map_var_to_group(var, random_variable_map) for var in vars)
    end 
end

#vars::Vector{Union{Num, BasicSymbolic}}
# wrap(var::Num) gives a BasicSymbolic
function map_var_to_group(var::Union{Num, BasicSymbolic}, random_variable_map::OrderedDict{Symbol, Union{Num, Vector{Num}}}; ensure_singleton=true)
    if ensure_singleton # get_variables(var) returns a single variable and only matches one random variable group
        matches = [k for (k,v) in random_variable_map if isequal(only(get_variables(var)), v)] # Only specifies that constraints should be in terms of a single random variable.
        length(matches) == 1 || throw(ArgumentError("Only expressions in terms of a single random variable are supported"))
        return only(matches)
    else
        @error "Not implemented for multiple random variables"
        for var in get_variables(var)
        end
    end
end

#function map_var_to_group(Vector{Union{Num, BasicSymbolic}}, random_variable_map::OrderedDict{Symbol, Union{Num, Vector{Num}}}; ensure_singleton=true)


function create_discrete_measure_map(admissible_set::AbstractAdmissibleSet)
    constraints_map = create_constraints_map(admissible_set)
    dm_map = OrderedDict{Symbol, DiscreteMeasure}()
    for (k, v) in constraints_map
        n_supports = length(v) + 1
        @debug "Creating discrete measure for $k with $n_supports supports"
        dm_map[k] = create_discrete_measure(k, admissible_set.random_variable_map[k], n_supports)
    end
    return dm_map
end

