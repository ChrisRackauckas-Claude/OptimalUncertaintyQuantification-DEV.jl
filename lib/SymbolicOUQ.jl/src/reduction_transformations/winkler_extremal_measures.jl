function get_finite_bounds(optim_vars; min_bound = -1e10, max_bound = 1e10)
    all_bounds = getbounds.(optim_vars)

    lower_bound = map(x -> x[1] != -Inf ? x[1] : min_bound, all_bounds)
    upper_bound = map(x -> x[2] != Inf ? x[2] : max_bound, all_bounds)
    if any(isequal(-Inf), lower_bound)
        @debug "Lower bound made finite: $lower_bound"
    end
    if any(isequal(Inf), upper_bound)
        @debug "Upper bound made finite: $upper_bound"
    end
    return lower_bound, upper_bound
end

# Note: We need to keep both the symbolics vars and the JuMP vars
function add_optim_vars!(optim_model, optim_vars)

    lower_bounds, upper_bounds = get_finite_bounds(optim_vars)
    optim_var_names = map(i->Symbol(optim_vars[i].val.metadata[Symbolics.VariableSource][2], i), 1:length(optim_vars))
    
    jump_vars = @variable(optim_model, [1:length(optim_vars)])

    for i in 1:length(optim_vars)
        set_name(jump_vars[i], String(optim_var_names[i]))
        optim_model[optim_var_names[i]] = jump_vars[i]
    end
    set_lower_bound.(jump_vars, lower_bounds)
    set_upper_bound.(jump_vars, upper_bounds)
    optim_to_jump_dict = OrderedDict(optim_vars[i] => jump_vars[i] for i in 1:length(optim_vars))
    return optim_to_jump_dict
end

# We need to provide:
# 1) right DiscreteMeasure/ProductDiscreteMeasure and the right set of full random variable group the random variable of the constraint belongs to.
# 2) right optim_vars_sub
# Possible other things like dispatch on reduction_algorithm or backend, but for now it is JuMP and WinklerExtremalMeasures.
# We can rewrite it using map_vars_to_group.
# 1D case: 

# random_variable:

# consider a test function:
# f(support_row) -> 
function convert_to_JuMP_constraint!(optim_model, constraint::Union{Equation, Inequality}, discrete_measure::Union{DiscreteMeasure, ProductDiscreteMeasure}, random_variable_group::Union{Num, Vector{Num}}, optim_to_jump_dict)
    @debug "Original constraint: $constraint"
    @debug "Random variable group: $random_variable_group"
    # Note: (args) below will the decision_variable corresponding to each support point (which may be multi-dimension for the dependent group case). WILL THIS WORK?
    expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(random_variable_group .=> args)), discrete_measure)
    reduced_constraint = simplify(constraint, expectation_rule)
    @debug "Symbolics reduced constraint: $reduced_constraint"
    if isa(reduced_constraint, Equation)
        equality_lhs = reduced_constraint.lhs - reduced_constraint.rhs
        jump_constraint_lhs = only(map(identity, substitute(equality_lhs, optim_to_jump_dict)))
        @debug "JuMP constraint: $jump_constraint_lhs == 0.0"
        @constraint(optim_model, jump_constraint_lhs == 0.0)
    elseif isa(reduced_constraint, Inequality)
        @error "Inequality constraints not supported yet"
    else
        @error "Unknown constraint type"
    end
end

function add_weight_constraints!(optim_model, discrete_measure::DiscreteMeasure, optim_to_jump_dict)
    symbolics_constraint = sum(weights(discrete_measure)) ~ 1.0
    @debug "Symbolics weight constraint: $symbolics_constraint"
    symbolics_lhs = symbolics_constraint.lhs - symbolics_constraint.rhs
    jump_weight_lhs = only(map(identity, substitute(symbolics_lhs, optim_to_jump_dict)))
    @debug "JuMP weight constraint: $jump_weight_lhs == 0.0"
    @constraint(optim_model, jump_weight_lhs == 0.0)
    return nothing
end

#= function add_objective!(optim_model, objective, random_variable_group::Union{Num, Vector{Num}}, discrete_measure, optim_to_jump_dict)
    @debug "Objective: $objective"
    expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(random_variable_group .=> args)), discrete_measure)
    reduced_objective = simplify(objective, expectation_rule)
    @debug "Symbolics reduced objective: $reduced_objective"
    #Main._deb_1 = (; reduced_objective, optim_to_jump_dict)
    jump_objective = substitute(reduced_objective ~ 0.0, optim_to_jump_dict)
    @debug "JuMP objective: $(jump_objective.lhs)"
    @objective(optim_model, Min, jump_objective.lhs)
    return nothing
end

function add_objective!(optim_model, objective::SymbolicUtils.BasicSymbolic, random_variable_group::Union{Num, Vector{Num}}, discrete_measure, optim_to_jump_dict)
    @debug "Objective: $objective"
    condition = only(arguments(objective))

#=     jump_bin_indicator_vars = @variable(optim_model, [1:order(discrete_measure)], Bin)
    for i in 1:order(discrete_measure)
        set_name(jump_bin_indicator_vars[i], String()




    expectation_rule = @rule 𝔼(~f) => expectation((args) -> substitute(~f, Dict(random_variable_group .=> args)), discrete_measure)
    reduced_objective = simplify(objective, expectation_rule)
    @debug "Symbolics reduced objective: $reduced_objective"
    #Main._deb_1 = (; reduced_objective, optim_to_jump_dict)
    jump_objective = substitute(reduced_objective ~ 0.0, optim_to_jump_dict)
    @debug "JuMP objective: $(jump_objective.lhs)"
    @objective(optim_model, Min, jump_objective.lhs)
    return nothing =#
end

# This should be sufficient for cases where the objective is a simple expectation of a single random variable.
function process_objective!(optim_model, objective::Num, ouq_sys, discrete_measure_map, optim_to_jump_dict)
    var_to_group_map = map_expression_to_group(objective, ouq_sys.admissible_set.random_variable_map, ensure_singleton=true)
    random_variable_group = ouq_sys.admissible_set.random_variable_map[only(values(var_to_group_map))]
    discrete_measure = discrete_measure_map[only(values(var_to_group_map))]  
    add_objective!(optim_model, objective, random_variable_group, discrete_measure, optim_to_jump_dict)
end

# Probabilistic constraints: Single random variable case.
function process_objective!(optim_model, objective::SymbolicUtils.BasicSymbolic, ouq_sys, discrete_measure_map, optim_to_jump_dict)
    condition = only(arguments(objective))
    var_to_group_map = map_expression_to_group(condition, ouq_sys.admissible_set.random_variable_map, ensure_singleton=true)
    random_variable_group = ouq_sys.admissible_set.random_variable_map[only(values(var_to_group_map))]
    discrete_measure = discrete_measure_map[only(values(var_to_group_map))]  
end =#

# Probabilistic constraints: Multi-random variable case, need to use ProductDiscreteMeasure. This dispatch is ambiguous
#= function process_objective!(optim_model, objective::SymbolicUtils.BasicSymbolic, ouq_sys, discrete_measure_map, optim_to_jump_dict)
    @error "Probabilistic constraints not supported yet"
end =#


function construct_optimization_problem(ouq_sys::OUQSystem, ::JuMPModel)
    optim_model = JuMP.Model()
    (; constraints_map, discrete_measure_map) = ouq_sys.reduction_data
    weight_vars, support_vars = reduce(vcat, weights.(values(discrete_measure_map))), reduce(vcat, support.(values(discrete_measure_map)))
    
    weight_vars_to_jump_dict = add_optim_vars!(optim_model, weight_vars)
    support_vars_to_jump_dict = add_optim_vars!(optim_model, support_vars)

    optim_to_jump_dict = merge(weight_vars_to_jump_dict, support_vars_to_jump_dict)

    for group_name in keys(constraints_map)
        @debug "Adding constraints for $group_name"
        for constraint in constraints_map[group_name]
            convert_to_JuMP_constraint!(optim_model, constraint, discrete_measure_map[group_name], ouq_sys.admissible_set.random_variable_map[group_name], optim_to_jump_dict)
        end
    end
    for group_name in keys(discrete_measure_map)
        @debug "Adding weight constraints for $group_name"
        add_weight_constraints!(optim_model, discrete_measure_map[group_name], optim_to_jump_dict)
    end
    
    objective = ouq_sys.objective
    #process_objective!(optim_model, objective, ouq_sys, discrete_measure_map, optim_to_jump_dict)
       
    return optim_model
end



