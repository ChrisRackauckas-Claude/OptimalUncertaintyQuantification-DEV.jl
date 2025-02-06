import Base.Iterators: flatten

function convert_inequality_to_jump_leq_lhs(ineq::Inequality; complement = false, tol = 1e-10)   
    if ineq.relational_op == Symbolics.leq
        jump_leq_lhs = complement ? ineq.rhs - ineq.lhs + tol : ineq.lhs - ineq.rhs
    elseif ineq.relational_op == Symbolics.geq
        jump_leq_lhs = complement ? ineq.lhs - ineq.rhs - tol : ineq.rhs - ineq.lhs
    else
        error("Unsupported inequality: $ineq")
    end
    return jump_leq_lhs
end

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
    optim_var_names = nameof.(optim_vars)
    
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
# Possible other things like dispatch on reduction_algorithm or backen d, but for now it is JuMP and WinklerExtremalMeasures.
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

function convert_objective!(optim_model, ouq_sys, optim_to_jump_dict)
    if isa(ouq_sys.objective, BasicSymbolic) && ouq_sys.objective.f isa ℙ_ # probabilistic objective
        # Currently we only allow one inequality constraint on the probability. TODO: Set constraints e.g., Turret would require two inequalities. 
        # Two inequalities would just mean two more constraints per support point (one satisfying and one not satisfying the condition)
        condition = only(arguments(ouq_sys.objective))
        @debug "Probability condition: $condition"

        group_names = get_group_names(condition, ouq_sys; ensure_singleton = false)
        random_variable_group = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
        group_name = Symbol(group_names...)
        support_to_symbolic_on_var_dict = OrderedDict()
        #support_to_jump_binary_dict = OrderedDict()
        @debug "Group names: $group_names"
        @debug "Random variable group: $random_variable_group"
        if length(group_names) == 1 # condition is composed of a single random variable
            discrete_measure = discrete_measure_map(ouq_sys)[group_name]
        else # condition is composed of multiple random variables
            discrete_measure = ProductDiscreteMeasure([discrete_measure_map(ouq_sys)[_group_name] for _group_name in group_names])        
        end

        # Function takes: condition, random_variable_group, discrete_measure, optim_to_jump_dict, optim_model, group_name from lexical scope
        # This function adds one indicator constraint for support point i corresponding to indicator variable jump_on_var
        # It needs to be called twice for each support point, once for the on constraint and once for the off constraint
        function add_indicator_constraint_for_support!(i, jump_on_var, jump_on_var_name; off_constraint = false)
            cons_var_name = off_constraint ? :_off : :_on
        
            # Having a random_variable_group as Vector{Num} works perfectly
            symbolic_constraint = substitute(condition, Dict(random_variable_group .=> support(discrete_measure)[i]))
            jump_constraint_lhs = only(map(identity, substitute(convert_inequality_to_jump_leq_lhs(symbolic_constraint, complement = off_constraint), optim_to_jump_dict)))
            
            # Issue is that the indicator constraint has to be linear! 
            jump_constraint_lhs_var = @variable(optim_model)
            jump_constraint_lhs_var_name = Symbol(:in_con, group_name, i, cons_var_name)
            set_name(jump_constraint_lhs_var, String(jump_constraint_lhs_var_name))
            optim_model[jump_constraint_lhs_var_name] = jump_constraint_lhs_var
        
            @constraint(optim_model, jump_constraint_lhs_var == jump_constraint_lhs)
        
            @debug "Jump $(cons_var_name) constraint for $(jump_on_var_name) : $jump_constraint_lhs <= 0.0"
            if off_constraint
                @constraint(optim_model, !jump_on_var --> {jump_constraint_lhs_var <= 0.0})
            else
                @constraint(optim_model, jump_on_var --> {jump_constraint_lhs_var <= 0.0})
            end
        end

        @debug "$(ndims(discrete_measure)) dimensional discrete measure with $(order(discrete_measure)) support points"
        for i in 1:order(discrete_measure)
            # TODO: symbolic_on_var may not be necessary, can directly substitute to JuMP.
            symbolic_on_var_name = Symbol(:on_var, i)
            symbolic_on_var = only(Symbolics.@variables $(symbolic_on_var_name))
            jump_on_var = @variable(optim_model, binary = true)
            #var_name = Symbol(:x, group_name, i, :_on)
            var_name = Symbol(:on, i)
            set_name(jump_on_var, String(var_name)) # Binary indicator variable: 1 if support point i satisified probability condition
            optim_model[var_name] = jump_on_var
            
            #support_to_jump_binary_dict[substitute(support(discrete_measure)[i], optim_to_jump_dict)] = jump_on_var
            
            add_indicator_constraint_for_support!(i, jump_on_var, var_name)
            add_indicator_constraint_for_support!(i, jump_on_var, var_name; off_constraint = true)            

           #= This is an incorrect buggy way to do it: 
           Consider 9 support points: 
            x = Num[x_Q[1], x_Kₛ[1]] # on1 . Pieces like x_Q[1] are repeated so cannot be used. 
            x = Num[x_Q[2], x_Kₛ[1]] # on2
            x = Num[x_Q[3], x_Kₛ[1]] # on3
            x = Num[x_Q[1], x_Kₛ[2]] # on4
            x = Num[x_Q[2], x_Kₛ[2]] # on5
            x = Num[x_Q[3], x_Kₛ[2]] # on6
            x = Num[x_Q[1], x_Kₛ[3]] # on7
            x = Num[x_Q[2], x_Kₛ[3]] # on8
            x = Num[x_Q[3], x_Kₛ[3]] # on9
            =#
    
            support_to_symbolic_on_var_dict[support(discrete_measure)[i]] = symbolic_on_var
            optim_to_jump_dict[symbolic_on_var] = jump_on_var
        end

        # [UPDATE: No use a closure.] First substitute in the support points then replace them with the jump decision variables.

        # expectation((support_point_1) -> on1)
        # expectation((support_point_2) -> on2)
        probability_rule = @rule ℙ(~condition) => expectation((single_support)-> support_to_symbolic_on_var_dict[single_support], discrete_measure)
        reduced_objective = simplify(ouq_sys.objective, probability_rule)
        
        @debug "Symbolics reduced objective: $reduced_objective"
        jump_objective = substitute(reduced_objective ~ 0.0, optim_to_jump_dict)
        
        @debug "JuMP objective: $(jump_objective.lhs)"
        @objective(optim_model, Min, jump_objective.lhs)

    else # Expectation objective, with one or more random variables
        @debug "Objective: $ouq_sys.objective"
        group_names = get_group_names(ouq_sys.objective, ouq_sys; ensure_singleton = false)
        random_variable_group = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
        group_name = Symbol(group_names...)
        @debug "Group names: $group_names"
        @debug "Random variable group: $random_variable_group"
        
        if length(group_names) == 1 # Single random variable
            discrete_measure = discrete_measure_map(ouq_sys)[group_name]
        else # Multiple random variables
            discrete_measure = ProductDiscreteMeasure([discrete_measure_map(ouq_sys)[_group_name] for _group_name in group_names])
            @warn "Multiple random variables not well tested yet"
        end        
            expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(random_variable_group .=> single_support)), discrete_measure)
            reduced_objective = simplify(ouq_sys.objective, expectation_rule)
            @debug "Symbolics reduced objective: $reduced_objective"
            jump_objective = substitute(reduced_objective ~ 0.0, optim_to_jump_dict)
            @debug "JuMP objective: $(jump_objective.lhs)"
            @objective(optim_model, Min, jump_objective.lhs)
    end
    return nothing
end


function construct_optimization_problem(ouq_sys::OUQSystem, ::JuMPModel)
    optim_model = JuMP.Model()
    (; constraints_map, discrete_measure_map) = ouq_sys.reduction_data
    # We want flat vectors even in multidimensional DM cases: 
    # This may fail if you have a product measure of discrete measures of multiple random varaibles.
    weight_vars, support_vars = collect(flatten(flatten(weights.(values(discrete_measure_map))))), collect(flatten(flatten(support.(values(discrete_measure_map)))))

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
    
    convert_objective!(optim_model, ouq_sys, optim_to_jump_dict)
       
    return optim_model
end



