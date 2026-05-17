# Oracle: 
function construct_optimization_problem(
    ouq_sys::OUQSystem{<:ProbabilityObjective,WinklerExtremalMeasures},
    parammap,
    ::OptimizationLang{Symbolic};
    kwargs...,
)
    oracle_or_symbolic = Symbolic()
    @debug "Objective: $objective.objective"
    objective = ouq_sys.objective
    probability_obj = objective._obj
    if !(SymbolicUtils.iscall(probability_obj) &&
         SymbolicUtils.operation(probability_obj) isa ℙ_)
        error("Expected a top-level probability objective of the form ℙ(condition).")
    end
    condition = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(probability_obj)))
    _discrete_measure_map =
        discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
    group_names, constituent_random_variables, expression_domain_measure =
        process_expression(
            condition,
            ouq_sys,
            _discrete_measure_map,
            oracle_or_symbolic;
            ensure_singleton = false,
            ensure_all = true,
        )

    ## In the exact case, we are using the Symbolic.evaluate function 
    # TODO: Dispatch on Probability Function approximation here. 
    reduced_objective = expectation(
        (single_support) -> Symbolics.evaluate(
            substitute(
                condition,
                Dict(constituent_random_variables .=> single_support);
                filterer=ouq_substitute_filter,
            ),
            Dict(),
        ),
        expression_domain_measure,
    )
    @debug "Symbolics reduced objective: $reduced_objective"

    # Constraints: 
    _constraints_map = constraints_map(ouq_sys)
    _reduced_constraints = Equation[] # Currently only equalities. Should extend to Inequalities trivially in symbolics, but JuMP requires more work. 
    for group_name in keys(_constraints_map)
        @debug "Adding constraints for $group_name"
        for constraint in _constraints_map[group_name]
            push!(
                _reduced_constraints,
                get_reduced_symbolic_constraint(
                    constraint,
                    _discrete_measure_map[group_name],
                    ouq_sys.admissible_set.random_variable_map[group_name],
                ),
            )
        end
    end

    # Weights constraints: 
    _weight_constraints = Equation[]
    for group_name in keys(_discrete_measure_map)
        @debug "Adding weight constraints for $group_name"
        push!(_weight_constraints, sum(weights(_discrete_measure_map[group_name])) ~ 1.0)
    end

    all_constraints = vcat(_reduced_constraints, _weight_constraints)

    _symbolic_decision_vars = extract_decision_vars(_discrete_measure_map)

    @named opt_sys = OptimizationSystem(
        reduced_objective,
        _symbolic_decision_vars,
        ouq_sys.parameters;
        constraints = all_constraints,
    )
    sys = mtkcompile(opt_sys)
    u0_map = map(unknowns(sys)) do v
        lb, ub = ModelingToolkit.getbounds(v)
        v => 0.5 * (lb + ub)
    end
    # MTK v10+: OptimizationProblem(sys, u0, NullParameters) is deprecated; use 2-arg form when no params.
    if isa(parammap, SciMLBase.NullParameters)
        opt_prob = OptimizationProblem(
            sys,
            u0_map;
            cons_j = true,
            cons_h = true,
            grad = true,
            hess = true,
            kwargs...,
        )
    else
        opt_prob = OptimizationProblem(
            sys,
            u0_map,
            parammap;
            cons_j = true,
            cons_h = true,
            grad = true,
            hess = true,
            kwargs...,
        )
    end

    debug_info = Dict(
        :expression_domain_measure => expression_domain_measure,
        :reduced_objective => reduced_objective,
        :decision_vars => _symbolic_decision_vars,
        :_discrete_measure_map => _discrete_measure_map,
    )
    return opt_prob, debug_info
end
