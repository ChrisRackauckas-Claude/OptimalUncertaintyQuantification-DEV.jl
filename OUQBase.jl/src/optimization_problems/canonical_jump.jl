function construct_optimization_problem(ouq_sys::OUQSystem{<:Union{ProbabilityObjective,ExpectationObjective},StengerCanonicalMoments}, parammap, ::JuMPLang; kwargs...)
    oracle_or_symbolic = Symbolic()
    if !isa(parammap, SciMLBase.NullParameters)
        error("Parameter map not supported for JuMPLang")
    end
    optim_model = JuMP.Model()
    _discrete_measure_map = discrete_measure_map(ouq_sys, ouq_sys.reduction_data, oracle_or_symbolic)
    _symbolic_decision_vars = extract_decision_vars(_discrete_measure_map)
    optim_to_jump_dict = add_optim_vars!(optim_model, _symbolic_decision_vars)

    # Use the Winkler methods: 
    (; expression_domain_measure, reduced_objective) = convert_objective!(optim_model, ouq_sys, ouq_sys.objective, oracle_or_symbolic, optim_to_jump_dict)
    debug_info = Dict(:expression_domain_measure => expression_domain_measure,
        :reduced_objective => reduced_objective,
        :decision_vars => _symbolic_decision_vars,
        :_discrete_measure_map => _discrete_measure_map
    )
    return optim_model, debug_info
end
