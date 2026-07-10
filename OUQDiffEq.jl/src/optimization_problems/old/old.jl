
# Extends OUQBase.construct_optimization_problem for IVP models with an
# explicit flowmap algorithm object. This method follows OUQBase's current five-argument
# internal dispatch path so callers can use OUQProblem(ouq_sys, OptimizationLang(Oracle())).
function OUQBase.construct_optimization_problem(
    ouq_sys::OUQSystem,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::OUQIVPModel;
    adtype::AbstractADType = SciMLBase.NoAD(),
    sense::Symbol = :Minimize,
    kwargs...)

    _raw_moments_map = OrderedDict(
        group_name => OUQBase.get_raw_moment_sequence(
            reduction_data.constraints_map[group_name],
            ouq_sys.random_variable_map[group_name],
        )
        for group_name in keys(reduction_data.constraints_map)
    )
    _p_free_map = reduction_data.decision_vars_map
    _p_frees_vec = reduce(vcat, values(_p_free_map))
    _p_frees_cand = fill(0.5, length(_p_frees_vec))

    paramsdefs_map = Dict(k => ModelingToolkit.getdefault(k) for k in anydict(ouq_sys.parameters))
    parammap = merge(paramsdefs_map, anydict(parammap))

    if isa(ouq_sys.objective, ProbabilityObjective)
        extract_condition_rule = @rule ℙ(~condition) => ~condition
        condition = substitute(simplify(ouq_sys.objective._obj; rewriter = extract_condition_rule), parammap)
        obj_expression_in_terms_of_states = condition # Contains EvalAt-produced terms like y(2.5)
    elseif isa(ouq_sys.objective, ExpectationObjective)
        obj_expression_in_terms_of_states = substitute(ouq_sys.objective._obj, parammap)
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    # Extract timeslice from EvalAt in the objective, then solve reachability at that time
    # We need ordered_unknowns to identify which symbolic functions are state variables.
    # get_model_prob builds the simplified ODE; its unknowns tell us the state variable symbols.
    model_prob = get_model_prob(ouq_sys, model)
    ordered_unknowns = unknowns(model_prob.f.sys)
    timeslice = extract_timeslice(obj_expression_in_terms_of_states, ordered_unknowns)

    reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high = map_unknowns_to_reach_sol(ouq_sys, model, timeslice)

    group_names = keys(_raw_moments_map)
    constituent_random_variables = reduce(vcat, ouq_sys.random_variable_map[group_name] for group_name in group_names; init = Num[])
    num_groups = length(group_names)
    num_groups == length(keys(_raw_moments_map)) || error("Objective is not composed of every independent random variable group.")

    if num_groups == 1
        induced_discrete_measure_func = (discrete_measure_vec) -> discrete_measure_vec[1]
    else
        induced_discrete_measure_func = (discrete_measure_vec) -> ProductDiscreteMeasure([discrete_measure_vec[i] for i in 1:num_groups])
    end

    group_num_decision_vars = map(length, values(_p_free_map))
    total_num_decision_vars = sum(group_num_decision_vars)
    if all(x -> x == group_num_decision_vars[1], group_num_decision_vars) # All groups have the same number of decision variables
        partition = (p_frees_cand) -> transpose(reshape(p_frees_cand, group_num_decision_vars[1], length(group_num_decision_vars)))
    else
        error("This is most likely implemented incorrectly")
        partition = (p_frees_cand) -> [view(p_frees_cand, 1:cumsum(group_num_decision_vars)[i]) for i in 1:length(group_num_decision_vars)]
        @warn "Not well tested"
    end

    transform_functors_vec = map(DiscreteMeasureTransform1, values(_raw_moments_map))

    normalize(x; dom) = (x .- RA.center(dom)) ./ (RA.radius_hyperrectangle(dom) .+ 1e-4)

    isa(ouq_sys.objective, ExpectationObjective) && error("ExpectationObjective not implemented yet for ODE models")

    # ouq_obj_indicator_f takes one support of the joint law product discrete measure,
    # and evaluates to true/false (via the inequality) if the support is in the event set.
    # The eval dict keys use y(timeslice) to match the EvalAt-produced expression y(2.5).
    function ouq_obj_indicator_f(rand_var_vec)
        _rand_var_vec_norm = normalize(rand_var_vec; dom = dom_orig) # normalize to [-1, 1]^n
        # Build eval dict: map y(timeslice) => numeric value from reach set
        # The expression contains y(2.5) (from EvalAt), so keys must be y(2.5) not y(t).
        _unknowns_eval_dict = Dict(
            Symbolics.wrap(SymbolicUtils.operation(Symbolics.unwrap(k))(timeslice)) => inf(v(_rand_var_vec_norm))
            for (k, v) in unknowns_to_reach_sol_dict
        )
        Symbolics.evaluate(obj_expression_in_terms_of_states, _unknowns_eval_dict)
    end

    # TODO: OptimizationBBO is hard coded to minimization problems. Fix bug and then remove -1.0.
    function objective_f(p_frees_cand, ps)
        _partitioned_p_frees = partition(p_frees_cand)
        _discrete_measure_vec = [f(row) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
        _joint_law_pdm = induced_discrete_measure_func(_discrete_measure_vec)
        -1.0*expectation(ouq_obj_indicator_f, _joint_law_pdm)
    end

    opt_f = OptimizationFunction(objective_f, adtype; kwargs...)
    opt_prob = OptimizationProblem(opt_f, _p_frees_cand, parammap; lb = zeros(total_num_decision_vars), ub = ones(total_num_decision_vars), kwargs...)
    debug_info = (
        objective_f = objective_f,
        decision_vars = _p_frees_vec,
        decision_vars_cand = _p_frees_cand,
        parammap = parammap,
        obj_expression = obj_expression_in_terms_of_states,
        timeslice = timeslice,
        flowmap_alg = model.flowmap_alg,
    )
    return opt_prob, debug_info
end