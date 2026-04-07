# OUQDiffEq interface: extends OUQBase.construct_optimization_problem for ODE models
# using ReachabilityAnalysis/TaylorModels to propagate uncertainty through ODEs.
#
# Restrictions:
# 1. Only single time slice allowed (extracted from EvalAt in the objective).
# 2. Only initial conditions can be uncertain. The mapping is specified in metadata[:u0_map].
# 3. The model must be an ODESystem and remain so after structural simplification.
# 4. metadata must provide: :timespan, :u0_map

"""
    extract_timeslice(expr, ordered_unknowns)

Walk the symbolic expression tree to find state variables evaluated at a numeric time
(produced by `EvalAt(t)(var)` which Symbolics represents as `var(t)`).
Returns the timeslice value.
"""
function extract_timeslice(expr, ordered_unknowns)
    unknown_ops = Set(SymbolicUtils.operation(Symbolics.unwrap(u)) for u in ordered_unknowns)
    timeslices = Float64[]

    function walk(node)
        node = node isa Num ? Symbolics.unwrap(node) : node
        if node isa Number
            return
        end
        if SymbolicUtils.iscall(node)
            op = SymbolicUtils.operation(node)
            args = SymbolicUtils.arguments(node)
            if op in unknown_ops && length(args) == 1 && args[1] isa Number
                push!(timeslices, Float64(args[1]))
            end
            for arg in args
                walk(arg)
            end
        end
    end

    # Inequality has .lhs and .rhs, not a standard symbolic call
    if expr isa Symbolics.Inequality
        walk(expr.lhs)
        walk(expr.rhs)
    else
        walk(expr)
    end

    @assert !isempty(timeslices) "No EvalAt timeslice found in expression. Ensure the objective uses EvalAt(t)(var)."
    @assert all(t -> t == timeslices[1], timeslices) "Multiple different timeslices found: $timeslices. Only a single timeslice is supported."
    return timeslices[1]
end


function get_model_prob(ouq_sys, model::ODESystem)
    ssys = structural_simplify(model)
    rand_vars = values(ouq_sys.admissible_set.random_variable_map)
    rand_var_bounds = ModelingToolkit.getbounds.(rand_vars)
    rand_var_defaults = Dict(r => 0.5 * (rand_var_bounds[i][1] + rand_var_bounds[i][2]) for (i, r) in enumerate(rand_vars))
    u0_map_subbed = Dict(var => rand_var_defaults[rand_var] for (var, rand_var) in ouq_sys.metadata[:u0_map])
    ODEProblem(ssys, u0_map_subbed, ouq_sys.metadata[:timespan])
end

"""
    map_unknowns_to_reach_sol(ouq_sys, model::ODESystem, timeslice)

Build a reachability problem from the ODESystem, solve it, and evaluate the reach set
at the given `timeslice`. Returns (reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high).
`timeslice` is extracted from the EvalAt expression in the objective.
"""
function map_unknowns_to_reach_sol(ouq_sys, model::ODESystem, timeslice; range_bounding_alg)
    model_prob = get_model_prob(ouq_sys, model)

    function prob_f_iip!(dx, x, p, t)
        model_prob.f.f.f_iip(dx, x, p, t)
        return dx
    end

    # Note: Both ordered unknowns and rand_vars are ordered but this order may not be the same.
    # We always need to use the ouq_sys.metadata[:u0_map] for this
    ordered_unknowns = unknowns(model_prob.f.sys)
    # TODO: Deal with the case where some of the u0s are not random variables?
    var_u0_bounds = Dict(var => ModelingToolkit.getbounds(rand_var) for (var, rand_var) in ouq_sys.metadata[:u0_map])

    low = [var_u0_bounds[ordered_unknowns[i]][1] for i in 1:length(ordered_unknowns)]
    high = [var_u0_bounds[ordered_unknowns[i]][2] for i in 1:length(ordered_unknowns)]
    _dim = length(model_prob.u0)

    dom_orig = Hyperrectangle(; low, high)  #define from LazySets.jl
    # Construct BlackBoxContinuousSystem directly instead of @system macro,
    # because the macro requires a literal dim and _dim is computed at runtime.
    sys = MathematicalSystems.BlackBoxContinuousSystem(prob_f_iip!, _dim)
    prob = IVP(sys, dom_orig)

    # Solve for flowmap
    reach_sol = solve(prob; T = ouq_sys.metadata[:timespan][2], alg = range_bounding_alg, params = model_prob.p);
    reach_sol_normalized_t = evaluate(reach_sol(timeslice), timeslice)
    unknowns_to_reach_sol_dict = OrderedDict(ordered_unknowns .=> reach_sol_normalized_t)
    return reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high
end


# Extends OUQBase.construct_optimization_problem for ODE models with reachability analysis.
# This method dispatches when ouq_sys has an ODESystem model and uses StengerCanonicalMoments + Oracle.
# Signature matches OUQBase's 4-arg calling convention so OUQProblem(ouq_sys, OptimizationModel(), Oracle()) works.
# Dispatch on M <: ODESystem so this method is selected only for ODE models,
# while OUQBase's method (unconstrained M) handles the non-ODE case.
function OUQBase.construct_optimization_problem(
    ouq_sys::OUQSystem{<:Union{ProbabilityObjective, ExpectationObjective}, StengerCanonicalMoments, <:Any, <:ODESystem},
    parammap, ::OptimizationModel, ::Oracle;
    adtype::AbstractADType = SciMLBase.NoAD(),
    range_bounding_alg = TMJets(abstol=1e-10, orderT=6, orderQ=2),
    sense::Symbol = :Minimize,
    kwargs...)

    _raw_moments_map = raw_moments_map(ouq_sys)
    _p_free_map = p_free_map(ouq_sys)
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
    model_prob = get_model_prob(ouq_sys, ouq_sys.model)
    ordered_unknowns = unknowns(model_prob.f.sys)
    timeslice = extract_timeslice(obj_expression_in_terms_of_states, ordered_unknowns)

    reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high = map_unknowns_to_reach_sol(ouq_sys, ouq_sys.model, timeslice; range_bounding_alg)

    group_names = keys(_raw_moments_map)
    constituent_random_variables = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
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
    debug_info = Dict{Symbol, Any}(
        :objective_f => objective_f,
        :decision_vars => _p_frees_vec,
        :decision_vars_cand => _p_frees_cand,
        :parammap => parammap,
        :obj_expression => obj_expression_in_terms_of_states,
        :timeslice => timeslice,
    )
    return opt_prob, debug_info
end
