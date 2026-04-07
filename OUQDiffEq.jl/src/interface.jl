using TaylorModels
using ReachabilityAnalysis
using LazySets

const RA = ReachabilityAnalysis


function get_model_prob(ouq_sys, model::ODESystem)
    ssys = structural_simplify(model)
    rand_vars = values(ouq_sys.admissible_set.random_variable_map)
    rand_var_bounds = ModelingToolkit.getbounds.(rand_vars)
    rand_var_defaults = Dict(r => 0.5 * (rand_var_bounds[i][1] + rand_var_bounds[i][2]) for (i, r) in enumerate(rand_vars))
    u0_map_subbed = Dict(var => rand_var_defaults[rand_var] for (var, rand_var) in ouq_sys.metadata[:u0_map])
    ODEProblem(ssys, u0_map_subbed, ouq_sys.metadata[:timespan])
end

function map_unknowns_to_reach_sol(ouq_sys, model::ODESystem)
    model_prob = get_model_prob(ouq_sys, model)
    
    # Closure to taylorize 
#=     @taylorize function prob_f_iip!(dx, x, p, t)
        model_prob.f.f.f_iip(dx, x, p, t)
        return dx
    end =#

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
    sys = @system(x' = prob_f_iip!(x), dim:_dim) # TODO: params here 
    prob = IVP(sys, dom_orig)
    
    # Solve for flowmap
    reach_sol = solve(prob; T = ouq_sys.metadata[:timespan][2], alg = range_bounding_alg, params = model_prob.p);
    reach_sol_normalized_t = evaluate(reach_sol(ouq_sys.metadata[:timeslice]), ouq_sys.metadata[:timeslice])
    unknowns_to_reach_sol_dict = OrderedDict(ordered_unknowns .=> reach_sol_normalized_t)
    return reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high
end


# TODO: Need an ergonomic way to specify a timeslice. For now, just putting it in ODESystem
# Restrictions: 
# 1. Only single time slice allowed.
# 2. Only initial conditions can be uncertain. All initial conditions are random variables. The mapping is specified in metadata.u0_map.
# The reason for this is we currently only support use of the IVP method of ReachabilityAnalysis.jl/TaylorModels.jl. 
# 3. The model must be an ODESystem and still be an ODESystem after structural simplification. 
# 4. Metadata should provide the following: 1) timeslice 2) timespan 3) u0_map
function construct_optimization_problem(ouq_sys::OUQSystem{<:Union{ProbabilityObjective, ExpectationObjective}, StengerCanonicalMoments}, model::ODESystem, sense, parammap, ::OptimizationModel, ::Oracle; adtype::AbstractADType = SciMLBase.NoAD(), kwargs...)
    sense = senses_to_optim_senses[sense]
    reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high = map_unknowns_to_reach_sol(ouq_sys, ouq_sys.model)
    # Possible test: Test that the ODE Solution is within the reach set. 

    # Ignore parameters for now: 
    _raw_moments_map = raw_moments_map(ouq_sys)
    _p_free_map = p_free_map(ouq_sys)
    _p_frees_vec = reduce(vcat, values(_p_free_map))
    _p_frees_cand = fill(0.5, length(_p_frees_vec))

    paramsdefs_map = Dict(k => ModelingToolkit.getdefault(k) for k in anydict(ouq_sys.parameters))
    parammap = merge(paramsdefs_map, anydict(parammap))

    if isa(ouq_sys.objective, ProbabilityObjective)
        extract_condition_rule = @rule ℙ(~condition) => ~condition
        condition = substitute(simplify(ouq_sys.objective._obj; rewriter = extract_condition_rule), parammap)  
        #condition = simplify(ouq_sys.objective._obj; rewriter = extract_condition_rule)
        obj_expression_in_terms_of_states = condition # See note above
    elseif isa(ouq_sys.objective, ExpectationObjective)
        obj_expression_in_terms_of_states = substitute(ouq_sys.objective._obj, parammap)
        #obj_expression_in_terms_of_states = ouq_sys.objective._obj
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    # TODO: 
    # 1. Get the states, # No, not correct, the objective state can depend on all random var u0s  
    # 2. Get the random variables from the states using the u0_map. 

    #group_names = get_ordered_group_names(obj_expression, ouq_sys; ensure_singleton = false, ensure_all = true)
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
    if all(x -> x == group_num_decision_vars[1], group_num_decision_vars) # All groups have the same number of constraints and decision variables, formulate a matrix
        partition = (p_frees_cand) -> transpose(reshape(p_frees_cand, group_num_decision_vars[1], length(group_num_decision_vars)))
    else
        error("This is most likely implemented incorrectly")
        partition = (p_frees_cand) -> [view(p_frees_cand, 1:cumsum(group_num_decision_vars)[i]) for i in 1:length(group_num_decision_vars)] # else, formulate a vector of vectors
        @warn "Not well tested"
    end

    transform_functors_vec = map(DiscreteMeasureTransform1, values(_raw_moments_map))

    # Now this is where we evaluate the reach set: 
    #_partitioned_p_frees = partition(_p_frees_cand)
    #_partitioned_p_check = partition(_p_frees_vec)
    #_discrete_measure_vec = [f(row) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
    #_joint_law_pdm = induced_discrete_measure_func(_discrete_measure_vec)

    normalize(x; dom) = (x .- RA.center(dom)) ./ (RA.radius_hyperrectangle(dom) .+ 1e-4)

    isa(ouq_sys.objective, ExpectationObjective) && error("Not implemented yet")

    # ouq_obj_f takes in one support of the joint law product discrete measure, and evaluates to true if the support is in the event set.  
    # Closure that evaluates the unknowns: 
    # Closure captures: dom_orig, unknowns_to_reach_sol_dict
    # Also note: The timeslice of the `obj_expression_in_terms_of_states` and that attained in `unknowns_to_reach_sol_dict` must be the same. 
    # TODO: Make this general to any time slice. 
    function ouq_obj_indicator_f(rand_var_vec)
        #Main._deb_2 = rand_var_vec
        _rand_var_vec_norm = normalize(rand_var_vec; dom = dom_orig) # normalize to [-1, 1]^n 
        #show _rand_var_vec_norm
        # TODO: Taking inf may depend on the direction of the inequality. 
        # Get the reachability expression at particular time slice and evaluate the normalized rand_var_vec. 
        #if _rand_var_vec_norm in dom_orig # Avoids iscontained error in TaylorModels.jl
            _unknowns_eval_dict = Dict(k => inf(v(_rand_var_vec_norm)) for (k, v) in unknowns_to_reach_sol_dict)
            #@show _unknowns_eval_dict
            Symbolics.evaluate(obj_expression_in_terms_of_states, _unknowns_eval_dict)
    # else
        #    @info "Out of bounds"
        #   return 0.0 # This will eventually depend on the sense of the objective.
    #end
    end



    # TODO: OptimizationBBO is hard coded to minimization problems. Fix bug and then remove -1.0. 

    # Closure passed to the OptimizationFunction constructor. 
    # 1. Get the p_frees_cand from optimizer 
    # 2. Partition into matrix row-wise for each random variable 
    # 3. Evaluate the vector of discrete measures. Each row corresponds to a random variable. 
    # 4. Evaluate the corresponding product discrete measure which is the joint law. 
    function objective_f(p_frees_cand, ps)
        #@show p_frees_cand
        _partitioned_p_frees = partition(p_frees_cand)
        _discrete_measure_vec = [f(row) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
        _joint_law_pdm = induced_discrete_measure_func(_discrete_measure_vec)
        #Main._deb_1 = _joint_law_pdm
        -1.0*expectation(ouq_obj_indicator_f, _joint_law_pdm)
    end

    opt_f = OptimizationFunction(objective_f, adtype; kwargs...)
    opt_prob = OptimizationProblem(opt_f, _p_frees_cand, parammap; lb = zeros(total_num_decision_vars), ub = ones(total_num_decision_vars), kwargs...)#, sense, kwargs...)
    debug_info = Dict{Symbol, Any}(
        :objective_f => objective_f, 
        :decision_vars => _p_frees_vec,
        :decision_vars_cand => _p_frees_cand,
        :parammap => parammap, 
        :obj_expression => obj_expression_in_terms_of_states
    )
end