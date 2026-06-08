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



"""
    map_unknowns_to_reach_sol(ouq_sys, model::OUQIVPModel, timeslice)

Build a reachability problem from the IVP system, solve it, and evaluate the reach set
at the given `timeslice`. Returns (reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high).
`timeslice` is extracted from the EvalAt expression in the objective.
"""
function map_unknowns_to_reach_sol(ouq_sys, model::OUQIVPModel, timeslice)
    return map_unknowns_to_reach_sol(ouq_sys, model, model.flowmap_alg, timeslice)
end

function map_unknowns_to_reach_sol(
    ouq_sys,
    model::OUQIVPModel,
    flowmap_alg::ReachabilityFlowmapAlgorithm,
    timeslice,
)
    model_prob = get_model_prob(ouq_sys, model)

    function prob_f_iip!(dx, x, p, t)
        model_prob.f.f.f_iip(dx, x, p, t)
        return dx
    end

    # Note: Both ordered unknowns and rand_vars are ordered but this order may not be the same.
    # We always need to use the model.u0map for this.
    ordered_unknowns = unknowns(model_prob.f.sys)
    # TODO: Deal with the case where some of the u0s are not random variables?
    var_u0_bounds = Dict(var => _ivp_initial_bounds(initial_value) for (var, initial_value) in model.u0map)

    low = [var_u0_bounds[ordered_unknowns[i]][1] for i in 1:length(ordered_unknowns)]
    high = [var_u0_bounds[ordered_unknowns[i]][2] for i in 1:length(ordered_unknowns)]
    _dim = length(model_prob.u0)

    dom_orig = Hyperrectangle(; low, high)  #define from LazySets.jl
    # Construct BlackBoxContinuousSystem directly instead of @system macro,
    # because the macro requires a literal dim and _dim is computed at runtime.
    sys = MathematicalSystems.BlackBoxContinuousSystem(prob_f_iip!, _dim)
    prob = IVP(sys, dom_orig)

    # Solve for an enclosure of the flow map using the configured algorithm.
    reach_sol = solve(prob; T = model.problem.tspan[2], alg = flowmap_alg.alg, params = model_prob.p);
    reach_sol_normalized_t = evaluate(reach_sol(timeslice), timeslice)
    unknowns_to_reach_sol_dict = OrderedDict(ordered_unknowns .=> reach_sol_normalized_t)
    return reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high
end

function map_unknowns_to_reach_sol(
    ouq_sys,
    model::OUQIVPModel,
    flowmap_alg::PointwiseSolveFlowmapAlgorithm,
    timeslice,
)
    throw(ArgumentError("PointwiseSolveFlowmapAlgorithm is part of the OUQIVPModel interface, but its optimisation path is not implemented yet."))
end

function construct_optimization_problem(
    ouq_sys,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::OUQIVPModel;
    adtype::AbstractADType = SciMLBase.NoAD(),
    kwargs...,
)
    decision_vars = reduction_data.decision_vars
    reduced_objective = reduce_compound_objective(ouq_sys)
    parameters = ouq_sys.parameters
    parameter_defaults =
        parameters isa SciMLBase.NullParameters ? Dict() :
        Dict(parameter => ModelingToolkit.getdefault(parameter) for parameter in parameters)

    objective_f = if parameters isa SciMLBase.NullParameters
        objective_eval = Symbolics.build_function(
            reduced_objective,
            decision_vars;
            expression = Val(false),
        )

        (candidate, ps) -> objective_eval(candidate)
    else
        objective_eval = Symbolics.build_function(
            reduced_objective,
            decision_vars,
            parameters;
            expression = Val(false),
        )

        function (candidate, ps)
            parameter_map = merge(parameter_defaults, anydict(ps))
            parameter_values = [parameter_map[parameter] for parameter in parameters]
            return objective_eval(candidate, parameter_values)
        end
    end

    decision_var_bounds = ModelingToolkit.getbounds.(decision_vars)
    lb = first.(decision_var_bounds)
    ub = last.(decision_var_bounds)
    u0 = 0.5 .* (lb .+ ub)

    opt_f = OptimizationFunction(objective_f, adtype)
    opt_prob = OptimizationProblem(opt_f, u0, parammap; lb, ub, kwargs...)
    debug_info = (
        objective_f = objective_f,
        objective = reduced_objective,
        decision_vars_cand = u0,
        parameter_defaults = parameter_defaults,
    )
    return opt_prob, debug_info
end
