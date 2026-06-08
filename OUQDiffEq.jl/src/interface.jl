# OUQDiffEq interface: extends OUQBase.construct_optimization_problem for IVP
# models using an explicit flowmap strategy instead of untyped metadata.
#
# Restrictions:
# 1. Only single time slice allowed (extracted from EvalAt in the objective).
# 2. Only initial conditions can be uncertain. The mapping is specified in OUQIVPModel.u0map.
# 3. OUQIVPModel.system must be an ODESystem and remain so after MTK compilation.

"""
    AbstractOUQFlowmap

Marker type for strategies that evaluate or enclose the IVP flow map
`u0 -> u(t)`. The flow map is part of the dynamic OUQ model interface because
the objective is written over evolved observables rather than directly over
the primitive random variables.
"""
abstract type AbstractOUQFlowmap end

"""
    ReachabilityFlowmap(alg)

Flowmap strategy that encloses the IVP solution map with a reachability
algorithm such as `TMJets`. This replaces the old loose
`metadata[:range_bounding_alg]`-style coupling with an explicit object stored
on `OUQIVPModel`.
"""
struct ReachabilityFlowmap{A} <: AbstractOUQFlowmap
    "Reachability algorithm used to enclose `u0 -> u(t)`."
    alg::A
end

"""
    PointwiseSolveFlowmap(alg; kwargs...)

Flowmap strategy reserved for evaluating `u0 -> sol(t)` by solving an ODE for
each candidate initial condition. The type is part of the public interface now;
the optimisation internals still need a follow-up implementation for this
strategy.
"""
struct PointwiseSolveFlowmap{A,K} <: AbstractOUQFlowmap
    "ODE solver algorithm used for pointwise flowmap evaluations."
    alg::A
    "Keyword arguments forwarded to the pointwise ODE solve."
    kwargs::K
end

function PointwiseSolveFlowmap(alg; kwargs...)
    solve_kwargs = (; kwargs...)
    return PointwiseSolveFlowmap{typeof(alg),typeof(solve_kwargs)}(alg, solve_kwargs)
end

"""
    OUQIVPModel(system::ODESystem; u0map, tspan, flowmap)

Typed model object for dynamic OUQ initial-value problems. It stores the ODE
system, the map from ODE states to primitive random variables or deterministic
initial values, the integration time span, and the flowmap strategy used to
obtain observables at objective times.
"""
struct OUQIVPModel{S,U,T,F<:AbstractOUQFlowmap}
    "ModelingToolkit ODE system whose states appear in `EvalAt` objectives."
    system::S
    "Map from ODE state variables to random variables or deterministic initial values."
    u0map::U
    "Integration interval for the IVP."
    tspan::T
    "Strategy that evaluates or encloses the IVP flow map."
    flowmap::F
end

function OUQIVPModel(
    system::ODESystem;
    u0map,
    tspan,
    flowmap::AbstractOUQFlowmap,
)
    return OUQIVPModel(system, u0map, tspan, flowmap)
end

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
    get_model_prob(ouq_sys, model::OUQIVPModel)

Build the SciML `ODEProblem` used by the current reachability flowmap path.
Random-variable initial conditions are replaced by midpoint defaults so MTK can
compile the ODE before the reachability domain is constructed from bounds.
"""
function get_model_prob(ouq_sys, model::OUQIVPModel)
    ssys = mtkcompile(model.system)
    rand_vars = reduce(vcat, values(ouq_sys.random_variable_map); init = Num[])
    rand_var_bounds = ModelingToolkit.getbounds.(rand_vars)
    rand_var_defaults = Dict(r => 0.5 * (rand_var_bounds[i][1] + rand_var_bounds[i][2]) for (i, r) in enumerate(rand_vars))
    u0_map_subbed = Dict(var => get(rand_var_defaults, rand_var, rand_var) for (var, rand_var) in model.u0map)
    ODEProblem(ssys, u0_map_subbed, model.tspan)
end

"""
    map_unknowns_to_reach_sol(ouq_sys, model::OUQIVPModel, timeslice)

Build a reachability problem from the IVP system, solve it, and evaluate the reach set
at the given `timeslice`. Returns (reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high).
`timeslice` is extracted from the EvalAt expression in the objective.
"""
function map_unknowns_to_reach_sol(ouq_sys, model::OUQIVPModel, timeslice)
    return map_unknowns_to_reach_sol(ouq_sys, model, model.flowmap, timeslice)
end

function map_unknowns_to_reach_sol(
    ouq_sys,
    model::OUQIVPModel,
    flowmap::ReachabilityFlowmap,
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
    var_u0_bounds = Dict(var => ModelingToolkit.getbounds(rand_var) for (var, rand_var) in model.u0map)

    low = [var_u0_bounds[ordered_unknowns[i]][1] for i in 1:length(ordered_unknowns)]
    high = [var_u0_bounds[ordered_unknowns[i]][2] for i in 1:length(ordered_unknowns)]
    _dim = length(model_prob.u0)

    dom_orig = Hyperrectangle(; low, high)  #define from LazySets.jl
    # Construct BlackBoxContinuousSystem directly instead of @system macro,
    # because the macro requires a literal dim and _dim is computed at runtime.
    sys = MathematicalSystems.BlackBoxContinuousSystem(prob_f_iip!, _dim)
    prob = IVP(sys, dom_orig)

    # Solve for flowmap
    reach_sol = solve(prob; T = model.tspan[2], alg = flowmap.alg, params = model_prob.p);
    reach_sol_normalized_t = evaluate(reach_sol(timeslice), timeslice)
    unknowns_to_reach_sol_dict = OrderedDict(ordered_unknowns .=> reach_sol_normalized_t)
    return reach_sol, unknowns_to_reach_sol_dict, dom_orig, low, high
end

function map_unknowns_to_reach_sol(
    ouq_sys,
    model::OUQIVPModel,
    flowmap::PointwiseSolveFlowmap,
    timeslice,
)
    throw(ArgumentError("PointwiseSolveFlowmap is part of the OUQIVPModel interface, but its optimisation path is not implemented yet."))
end


# Extends OUQBase.construct_optimization_problem for IVP models with an
# explicit flowmap object. This method follows OUQBase's current five-argument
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
        flowmap = model.flowmap,
    )
    return opt_prob, debug_info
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
