# JuMPLang backend for the static case (model = nothing), shared between the
# Winkler and Stenger reductions. Replaces the legacy winkler_jump.jl /
# canonical_jump.jl, which targeted the retired admissible_set API (see git
# history for the originals).
#
# Structure mirrors the OptimizationLang methods: objectives and constraints are
# first reduced symbolically (reduce_compound_objective /
# reduce_winkler_constraints), then translated to JuMP by compiling each reduced
# expression over the decision variables (`build_function` with nanmath = false —
# the default NaNMath.pow has no VariableRef method) and calling the compiled
# function on the JuMP variables: JuMP's operator overloading turns the plain
# arithmetic into AffExpr/QuadExpr/NonlinearExpr.
#
# ℙ objectives do NOT go through reduce_compound_objective (its 0/1 `isless`
# indicator terms are unrepresentable in JuMP). They use the indicator-MIP
# formulation instead: one binary per support point of the condition's measure,
# with the nonlinearity confined to an `aux == condition(xᵢ)` equality so the
# indicator constraints themselves stay linear, as MIP solvers require.

function get_finite_bounds(optim_vars; min_bound = -1.0e10, max_bound = 1.0e10)
    all_bounds = ModelingToolkit.getbounds.(optim_vars)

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

# Note: We need to keep both the symbolics vars and the JuMP vars.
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
    optim_to_jump_dict =
        OrderedDict(optim_vars[i] => jump_vars[i] for i in 1:length(optim_vars))
    return optim_to_jump_dict
end

"""
    parameter_substitution(ouq_sys, parammap)

Numeric values for every parameter of `ouq_sys`, from `parammap` where provided
and parameter defaults otherwise (JuMP has no symbolic parameters, so they must
be substituted before expressions reach the model). Errors if a parameter has
neither a `parammap` entry nor a default.
"""
function parameter_substitution(ouq_sys, parammap)
    parameters = ouq_sys.parameters
    substitution = Dict{Num, Float64}()
    parameters isa SciMLBase.NullParameters && return substitution
    provided = anydict(parammap)
    for parameter in parameters
        if haskey(provided, parameter)
            substitution[parameter] = provided[parameter]
        elseif ModelingToolkit.hasdefault(parameter)
            substitution[parameter] = ModelingToolkit.getdefault(parameter)
        else
            error("Parameter $parameter has no entry in parammap and no default value.")
        end
    end
    return substitution
end

"""
    make_jump_bridge(decision_vars, jump_vars, parameter_values)

Return a closure `to_jump(expr)` translating a reduced symbolic expression into a
JuMP expression: numeric parameter values are substituted first, the result is
compiled over `decision_vars` with `build_function` (`nanmath = false`, since
`NaNMath.pow` has no `VariableRef` method), and the compiled function is called
on `jump_vars` — JuMP's operator overloading builds the corresponding
`AffExpr`/`QuadExpr`/`NonlinearExpr`.
"""
function make_jump_bridge(decision_vars, jump_vars, parameter_values)
    function to_jump(expr)
        expr_numeric =
            isempty(parameter_values) ? expr :
            Symbolics.substitute(expr, parameter_values; filterer = ouq_substitute_filter)
        compiled = Symbolics.build_function(
            expr_numeric,
            decision_vars;
            expression = Val(false),
            nanmath = false,
        )
        return compiled(jump_vars)
    end
    return to_jump
end

function convert_inequality_to_jump_leq_lhs(
        ineq::Inequality;
        complement = false,
        tol = 1.0e-10,
    )
    if ineq.relational_op == Symbolics.leq
        jump_leq_lhs = complement ? ineq.rhs - ineq.lhs + tol : ineq.lhs - ineq.rhs
    elseif ineq.relational_op == Symbolics.geq
        jump_leq_lhs = complement ? ineq.lhs - ineq.rhs - tol : ineq.rhs - ineq.lhs
    else
        error("Unsupported inequality: $ineq")
    end
    return jump_leq_lhs
end

"""
    convert_objective!(optim_model, ouq_sys, ::ExpectationObjective, to_jump; sense, kwargs...)

𝔼 objectives reuse the shared symbolic reduction (`reduce_compound_objective`)
verbatim; only the final translation to a JuMP expression is backend-specific.
"""
function convert_objective!(
        optim_model,
        ouq_sys,
        ::ExpectationObjective,
        to_jump;
        sense,
        indicator_tol = 1.0e-10,
    )
    reduced_objective = reduce_compound_objective(ouq_sys)
    jump_objective = to_jump(reduced_objective)
    @objective(optim_model, sense, jump_objective)
    return (; objective = reduced_objective, jump_objective)
end

"""
    convert_objective!(optim_model, ouq_sys, ::ProbabilityObjective, to_jump; sense, indicator_tol)

Indicator-MIP formulation of `ℙ(condition)`: for each support point `xᵢ` of the
condition's (product) measure, a binary `onᵢ` selects whether the point satisfies
the condition, enforced through two indicator constraints on auxiliary variables
`aux == condition_leq_lhs(xᵢ)` (the auxiliary equality carries the nonlinearity so
the indicator constraints stay linear). The complement branch admits the
boundary (`≤ tol` slack), so extremal measures sitting exactly on the condition
threshold are attainable — unlike the smooth 0/1-indicator formulations. The
objective is `Σᵢ wᵢ·onᵢ`.
"""
function convert_objective!(
        optim_model,
        ouq_sys,
        objective::ProbabilityObjective,
        to_jump;
        sense,
        indicator_tol = 1.0e-10,
    )
    probability_expr = objective._obj isa Num ? Symbolics.value(objective._obj) : objective._obj
    (
        SymbolicUtils.iscall(probability_expr) &&
            SymbolicUtils.operation(probability_expr) isa ℙ_
    ) ||
        error("The JuMPLang backend expects a single top-level probability objective of the form ℙ(condition).")
    condition = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(probability_expr)))
    condition isa Inequality ||
        error("The JuMPLang backend supports ℙ over a single Inequality condition (e.g. ℙ(H ≳ h)).")

    _, constituent_random_variables, expression_domain_measure =
        process_expression(condition, ouq_sys; ensure_singleton = false)

    support_points = support(expression_domain_measure)
    measure_weights = weights(expression_domain_measure)
    on_vars = VariableRef[]
    for (i, support_point) in enumerate(support_points)
        condition_i = substitute(
            condition,
            Dict(constituent_random_variables .=> support_point);
            filterer = ouq_substitute_filter,
        )
        on_var = @variable(optim_model, binary = true, base_name = "on_$i")
        # The indicator constraint must be linear for MIP solvers, so the
        # (generally nonlinear) condition value is pinned to an aux variable.
        aux_on = @variable(optim_model, base_name = "aux_on_$i")
        @constraint(
            optim_model,
            aux_on == to_jump(convert_inequality_to_jump_leq_lhs(condition_i))
        )
        @constraint(optim_model, on_var --> {aux_on <= 0.0})
        aux_off = @variable(optim_model, base_name = "aux_off_$i")
        @constraint(
            optim_model,
            aux_off == to_jump(
                convert_inequality_to_jump_leq_lhs(
                    condition_i;
                    complement = true,
                    tol = indicator_tol,
                ),
            )
        )
        @constraint(optim_model, !on_var --> {aux_off <= 0.0})
        push!(on_vars, on_var)
    end

    jump_objective =
        sum(to_jump(weight) * on_var for (weight, on_var) in zip(measure_weights, on_vars))
    @objective(optim_model, sense, jump_objective)
    return (; condition, expression_domain_measure, on_vars, jump_objective)
end

# JuMP expects an MOI.OptimizationSense; benchmark problem_kwargs carry the
# public Optimization senses, so both are accepted.
function jump_objective_sense(sense)
    (sense === MIN_SENSE || sense === MAX_SENSE) && return sense
    sense === MinSense && return MIN_SENSE
    sense === MaxSense && return MAX_SENSE
    error("Unsupported objective sense $sense for the JuMPLang backend.")
end

# Shared model assembly: the two reductions differ only in their reduced equality
# constraints (Winkler: moments + normalization; Stenger: none — canonical
# moments encode them) and their initial candidate.
function build_jump_model(
        ouq_sys,
        parammap;
        reduced_constraints,
        start_values,
        sense,
        indicator_tol,
    )
    sense = jump_objective_sense(sense)
    optim_model = JuMP.Model()
    decision_vars = ouq_sys.reduction_data.decision_vars
    optim_to_jump_dict = add_optim_vars!(optim_model, decision_vars)
    jump_vars = [optim_to_jump_dict[decision_var] for decision_var in decision_vars]
    to_jump = make_jump_bridge(
        decision_vars,
        jump_vars,
        parameter_substitution(ouq_sys, parammap),
    )

    for constraint in reduced_constraints
        constraint isa Equation ||
            error("The JuMPLang backend currently supports equality information constraints only.")
        @constraint(optim_model, to_jump(constraint.lhs - constraint.rhs) == 0.0)
    end

    for decision_var in decision_vars
        set_start_value(optim_to_jump_dict[decision_var], start_values[decision_var])
    end

    objective_debug = convert_objective!(
        optim_model,
        ouq_sys,
        ouq_sys.objective,
        to_jump;
        sense,
        indicator_tol,
    )
    debug_info = (;
        objective_debug...,
        constraints = reduced_constraints,
        decision_vars,
        optim_to_jump_dict,
    )
    return optim_model, debug_info
end

"""
    construct_optimization_problem(ouq_sys, ::WinklerReductionData, parammap,
                                   ::JuMPLang, ::Nothing; sense = MIN_SENSE,
                                   indicator_tol = 1e-10, kwargs...)

JuMP model for the Winkler extremal-measure reduction: JuMP variables for the
weights/supports, reduced moment + weight-normalization equality constraints
(Phase-1 `reduce_winkler_constraints`), start values from
`winkler_initial_candidate`, and the objective per `convert_objective!`
(algebraic for 𝔼; indicator MIP for ℙ — the backend that attains extremal
probabilities, unlike the smooth formulations).
"""
function construct_optimization_problem(
        ouq_sys,
        reduction_data::WinklerReductionData,
        parammap,
        ::JuMPLang,
        model::Nothing;
        sense = MIN_SENSE,
        indicator_tol = 1.0e-10,
        kwargs...,
    )
    return build_jump_model(
        ouq_sys,
        parammap;
        reduced_constraints = reduce_winkler_constraints(ouq_sys),
        start_values = winkler_initial_candidate(ouq_sys),
        sense,
        indicator_tol,
    )
end

# The JuMPLang backend requires purely algebraic reduced expressions. The
# eigen-based canonical-moment recovery algorithms enter the expression tree as
# registered (opaque, numeric) symbolic functions — e.g. EigvalSupportAlg applied
# to a SymTridiagonal — which cannot be represented in an algebraic modeling
# language. The polynomial-based algorithms expand to closed form and can.
supports_jump_algebra(::CanonicalMoments.AbstractSupportAlg) = false
supports_jump_algebra(::CanonicalMoments.AbstractWeightAlg) = false
supports_jump_algebra(::PolyRootsSupportAlg) = true
supports_jump_algebra(::PolyWeightAlg) = true

"""
    construct_optimization_problem(ouq_sys, ::StengerReductionData, parammap,
                                   ::JuMPLang, ::Nothing; sense = MIN_SENSE,
                                   indicator_tol = 1e-10, kwargs...)

JuMP model for the Stenger canonical-moment reduction: JuMP variables for the
free canonical moments (no information constraints — the parameterisation encodes
them), start at bound midpoints as in the Optimization backends. Supports and
weights are expressions of the free canonical moments, so the bridged JuMP
expressions are nonlinear. Requires the algebraic recovery algorithms
(`PolyRootsSupportAlg`/`PolyWeightAlg`); the eigen-based defaults are numeric and
cannot be bridged (see `supports_jump_algebra`).
"""
function construct_optimization_problem(
        ouq_sys,
        reduction_data::StengerReductionData,
        parammap,
        ::JuMPLang,
        model::Nothing;
        sense = MIN_SENSE,
        indicator_tol = 1.0e-10,
        kwargs...,
    )
    (
        supports_jump_algebra(reduction_data.support_alg) &&
            supports_jump_algebra(reduction_data.weight_alg)
    ) || error(
        "StengerCanonicalMoments with $(nameof(typeof(reduction_data.support_alg)))/" *
            "$(nameof(typeof(reduction_data.weight_alg))) recovers supports/weights through " *
            "numeric linear algebra (registered opaque symbolic functions), which cannot be " *
            "expressed in an algebraic modeling language. Use StengerCanonicalMoments(; " *
            "support_alg = PolyRootsSupportAlg(), weight_alg = PolyWeightAlg()) for the JuMP " *
            "backend, or an OptimizationLang backend for the eigen-based algorithms.",
    )
    start_values = Dict{Num, Float64}()
    for decision_var in reduction_data.decision_vars
        lb, ub = ModelingToolkit.getbounds(decision_var)
        start_values[decision_var] = 0.5 * (lb + ub)
    end
    return build_jump_model(
        ouq_sys,
        parammap;
        reduced_constraints = Equation[],
        start_values,
        sense,
        indicator_tol,
    )
end
