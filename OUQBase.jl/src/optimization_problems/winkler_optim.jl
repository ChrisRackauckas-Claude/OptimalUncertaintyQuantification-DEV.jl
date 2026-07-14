# Winkler extremal-measure formulations for the static case (model = nothing).
# Mirrors the StengerReductionData methods in canonical_optim.jl. The structural
# difference is that the Winkler reduction does not encode the information
# constraints in the parameterisation (unlike canonical moments), so the reduced
# moment constraints plus one weight-normalization constraint per randvargroup
# enter the optimization problem as hard equality constraints. The resulting
# problems therefore require a constrained solver (e.g. Ipopt via OptimizationMOI).
#
# TODO: Dispatch on Probability Function approximation here (carried over from the
# legacy winkler_optim.jl). ℙ objectives currently reduce to exact 0/1 indicator
# terms via Symbolics.evaluate inside reduce_compound_objective; the resulting
# objective is piecewise-constant in the support variables with its optimum at an
# indicator jump, so gradient-based solvers cannot traverse it. A smooth indicator
# approximation would make ℙ × Winkler amenable to NLP solvers.

# ℙ objectives reduce to exact 0/1 indicator terms (`isless`) via
# reduce_compound_objective, so the reduced objective is piecewise-constant in the
# support variables with its optimum at an indicator jump. Winkler's equality
# constraints require gradient-based solvers (e.g. Ipopt), which cannot make
# progress on such an objective — construction is still supported (evaluating
# candidates, external solvers), but a plain `solve` result must not be mistaken
# for the extremal probability.
function warn_winkler_probability_objective(ouq_sys)
    if ouq_sys.objective isa ProbabilityObjective
        @warn "ℙ objectives with WinklerExtremalMeasures reduce to 0/1 indicator terms: the objective is piecewise-constant in the support variables, so smooth constrained solvers (e.g. Ipopt) will generally NOT find the extremal probability. The problem is constructed anyway (e.g. for evaluating candidate measures); use the JuMP indicator-MIP backend (once available) for extremal ℙ × Winkler values." maxlog = 1
    end
    return nothing
end

"""
    reduce_winkler_constraints(ouq_sys)

Reduce every information constraint over its randvargroup's symbolic
`DiscreteMeasure` (`𝔼(f(X))` → `Σᵢ wᵢ f(xᵢ)`) using the same 𝔼-rewrite rule as the
objective reduction ([`expectation_rewrite_rule`](@ref)), then append one
weight-normalization constraint `Σᵢ wᵢ ~ 1` per randvargroup. Constraints are
single-randvargroup by construction (`create_constraints_map` enforces it), so the
rule resolves each constraint to its own group's measure via `process_expression`.

Returns a `Vector{Union{Equation,Inequality}}` suitable for `OptimizationSystem`'s
`constraints` kwarg or for oracle residual construction.
"""
function reduce_winkler_constraints(ouq_sys)
    expectation_rule = expectation_rewrite_rule(ouq_sys)
    reduced_constraints = Union{Equation,Inequality}[
        Symbolics.simplify(
            constraint;
            rewriter = SymbolicUtils.Postwalk(
                expectation_rule;
                filter = ouq_substitute_filter,
            ),
        ) for constraint in ouq_sys.constraints
    ]
    for discrete_measure in values(ouq_sys.reduction_data.discrete_measure_map)
        push!(reduced_constraints, sum(weights(discrete_measure)) ~ 1.0)
    end
    return reduced_constraints
end

"""
    winkler_initial_candidate(ouq_sys)

Initial decision-variable values for the Winkler formulations, returned as a
`Dict{Num,Float64}`. Weights start uniform (`1/n`, exactly feasible for the
`Σw ~ 1` constraint) and support points are spread evenly across their variable
bounds. The spread matters: starting all supports of a group at the same point
(e.g. bound midpoints, as the Stenger methods do) makes the moment-constraint
Jacobian rank-deficient and stalls constrained solvers at a permutation-symmetric
point.
"""
function winkler_initial_candidate(ouq_sys)
    candidate = Dict{Num,Float64}()
    for discrete_measure in values(ouq_sys.reduction_data.discrete_measure_map)
        support_points = support(discrete_measure)
        n_supports = length(support_points)
        for weight_var in weights(discrete_measure)
            candidate[weight_var] = 1.0 / n_supports
        end
        for (i, support_point) in enumerate(support_points)
            # Scalar group: support_point::Num; dependent group: Vector{Num}.
            support_vars = support_point isa AbstractVector ? support_point : [support_point]
            for support_var in support_vars
                lb, ub = ModelingToolkit.getbounds(support_var)
                candidate[support_var] =
                    n_supports == 1 ? 0.5 * (lb + ub) :
                    lb + (i - 1) * (ub - lb) / (n_supports - 1)
            end
        end
    end
    return candidate
end

"""
    construct_optimization_problem(ouq_sys, ::WinklerReductionData, parammap,
                                   ::OptimizationLang{Symbolic}, ::Nothing; kwargs...)

Symbolic `OptimizationProblem` for the Winkler extremal-measure reduction.
Identical in structure to the Stenger `OptimizationLang{Symbolic}` method, except
that the reduced constraints enter the `OptimizationSystem` and
objective/constraint derivatives (`grad`, `hess`, `cons_j`, `cons_h`) are
generated symbolically so constrained NLP solvers (e.g. Ipopt) can consume the
problem directly.
"""
function construct_optimization_problem(
    ouq_sys,
    reduction_data::WinklerReductionData,
    parammap,
    ::OptimizationLang{Symbolic},
    model::Nothing;
    kwargs...,
)
    warn_winkler_probability_objective(ouq_sys)
    decision_vars = reduction_data.decision_vars
    reduced_objective = reduce_compound_objective(ouq_sys)
    reduced_constraints = reduce_winkler_constraints(ouq_sys)
    @named opt_sys = OptimizationSystem(
        reduced_objective,
        decision_vars,
        # MTK v11 `collect`s the `ps` argument, so the NullParameters default of
        # OUQSystem (no `parameters` kwarg) must be lowered to an empty list here:
        ouq_sys.parameters isa SciMLBase.NullParameters ? Num[] : ouq_sys.parameters;
        constraints = reduced_constraints,
        kwargs...,
    )
    sys = mtkcompile(opt_sys)
    candidate = winkler_initial_candidate(ouq_sys)
    u0_map = map(v -> v => candidate[v], unknowns(sys))

    # Symbolic cost derivatives are generated for 𝔼 objectives only: ℙ objectives
    # reduce to piecewise-constant indicator sums whose symbolic Hessians are
    # useless to smooth solvers AND overflow the stack during symbolic
    # differentiation at product-measure scale (bisected to `hess = true`,
    # 2026-07-02). Constraint derivatives are smooth polynomials and always safe.
    cost_derivatives = ouq_sys.objective isa ExpectationObjective
    opt_prob =
        parammap isa SciMLBase.NullParameters ?
        OptimizationProblem(
            sys,
            u0_map;
            grad = cost_derivatives,
            hess = cost_derivatives,
            cons_j = true,
            cons_h = true,
            kwargs...,
        ) :
        OptimizationProblem(
            sys,
            u0_map,
            parammap;
            grad = cost_derivatives,
            hess = cost_derivatives,
            cons_j = true,
            cons_h = true,
            kwargs...,
        )
    debug_info = (
        objective = reduced_objective,
        constraints = reduced_constraints,
        decision_vars_cand = u0_map,
    )
    return opt_prob, debug_info
end

"""
    construct_optimization_problem(ouq_sys, ::WinklerReductionData, parammap,
                                   ::OptimizationLang{Oracle}, ::Nothing;
                                   adtype = SciMLBase.NoAD(), kwargs...)

Oracle `OptimizationProblem` for the Winkler extremal-measure reduction. The
objective oracle is built exactly as in the Stenger `OptimizationLang{Oracle}`
method; additionally the reduced equality constraints are compiled into an
in-place constraint oracle `cons(residual, candidate, ps)` with
`lcons = ucons = 0`. Constrained solvers need derivative information, so callers
targeting Ipopt should pass `adtype = AutoForwardDiff()`.
"""
function construct_optimization_problem(
    ouq_sys,
    reduction_data::WinklerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::Nothing;
    adtype::AbstractADType = SciMLBase.NoAD(),
    kwargs...,
)
    warn_winkler_probability_objective(ouq_sys)
    decision_vars = reduction_data.decision_vars
    reduced_objective = reduce_compound_objective(ouq_sys)
    reduced_constraints = reduce_winkler_constraints(ouq_sys)
    all(constraint -> constraint isa Equation, reduced_constraints) ||
        error("The Winkler Oracle formulation currently supports equality constraints only.")
    constraint_residuals =
        [constraint.lhs - constraint.rhs for constraint in reduced_constraints]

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

    # build_function on a vector expression returns (out-of-place, in-place);
    # Optimization.jl expects the in-place form `cons(residual, candidate, ps)`.
    cons_f = if parameters isa SciMLBase.NullParameters
        _, cons_eval! = Symbolics.build_function(
            constraint_residuals,
            decision_vars;
            expression = Val(false),
        )

        (residual, candidate, ps) -> (cons_eval!(residual, candidate); nothing)
    else
        _, cons_eval! = Symbolics.build_function(
            constraint_residuals,
            decision_vars,
            parameters;
            expression = Val(false),
        )

        function (residual, candidate, ps)
            parameter_map = merge(parameter_defaults, anydict(ps))
            parameter_values = [parameter_map[parameter] for parameter in parameters]
            cons_eval!(residual, candidate, parameter_values)
            return nothing
        end
    end

    decision_var_bounds = ModelingToolkit.getbounds.(decision_vars)
    lb = first.(decision_var_bounds)
    ub = last.(decision_var_bounds)
    initial_candidate = winkler_initial_candidate(ouq_sys)
    u0 = [initial_candidate[decision_var] for decision_var in decision_vars]

    n_cons = length(constraint_residuals)
    opt_f = OptimizationFunction(objective_f, adtype; cons = cons_f)
    opt_prob = OptimizationProblem(
        opt_f,
        u0,
        parammap;
        lb,
        ub,
        lcons = zeros(n_cons),
        ucons = zeros(n_cons),
        kwargs...,
    )
    debug_info = (
        objective_f = objective_f,
        cons_f = cons_f,
        objective = reduced_objective,
        constraints = reduced_constraints,
        decision_vars_cand = u0,
        parameter_defaults = parameter_defaults,
    )
    return opt_prob, debug_info
end
