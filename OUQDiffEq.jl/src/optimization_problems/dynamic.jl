# Dynamic (IVP) objective reduction and Oracle dispatch. The objective's
# `EvalAt(τ)(state)` terms are lowered to opaque `evalat_f` call terms
# (flowmap.jl); the integration measure is inferred from a *dependency
# expression* over the u0map random variables — NOT from the lowered expression,
# because the condition itself is state-only and `process_expression` cannot
# discover the random variables through an opaque call (the diagnosed
# `y(t) belongs to Symbol[]` failure). Everything downstream — symbolic measures
# from reduction_data, `expectation`, oracle compilation — is the OUQBase static
# machinery, reused unchanged.

# Splits u0map into uncertain and deterministic entries in the order of
# `unknowns(problem.f.sys)` (which pins the evalat_f argument order and the
# reachability domain order). Mixed uncertain/deterministic initial conditions
# are supported; states absent from u0map keep their MTK defaults.
function uncertain_initial_conditions(ouq_sys, model::OUQIVPModel)
    ordered_unknowns = unknowns(model.problem.f.sys)
    declared = reduce(vcat, values(ouq_sys.random_variable_map); init = Num[])
    uncertain_states = Num[]
    uncertain_rvs = Num[]
    uncertain_positions = Int[]
    for (i, u) in enumerate(ordered_unknowns)
        haskey(model.u0map, u) || continue
        initial_value = model.u0map[u]
        initial_value isa Num || continue
        any(isequal(initial_value), declared) || error(
            "Initial value $(initial_value) for state $(u) is not a declared random " *
            "variable; declare it with @random_variables (deterministic initial " *
            "conditions must be numbers).",
        )
        push!(uncertain_states, Symbolics.wrap(u))
        push!(uncertain_rvs, initial_value)
        push!(uncertain_positions, i)
    end
    isempty(uncertain_rvs) &&
        error("OUQIVPModel.u0map maps no state to a random variable; nothing is uncertain.")
    return ordered_unknowns, uncertain_states, uncertain_rvs, uncertain_positions
end

"""
    reduce_dynamic_objective(ouq_sys, dependency_expr, lower, sense)

Dynamic counterpart of `OUQBase.reduce_compound_objective`, differing in three
places: the measure is inferred from `dependency_expr` (the sum of the uncertain
u0 random variables) rather than from the 𝔼/ℙ body; the body is passed through
`lower` (EvalAt → evalat_f) before supports are substituted; and interval-valued
enclosures are collapsed *conservatively for `sense`* — ONCE, at the objective
root. 𝔼/ℙ nodes stay interval-valued (ℙ conditions are put in ≤-normal-form
Δ ≤ 0 and mapped through the `[certainly, possibly]` `indicator_enclosure`; 𝔼
integrands keep their raw enclosure), interval arithmetic propagates a
guaranteed enclosure through the compound expression, and the root applies
`interval_upper_value` (MaxSense) / `interval_lower_value` (MinSense).

Collapsing at the root rather than per node is what makes negative-polarity
compounds sound: maximizing `𝔼(a) - 𝔼(b)` needs `sup(a) - inf(b)` (which
interval subtraction gives), not the per-node `sup(a) - sup(b)`; `1 - ℙ(A)`
likewise resolves `A` with the correct endpoint automatically. The cost is
standard interval dependency widening when the same node value is reused
(`𝔼(x) - 𝔼(x)` has the enclosure's width instead of being 0) — conservative,
never direction-reversed. Pointwise flowmaps are unaffected: their `evalat_f`
returns exact Floats, so no interval is ever created and the root collapse is
the identity. Compound objectives — several 𝔼/ℙ terms with different `EvalAt`
times and states — reduce node by node through the Postwalk exactly as in the
static case.
"""
function reduce_dynamic_objective(ouq_sys, dependency_expr, lower, sense)
    objective = ouq_sys.objective
    maximizing = sense === Optimization.MaxSense

    if objective isa ExpectationObjective
        # No per-node bound (was: sense-picked interval_upper/lower_value): the
        # integrand's enclosure flows into the weighted sum untouched.
        objective_rule = @rule 𝔼(~f) => begin
            _, constituent_random_variables, expression_domain_measure =
                process_expression(dependency_expr, ouq_sys; ensure_singleton = false)
            lowered = lower(~f)
            expectation(
                single_support -> Symbolics.substitute(
                    lowered,
                    Dict(constituent_random_variables .=> single_support);
                    filterer = ouq_substitute_filter,
                ),
                expression_domain_measure,
            )
        end
    elseif objective isa ProbabilityObjective
        # Interval-valued indicator (was: sense-picked possibly/certainly):
        objective_rule = @rule ℙ(~condition) => begin
            _, constituent_random_variables, expression_domain_measure =
                process_expression(dependency_expr, ouq_sys; ensure_singleton = false)
            lowered = lower(~condition)
            lowered isa Inequality || error(
                "ℙ conditions must be a single Inequality (e.g. ℙ(EvalAt(τ)(y) ≲ c)) for dynamic objectives.",
            )
            # ≤-normal-form Δ ≤ 0 (handles both ≲ and ≳; reuses the OUQBase helper):
            event_leq_lhs = convert_inequality_to_jump_leq_lhs(lowered)
            expectation(
                single_support -> opaque_scalar_term(
                    indicator_enclosure,
                    Symbolics.substitute(
                        event_leq_lhs,
                        Dict(constituent_random_variables .=> single_support);
                        filterer = ouq_substitute_filter,
                    ),
                ),
                expression_domain_measure,
            )
        end
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    reduced = Symbolics.simplify(
        objective._obj;
        rewriter = SymbolicUtils.Postwalk(objective_rule; filter = ouq_substitute_filter),
    )
    # The single sense-collapse: sup for MaxSense, inf for MinSense (identity on
    # the pointwise path's exact Floats).
    root_bound = maximizing ? interval_upper_value : interval_lower_value
    return Symbolics.wrap(opaque_scalar_term(root_bound, reduced))
end

"""
    construct_optimization_problem(ouq_sys, ::StengerReductionData, parammap,
                                   ::OptimizationLang{Oracle}, model::OUQIVPModel;
                                   adtype = SciMLBase.NoAD(), kwargs...)

Oracle `OptimizationProblem` for dynamic OUQ. Pipeline: split u0map into
uncertain/deterministic entries → build the flowmap evaluators (pointwise: none
up-front; reachability: one flowpipe solve, evaluated at each distinct `EvalAt`
time) → lower the objective's `EvalAt` terms → reduce over the u0-induced
measure → compile with the shared OUQBase oracle tail. `sense` (e.g.
`Optimization.MaxSense`; the legacy hard-coded `-1.0` maximization is gone) is
needed at construction: besides being forwarded to `OptimizationProblem`, it
selects the conservative root-level collapse of the interval-valued reduced
objective (sup for max, inf for min — see `reduce_dynamic_objective` and
flowmap.jl), so the computed extremal value always bounds the true one from the
safe side.
"""
function OUQBase.construct_optimization_problem(
    ouq_sys::OUQSystem,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::OUQIVPModel;
    adtype::AbstractADType = SciMLBase.NoAD(),
    sense = Optimization.MinSense,
    kwargs...,
)
    sense in (Optimization.MinSense, Optimization.MaxSense) || throw(ArgumentError(
        "Dynamic OUQ needs the objective sense at construction (it selects the " *
        "conservative enclosure resolution); got sense = $sense.",
    ))
    ordered_unknowns, uncertain_states, uncertain_rvs, uncertain_positions =
        uncertain_initial_conditions(ouq_sys, model)
    if model.flowmap_alg isa ReachabilityFlowmapAlgorithm && !allunique(uncertain_rvs)
        error(
            "ReachabilityFlowmapAlgorithm requires a distinct random variable per " *
            "uncertain state (the initial set must be a hyperrectangle); sharing a " *
            "random variable across states works with PointwiseSolveFlowmapAlgorithm.",
        )
    end

    evalat_pairs = extract_evalat_terms(ouq_sys.objective._obj, ordered_unknowns)
    isempty(evalat_pairs) && error(
        "Dynamic objective contains no EvalAt(τ)(state) terms; for objectives over " *
        "the random variables alone use a static OUQSystem (model = nothing).",
    )
    timeslices = unique!([τ for (_, τ) in evalat_pairs])

    evaluator_for, reach_sol = build_flowmap_evaluators(
        model,
        model.flowmap_alg,
        timeslices,
        ordered_unknowns,
        uncertain_states,
        uncertain_positions,
    )
    lower = expr -> lower_evalat(expr, evaluator_for, uncertain_rvs, ordered_unknowns)
    dependency_expr = sum(uncertain_rvs)
    reduced_objective = reduce_dynamic_objective(ouq_sys, dependency_expr, lower, sense)

    opt_prob, debug_info = compile_oracle_optimization_problem(
        reduced_objective,
        reduction_data.decision_vars,
        ouq_sys.parameters,
        parammap;
        adtype,
        sense,
        kwargs...,
    )
    return opt_prob, (; debug_info..., evalat_pairs, timeslices, reach_sol, uncertain_rvs)
end

# Anything else (Winkler reduction, JuMPLang, the MTK-symbolic formulation) is
# unsupported for dynamic problems: the flowmap observables are numeric
# callables, so algebraic and symbolic-derivative backends cannot compile them.
function OUQBase.construct_optimization_problem(
    ouq_sys::OUQSystem,
    reduction_data::OUQBase.AbstractReductionData,
    parammap,
    backend,
    model::OUQIVPModel;
    kwargs...,
)
    error(
        "Dynamic OUQ (OUQIVPModel) currently supports StengerCanonicalMoments with " *
        "OptimizationLang(Oracle()); got $(nameof(typeof(reduction_data))) with " *
        "$(nameof(typeof(backend))). Flowmap observables are numeric, so algebraic " *
        "(JuMPLang) and MTK-symbolic backends cannot compile them.",
    )
end
