# Thin wrapper to dispatch on the reduction data and model stored in `ouq_sys`.
function construct_optimization_problem(
        ouq_sys,
        parammap,
        backend;
        kwargs...,
    )
    return construct_optimization_problem(
        ouq_sys,
        ouq_sys.reduction_data,
        parammap,
        backend,
        ouq_sys.model;
        kwargs...,
    )
end

#=
Transformation procedure: 
How 
1. Given: obj = E[Q1^2 + Q2] + E[Q1 + Q2^2], 
- lets say we extract the function (Q1, Q2) -> (Q1^2 + Q2). 
- We also know that the optimal measure is discrete,
    lets call is expression_domain_measure = ProductDiscreteMeasure([
        DiscreteMeasure([x1_Q1, x2_Q1 x3_Q1], [w1_Q1, w2_Q1, w3_Q1])
        DiscreteMeasure([x1_Q2, x2_Q2 x3_Q2], [w1_Q2, w2_Q2, w3_Q2])
    ]), support of pdm = 
    [[x1_Q1, x1_Q2],
    [x1_Q1, x2_Q2], 
    [x1_Q1, x3_Q2] ... etc] for the 9 cartesian product points. 
- so just substituting expectation((Q1, Q2) -> (Q1^2 + Q2), expression_domain_measure)
    will not work because expression_domain_measure (edm) does not know what Q1 and Q2 are. 
- so we add an intermediary step to substitute in the support (decision) variables inside (edm) 

w1_Q1*w1_Q2*(x1_Q1^2 + x1_Q2) + w1_Q1*w2_Q2*(x1_Q1^2 + x2_Q2) + ... 

However, this summation through all support points can be done inside expectation since it has the edm.

The pattern of expectation is you need to provide a lambda expression of the form ([xi_Q1, xj_Q2]) -> xi_Q1 ^ 2 + x_j_Q2
crucially, this is a lambda expression should only care about one single support
=#
"""
    expectation_rewrite_rule(ouq_sys)

Rewrite rule mapping `𝔼(f)` to the weighted sum `Σᵢ wᵢ f(xᵢ)` over the symbolic
discrete measure(s) of the randvargroups appearing in `f` (resolved through
`process_expression`). Extracted verbatim from the `ExpectationObjective` branch
of [`reduce_compound_objective`](@ref) so the Winkler constraint reduction
(`reduce_winkler_constraints`) can reuse the exact same rewrite.
"""
function expectation_rewrite_rule(ouq_sys)
    return @rule 𝔼(~f) => begin
        _, constituent_random_variables, expression_domain_measure =
            process_expression(~f, ouq_sys; ensure_singleton = false)

        expectation(
            single_support -> substitute(
                ~f,
                Dict(constituent_random_variables .=> single_support);
                filterer = ouq_substitute_filter, # is this actually necessary since ~f already peers into the E[~f] so we don't have to worry about atomic?
            ),
            expression_domain_measure,
        )
    end
end

"""
    reduce_compound_objective(ouq_sys)

Reduce an OUQ objective to a closed symbolic expression in the reduction's
decision variables.

Depending on the objective type a rewrite rule is selected — the shared
[`expectation_rewrite_rule`](@ref) for an `ExpectationObjective`, or (for a
`ProbabilityObjective`) a rule that evaluates the condition's 0/1 indicator over
the induced discrete measure. The rule is applied with a
`SymbolicUtils.Postwalk` over the objective expression, so *compound* objectives
— sums of several `𝔼`/`ℙ` terms — reduce node by node. Returns the reduced `Num`.

Shared by the Stenger and Winkler symbolic/oracle optimisation builders and the
JuMP expectation path.
"""
function reduce_compound_objective(ouq_sys)
    objective = ouq_sys.objective

    if objective isa ExpectationObjective
        objective_rule = expectation_rewrite_rule(ouq_sys)
    elseif objective isa ProbabilityObjective
        objective_rule = @rule ℙ(~condition) => begin
            _, constituent_random_variables, expression_domain_measure =
                process_expression(~condition, ouq_sys; ensure_singleton = false)

            expectation(
                single_support -> Symbolics.evaluate(
                    substitute(
                        ~condition,
                        Dict(constituent_random_variables .=> single_support);
                        filterer = ouq_substitute_filter,
                    ),
                    Dict(),
                ),
                expression_domain_measure,
            )
        end
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    # This is such that we can process Compound expressions e.g. sums of multiple expectation/probability terms.
    reduced_objective = Symbolics.simplify(
        objective._obj;
        rewriter = SymbolicUtils.Postwalk(
            objective_rule;
            filter = ouq_substitute_filter,
        ),
    )

    return reduced_objective
end

function construct_optimization_problem(
        ouq_sys,
        reduction_data::StengerReductionData,
        parammap,
        ::OptimizationLang{Symbolic},
        model::Nothing;
        kwargs...,
    )
    decision_vars = reduction_data.decision_vars
    reduced_objective = reduce_compound_objective(ouq_sys)
    @named opt_sys = OptimizationSystem(
        reduced_objective,
        decision_vars,
        # MTK v11 `collect`s the `ps` argument, so the NullParameters default of
        # OUQSystem (no `parameters` kwarg) must be lowered to an empty list here:
        ouq_sys.parameters isa SciMLBase.NullParameters ? Num[] : ouq_sys.parameters;
        kwargs...,
    )
    sys = mtkcompile(opt_sys)
    u0_map = map(unknowns(sys)) do v
        lb, ub = ModelingToolkit.getbounds(v)
        v => 0.5 * (lb + ub)
    end

    opt_prob =
        parammap isa SciMLBase.NullParameters ?
        OptimizationProblem(sys, u0_map; kwargs...) :
        OptimizationProblem(sys, u0_map, parammap; kwargs...)
    debug_info = (
        objective = reduced_objective,
        decision_vars_cand = u0_map,
    )
    return opt_prob, debug_info
end

"""
    compile_oracle_optimization_problem(reduced_objective, decision_vars,
                                        parameters, parammap; adtype, kwargs...)

Compile a reduced scalar symbolic objective into an oracle `OptimizationProblem`:
two-branch `build_function` over the decision variables (with or without
parameters), box bounds and midpoint start from the decision-variable bounds.
Extracted verbatim from the Stenger `OptimizationLang{Oracle}` method (which now
calls it) so dynamic problems (OUQDiffEq) can reuse the identical compilation
tail after their own objective reduction.
"""
function compile_oracle_optimization_problem(
        reduced_objective,
        decision_vars,
        parameters,
        parammap;
        adtype::AbstractADType = SciMLBase.NoAD(),
        kwargs...,
    )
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

function construct_optimization_problem(
        ouq_sys,
        reduction_data::StengerReductionData,
        parammap,
        ::OptimizationLang{Oracle},
        model::Nothing;
        adtype::AbstractADType = SciMLBase.NoAD(),
        kwargs...,
    )
    reduced_objective = reduce_compound_objective(ouq_sys)
    return compile_oracle_optimization_problem(
        reduced_objective,
        reduction_data.decision_vars,
        ouq_sys.parameters,
        parammap;
        adtype,
        kwargs...,
    )
end
