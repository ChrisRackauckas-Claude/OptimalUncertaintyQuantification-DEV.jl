using CanonicalMoments
using OrderedCollections
using ModelingToolkit
using SciMLBase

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

function construct_optimization_problem(
    ouq_sys,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Symbolic},
    model::Nothing;
    kwargs...,
)
    objective = ouq_sys.objective
    decision_vars = reduction_data.decision_vars
    expression_domain_measure = Ref{Any}(nothing)

    if objective isa ExpectationObjective
        objective_rule = @rule 𝔼(~f) => begin
            _, constituent_random_variables, expression_domain_measure[] =
                process_expression(~f, ouq_sys; ensure_singleton = false)
            expectation(
                single_support -> substitute(
                    ~f,
                    Dict(constituent_random_variables .=> single_support);
                    filterer = ouq_substitute_filter,
                ),
                expression_domain_measure[],
            )
        end
    elseif objective isa ProbabilityObjective
        objective_rule = @rule ℙ(~condition) => begin
            _, constituent_random_variables, expression_domain_measure[] =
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
                expression_domain_measure[],
            )
        end
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    reduced_objective = Symbolics.simplify(
        objective._obj;
        rewriter = SymbolicUtils.Postwalk(
            objective_rule;
            filter = ouq_substitute_filter,
        ),
    )
    @named opt_sys = OptimizationSystem(
        reduced_objective,
        decision_vars,
        ouq_sys.parameters;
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
        reduced_objective = reduced_objective,
        expression_domain_measure = expression_domain_measure[],
    )
    return opt_prob, debug_info
end