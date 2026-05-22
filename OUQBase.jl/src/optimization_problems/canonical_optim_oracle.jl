#=
Oracle transformation procedure

This file is the numeric analogue of `canonical_optim_symbolic.jl`.

The symbolic constructor rewrites an OUQ objective into a symbolic scalar and
then hands that scalar to `OptimizationSystem`. The Oracle constructor keeps
the same mental model, but it stops before expanding the whole objective into a
large symbolic scalar. Instead, it does the expression analysis once and builds
a numerical `objective_f(candidate, ps)`.

Example:

    objective = 𝔼(Q1^2 + Q2)

The objective argument is:

    f = Q1^2 + Q2

`process_expression(f, ouq_sys; ensure_singleton = false)` identifies:

    randvargroups = the random-variable groups used by `f`
    constituent_random_variables = [Q1, Q2]
    expression_domain_measure = the symbolic measure over the input domain

For two independent groups, the expression-domain measure is conceptually:

    ProductDiscreteMeasure([
        DiscreteMeasure([x1_Q1, x2_Q1, x3_Q1], [w1_Q1, w2_Q1, w3_Q1]),
        DiscreteMeasure([x1_Q2, x2_Q2, x3_Q2], [w1_Q2, w2_Q2, w3_Q2]),
    ])

Its support is the Cartesian product:

    [x1_Q1, x1_Q2], [x1_Q1, x2_Q2], [x1_Q1, x3_Q2], ...

The expectation needs an integrand that only understands one support point:

    single_support -> substitute(f, Dict([Q1, Q2] .=> single_support))

The symbolic path can keep the supports and weights symbolic. The Oracle path
must return a number for each optimizer candidate, so it compiles the symbolic
expression-domain measure once using `Symbolics.build_function`. Then the hot
loop inside `objective_f(candidate, ps)` only:

1. calls the compiled measure builder to get the numeric expression-domain
   measure;
2. evaluates `expectation(integrand, numeric_expression_domain_measure)`.

Probability objectives use the same flow, except the integrand evaluates the
condition to a Boolean/indicator value before expectation.
=#

using ModelingToolkit
using SciMLBase

# Normalize numerical expectation results before returning to Optimization.jl.
function numeric_oracle_value(value)
    unwrapped_value = SymbolicUtils.unwrap_const(value)
    unwrapped_value isa Number && return unwrapped_value
    return SymbolicUtils.unwrap_const(Symbolics.evaluate(unwrapped_value, Dict()))
end

# Compile a symbolic measure into a callable. The callable receives the full
# optimizer candidate and returns the numeric measure used by the Oracle
# objective. Product measures are handled recursively through their marginals.
function build_numeric_measure_builder(discrete_measure::DiscreteMeasure, decision_vars)
    support_f = Symbolics.build_function(
        support(discrete_measure),
        decision_vars;
        expression = Val(false),
    )[1]
    weights_f = Symbolics.build_function(
        weights(discrete_measure),
        decision_vars;
        expression = Val(false),
    )[1]
    return candidate -> DiscreteMeasure(support_f(candidate), weights_f(candidate))
end

function build_numeric_measure_builder(product_measure::ProductDiscreteMeasure, decision_vars)
    marginal_builders = [
        build_numeric_measure_builder(marginal, decision_vars)
        for marginal in marginals(product_measure)
    ]

    return candidate -> ProductDiscreteMeasure([
        marginal_builder(candidate)
        for marginal_builder in marginal_builders
    ])
end

# Construct the Stenger canonical-moment Oracle problem using only the generated
# measure path. This follows the symbolic constructor's flow: extract the
# objective argument, analyze its expression-domain measure once, then build an
# `objective_f` whose hot loop only creates numeric measures and integrates.
function construct_optimization_problem(
    ouq_sys,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::Nothing;
    adtype::AbstractADType = SciMLBase.NoAD(),
    kwargs...,
)
    objective = ouq_sys.objective
    decision_vars = reduction_data.decision_vars

    parameter_defaults =
        isa(ouq_sys.parameters, SciMLBase.NullParameters) ? Dict() :
        Dict(parameter => ModelingToolkit.getdefault(parameter) for parameter in ouq_sys.parameters)

    if objective isa ExpectationObjective
        expectation_obj = SymbolicUtils.unwrap_const(SymbolicUtils.unwrap(objective._obj))
        objective_argument = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(expectation_obj)))
        objective_is_probability = false
    elseif objective isa ProbabilityObjective
        probability_obj = SymbolicUtils.unwrap_const(SymbolicUtils.unwrap(objective._obj))
        objective_argument = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(probability_obj)))
        objective_is_probability = true
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    randvargroups, constituent_random_variables, expression_domain_measure = process_expression(objective_argument, ouq_sys; ensure_singleton = false)

    integrand = if objective_is_probability
        (single_support, ps) -> Symbolics.evaluate(
            SymbolicUtils.unwrap_const(
                substitute(
                    objective_argument,
                    merge(
                        Dict(constituent_random_variables .=> single_support),
                        merge(parameter_defaults, anydict(ps)),
                    );
                    fold = Val(true),
                    filterer = ouq_substitute_filter,
                ),
            ),
            Dict(),
        )
    else
        (single_support, ps) -> SymbolicUtils.unwrap_const(
            substitute(
                objective_argument,
                merge(
                    Dict(constituent_random_variables .=> single_support),
                    merge(parameter_defaults, anydict(ps)),
                );
                fold = Val(true),
                filterer = ouq_substitute_filter,
            ),
        )
    end

    numeric_measure_builder = build_numeric_measure_builder(expression_domain_measure, decision_vars)

    function objective_f(candidate, ps)
        numeric_expression_domain_measure = numeric_measure_builder(candidate)

        return numeric_oracle_value(
            expectation(
                single_support -> integrand(single_support, ps),
                numeric_expression_domain_measure,
            ),
        )
    end

    decision_var_bounds = ModelingToolkit.getbounds.(decision_vars)
    lb = first.(decision_var_bounds)
    ub = last.(decision_var_bounds)
    u0 = 0.5 .* (lb .+ ub)

    opt_f = OptimizationFunction(objective_f, adtype)
    opt_prob = OptimizationProblem(opt_f, u0, parammap; lb, ub, kwargs...)
    debug_info = Dict{Symbol,Any}(
        :objective_f => objective_f,
        :decision_vars_cand => u0,
        :parameter_defaults => parameter_defaults,
        :objective_argument => objective_argument,
        :randvargroups => randvargroups,
        :constituent_random_variables => constituent_random_variables,
        :expression_domain_measure => expression_domain_measure,
    )
    return opt_prob, debug_info
end
