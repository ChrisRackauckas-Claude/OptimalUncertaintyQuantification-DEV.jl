#=
Oracle transformation procedure

This file is the numeric analogue of `canonical_optim_symbolic.jl`.

The shared objective reducer rewrites an OUQ objective into a symbolic scalar.
The symbolic constructor hands that scalar to `OptimizationSystem`; the Oracle
constructor compiles the same scalar to a numerical `objective_f(candidate, ps)`.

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

The symbolic path keeps this reduced objective symbolic. The Oracle path calls
`Symbolics.build_function` on the reduced objective, so the hot loop inside
`objective_f(candidate, ps)` only:

1. prepares parameter values, if any;
2. calls the compiled objective evaluator.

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

# Construct the Stenger canonical-moment Oracle problem by reusing the symbolic
# objective reduction, then compiling the reduced scalar objective.
function construct_optimization_problem(
    ouq_sys,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    model::Nothing;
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

        (candidate, ps) -> numeric_oracle_value(objective_eval(candidate))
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
            return numeric_oracle_value(objective_eval(candidate, parameter_values))
        end
    end

    decision_var_bounds = ModelingToolkit.getbounds.(decision_vars)
    lb = first.(decision_var_bounds)
    ub = last.(decision_var_bounds)
    u0 = 0.5 .* (lb .+ ub)

    opt_f = OptimizationFunction(objective_f, adtype)
    opt_prob = OptimizationProblem(opt_f, u0, parammap; lb, ub, kwargs...)
    debug_info = Dict{Symbol,Any}(
        :objective_f => objective_f,
        :reduced_objective => reduced_objective,
        :decision_vars_cand => u0,
        :parameter_defaults => parameter_defaults,
    )
    return opt_prob, debug_info
end
