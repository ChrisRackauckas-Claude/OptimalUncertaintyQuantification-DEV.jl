# Mixed initial conditions: some states start at random variables (declared via
# @random_variables), others at deterministic numbers or MTK defaults — on both
# flowmap algorithms. The measure is induced by the uncertain entries only.
using ModelingToolkit
using OUQBase, OUQDiffEq
using TaylorModels, ReachabilityAnalysis
using OrdinaryDiffEqRosenbrock
using ModelingToolkit: t_nounits as t, D_nounits as D
using Test
using Optimization, OptimizationBBO
using Symbolics
using DiscreteMeasures

vars = @variables begin
    x(t),
    y(t)
end
model_eqns = [
    D(x) ~ -y - 1.5 * x^2 - 0.5 * x^3 - 0.5,
    D(y) ~ 3 * x - y
]
@named model = System(model_eqns, t, vars, [])

rand_vars = @random_variables begin
    Independent(x0mix, bounds = (0.8, 1.2))
end
constraints = [𝔼(x0mix) ~ 1.0]
objective_probability = ℙ(EvalAt(2.5)(y) ≲ -3.1)
objective_expectation = 𝔼(EvalAt(2.5)(y))

pointwise_alg = PointwiseSolveFlowmapAlgorithm(Rodas5P(); abstol = 1e-8, reltol = 1e-8)

###########################################################
# 1. Pointwise, x uncertain / y fixed at 1.0: solve the max-probability problem
#    and validate the optimum independently (direct ODE solves with BOTH initial
#    conditions set explicitly — no reliance on the implementation's partial
#    remake).
ivp_mixed = OUQIVPModel(
    model;
    u0map = Dict(x => x0mix, y => 1.0),
    tspan = (0.0, 5.0),
    flowmap_alg = pointwise_alg,
)
ouq_sys_mixed = OUQSystem(;
    objective = objective_probability,
    model = ivp_mixed,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_mixed =
    OUQProblem(ouq_sys_mixed, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
# One uncertain variable with one moment constraint → two free canonical moments:
@test length(ouq_prob_mixed.optim_model.u0) == 2

sol_mixed = solve(
    ouq_prob_mixed.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters = 500,
    maxtime = 100.0,
    verbose = false,
)
@test 0.0 <= sol_mixed.objective <= 1.0

reduction_data = ouq_sys_mixed.reduction_data
function numeric_measure(discrete_measure, decision_vars, candidate)
    support_f =
        Symbolics.build_function(support(discrete_measure), decision_vars; expression = Val(false))[1]
    weight_f =
        Symbolics.build_function(weights(discrete_measure), decision_vars; expression = Val(false))[1]
    return DiscreteMeasure(float.(support_f(candidate)), float.(weight_f(candidate)))
end
measure_x0 = numeric_measure(
    reduction_data.discrete_measure_map[:_x0mix],
    reduction_data.decision_vars,
    sol_mixed.u,
)
manual_mixed = expectation(measure_x0) do x0_value
    local_prob =
        SciMLBase.remake(ivp_mixed.problem; u0 = Dict(x => x0_value, y => 1.0))
    ode_sol = SciMLBase.solve(local_prob, Rodas5P(); abstol = 1e-8, reltol = 1e-8)
    (ode_sol(2.5; idxs = y) <= -3.1) ? 1.0 : 0.0
end
@test isapprox(manual_mixed, sol_mixed.objective; atol = 1e-10)

###########################################################
# 2. The deterministic entry is honored: the same candidate measure gives a
#    different 𝔼[y(2.5)] when y(0) is fixed at a different value.
function mixed_expectation_problem(y0_value)
    ivp = OUQIVPModel(
        model;
        u0map = Dict(x => x0mix, y => y0_value),
        tspan = (0.0, 5.0),
        flowmap_alg = pointwise_alg,
    )
    sys = OUQSystem(;
        objective = objective_expectation,
        model = ivp,
        constraints,
        random_variable_map = rand_vars,
        reduction_alg = StengerCanonicalMoments(),
    )
    return OUQProblem(sys, OptimizationLang(Oracle()))
end
midpoint_candidate = [0.5, 0.5]
expectation_y0_one = mixed_expectation_problem(1.0).debug_info.objective_f(midpoint_candidate, nothing)
expectation_y0_low = mixed_expectation_problem(0.8).debug_info.objective_f(midpoint_candidate, nothing)
@test isfinite(expectation_y0_one) && isfinite(expectation_y0_low)
@test !isapprox(expectation_y0_one, expectation_y0_low; atol = 1e-3)

###########################################################
# 3. MTK-default fallback: a state absent from u0map takes its system default.
#    With y2(0) defaulting to 1.0 this must reproduce the explicit y => 1.0 value.
vars_default = @variables begin
    x2(t)
    y2(t) = 1.0
end
model_eqns_default = [
    D(x2) ~ -y2 - 1.5 * x2^2 - 0.5 * x2^3 - 0.5,
    D(y2) ~ 3 * x2 - y2
]
@named model_default = System(model_eqns_default, t, vars_default, [])
ivp_default = OUQIVPModel(
    model_default;
    u0map = Dict(x2 => x0mix),
    tspan = (0.0, 5.0),
    flowmap_alg = pointwise_alg,
)
ouq_sys_default = OUQSystem(;
    objective = 𝔼(EvalAt(2.5)(y2)),
    model = ivp_default,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_default = OUQProblem(ouq_sys_default, OptimizationLang(Oracle()))
expectation_default =
    ouq_prob_default.debug_info.objective_f(midpoint_candidate, nothing)
@test isapprox(expectation_default, expectation_y0_one; atol = 1e-8)

###########################################################
# 4. Reachability with a mixed initial set (zero-radius deterministic dimension):
#    constructs, evaluates, and upper-bounds the pointwise probability everywhere.
reach_alg = ReachabilityFlowmapAlgorithm(TMJets(abstol = 1e-4, orderT = 4, orderQ = 2, adaptive = true))
ivp_mixed_reach = OUQIVPModel(
    model;
    u0map = Dict(x => x0mix, y => 1.0),
    tspan = (0.0, 5.0),
    flowmap_alg = reach_alg,
)
ouq_sys_mixed_reach = OUQSystem(;
    objective = objective_probability,
    model = ivp_mixed_reach,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_mixed_reach = OUQProblem(
    ouq_sys_mixed_reach,
    OptimizationLang(Oracle());
    sense = Optimization.MaxSense,
)
for candidate in ([0.2, 0.2], [0.5, 0.5], [0.8, 0.8], collect(sol_mixed.u))
    probability_reach = ouq_prob_mixed_reach.debug_info.objective_f(candidate, nothing)
    probability_pointwise = ouq_prob_mixed.debug_info.objective_f(candidate, nothing)
    @test 0.0 <= probability_reach <= 1.0
    @test probability_reach >= probability_pointwise - 1e-12
end
