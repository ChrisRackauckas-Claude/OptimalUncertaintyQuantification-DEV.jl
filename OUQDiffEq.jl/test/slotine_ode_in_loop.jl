using ModelingToolkit
using OUQBase, OUQDiffEq
using OrdinaryDiffEqRosenbrock
using ModelingToolkit: t_nounits as t, D_nounits as D
using Test
using Optimization, OptimizationBBO
using Symbolics
using DiscreteMeasures

###########################################################
# 1. ODE model definition:
vars = @variables begin
    x(t),
    y(t)
end

pars = @parameters begin
    #d = -0.5
end

model_eqns = [
    D(x) ~ -y - 1.5 * x^2 - 0.5 * x^3 - 0.5,#+ d
    D(y) ~ 3 * x - y
]

@named model = System(model_eqns, t, vars, [])


###########################################################
# 2. Uncertainty information:

rand_vars = @random_variables begin
    Independent(x0, bounds = (0.8, 1.2))
    Independent(y0, bounds = (0.8, 1.2))
end

constraints = [
    𝔼(x0) ~ 1.0
    𝔼(y0) ~ 1.0
#=     𝔼(x0^2) ~ 1.0
    𝔼(y0^2) ~ 1.0 =#
]

objective_probability = ℙ(EvalAt(2.5)(y) ≲ -3.1)
objective_expectation = 𝔼(EvalAt(2.5)(y))

# Pointwise flowmap: solve the ODE per support point — no reachability at all.
u0map = Dict(x => x0, y => y0)
flowmap_alg = PointwiseSolveFlowmapAlgorithm(Rodas5P(); abstol = 1e-8, reltol = 1e-8)
ivp_model = OUQIVPModel(model; u0map, tspan = (0.0, 5.0), flowmap_alg)

###########################################################
# 3. Maximum probability (the old hard-coded -1.0 is replaced by `sense`):

ouq_sys_probability = OUQSystem(;
    objective = objective_probability,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_probability =
    OUQProblem(ouq_sys_probability, OptimizationLang(Oracle()); sense = Optimization.MaxSense)

@time sol_probability = solve(
    ouq_prob_probability.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters = 1000,
    maxtime = 100.0,
    verbose = false,
)
@test 0.0 <= sol_probability.objective <= 1.0
@test sol_probability.objective > 0.2 # BBO reliably reaches ≈0.29 here

# Independent validation at the optimum: materialize the extremal measure
# numerically (compiled supports/weights — the same evaluation route the oracle
# uses) and recompute the probability with direct ODE solves per support point.
reduction_data = ouq_sys_probability.reduction_data
function numeric_measure(discrete_measure, decision_vars, candidate)
    support_f =
        Symbolics.build_function(support(discrete_measure), decision_vars; expression = Val(false))[1]
    weight_f =
        Symbolics.build_function(weights(discrete_measure), decision_vars; expression = Val(false))[1]
    return DiscreteMeasure(float.(support_f(candidate)), float.(weight_f(candidate)))
end
joint_measure = ProductDiscreteMeasure([
    numeric_measure(reduction_data.discrete_measure_map[:_x0], reduction_data.decision_vars, sol_probability.u),
    numeric_measure(reduction_data.discrete_measure_map[:_y0], reduction_data.decision_vars, sol_probability.u),
])
manual_probability = expectation(joint_measure) do support_point
    local_prob = SciMLBase.remake(
        ivp_model.problem;
        u0 = Dict(x => support_point[1], y => support_point[2]),
    )
    ode_sol = SciMLBase.solve(local_prob, Rodas5P(); abstol = 1e-8, reltol = 1e-8)
    (ode_sol(2.5; idxs = y) <= -3.1) ? 1.0 : 0.0
end
@test isapprox(manual_probability, sol_probability.objective; atol = 1e-10)

###########################################################
# 4. Expectation objective (came for free with the evalat_f lowering):

ouq_sys_expectation = OUQSystem(;
    objective = objective_expectation,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_expectation = OUQProblem(ouq_sys_expectation, OptimizationLang(Oracle()))
midpoint_candidate = fill(0.5, length(ouq_prob_expectation.optim_model.u0))
@test isfinite(ouq_prob_expectation.debug_info.objective_f(midpoint_candidate, nothing))

###########################################################
# 5. Compound objective: several EvalAt times and states in one expression:

ouq_sys_compound = OUQSystem(;
    objective = 𝔼(EvalAt(2.5)(y)) + 𝔼(EvalAt(4.0)(y)) + 𝔼(EvalAt(4.5)(x)),
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_compound = OUQProblem(ouq_sys_compound, OptimizationLang(Oracle()))
@test isfinite(ouq_prob_compound.debug_info.objective_f(midpoint_candidate, nothing))

###########################################################
# 6. Mixed initial conditions: x uncertain, y deterministic (the measure is 1-D):

rand_vars_mixed = @random_variables begin
    Independent(x0m, bounds = (0.8, 1.2))
end
constraints_mixed = [𝔼(x0m) ~ 1.0]
ivp_model_mixed =
    OUQIVPModel(model; u0map = Dict(x => x0m, y => 1.0), tspan = (0.0, 5.0), flowmap_alg)
ouq_sys_mixed = OUQSystem(;
    objective = objective_probability,
    model = ivp_model_mixed,
    constraints = constraints_mixed,
    random_variable_map = rand_vars_mixed,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_mixed =
    OUQProblem(ouq_sys_mixed, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
mixed_candidate = fill(0.5, length(ouq_prob_mixed.optim_model.u0))
mixed_value = ouq_prob_mixed.debug_info.objective_f(mixed_candidate, nothing)
@test isfinite(mixed_value)
@test 0.0 <= mixed_value <= 1.0

###########################################################
# 7. Error paths:

# A shared random variable across states works pointwise but must error for
# reachability (the initial set would not be a hyperrectangle):
ivp_model_shared =
    OUQIVPModel(model; u0map = Dict(x => x0m, y => x0m), tspan = (0.0, 5.0), flowmap_alg)
ouq_sys_shared = OUQSystem(;
    objective = objective_probability,
    model = ivp_model_shared,
    constraints = constraints_mixed,
    random_variable_map = rand_vars_mixed,
    reduction_alg = StengerCanonicalMoments(),
)
@test OUQProblem(ouq_sys_shared, OptimizationLang(Oracle())) isa OUQProblem

# Unsupported backend combinations error informatively:
@test_throws "OptimizationLang(Oracle())" OUQProblem(ouq_sys_probability, JuMPLang())
