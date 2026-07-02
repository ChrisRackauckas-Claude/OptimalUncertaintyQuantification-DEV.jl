using ModelingToolkit
using TaylorModels
using ReachabilityAnalysis
using OUQBase, OUQDiffEq

using OrdinaryDiffEqRosenbrock
using Plots
using ModelingToolkit: t_nounits as t, D_nounits as D

using Test

using Optimization, OptimizationBBO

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

objective = ℙ(EvalAt(2.5)(y) ≲ -3.1)

# Currently only initial conditions can be uncertain.
u0map = Dict(x => x0, y => y0)
flowmap_alg = ReachabilityFlowmapAlgorithm(TMJets(abstol=1e-4, orderT=4, orderQ=2, adaptive=true))
ivp_model = OUQIVPModel(model; u0map, tspan = (0.0, 5.0), flowmap_alg)

ouq_sys = OUQSystem(;
    objective,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)

# Maximum probability via the `sense` kwarg (the legacy backend hard-coded -1.0):
ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Oracle()); sense = Optimization.MaxSense)

# In the OptimizationBBO_Solver tests package:
@time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 20.0, verbose = false)

@test 0.0 <= sol.objective <= 1.0

# The reachability indicator uses inf(enclosure) for the ≲ condition, so for any
# candidate measure it upper-bounds the exact (pointwise ODE solve) probability:
flowmap_alg_pointwise = PointwiseSolveFlowmapAlgorithm(Rodas5P(); abstol = 1e-8, reltol = 1e-8)
ivp_model_pointwise = OUQIVPModel(model; u0map, tspan = (0.0, 5.0), flowmap_alg = flowmap_alg_pointwise)
ouq_sys_pointwise = OUQSystem(;
    objective,
    model = ivp_model_pointwise,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_pointwise =
    OUQProblem(ouq_sys_pointwise, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
for candidate in ([0.2, 0.2, 0.2, 0.2], [0.5, 0.5, 0.5, 0.5], [0.8, 0.8, 0.8, 0.8], sol.u)
    p_reach = ouq_prob.debug_info.objective_f(candidate, nothing)
    p_pointwise = ouq_prob_pointwise.debug_info.objective_f(candidate, nothing)
    @test p_reach >= p_pointwise - 1e-12
end

# Sense-conservative bracketing: the direction-aware enclosure resolution makes
# the reachability probability bracket the exact (pointwise) one from both
# sides — certainly (min sense) ≤ exact ≤ possibly (max sense) — and flipping
# the inequality direction (≳) flips the ≤-normal-form automatically:
ouq_prob_leq_min =
    OUQProblem(ouq_sys, OptimizationLang(Oracle()); sense = Optimization.MinSense)
objective_geq = ℙ(EvalAt(2.5)(y) ≳ -3.1)
ouq_sys_geq = OUQSystem(;
    objective = objective_geq,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_geq_max =
    OUQProblem(ouq_sys_geq, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
ouq_sys_geq_pointwise = OUQSystem(;
    objective = objective_geq,
    model = ivp_model_pointwise,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_geq_pointwise =
    OUQProblem(ouq_sys_geq_pointwise, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
ouq_prob_geq_min =
    OUQProblem(ouq_sys_geq, OptimizationLang(Oracle()); sense = Optimization.MinSense)

# NOTE on rigor: the conservatism guarantee is relative to the ENCLOSURE. The
# enclosure itself carries ~abstol (1e-4) slack against the true trajectory (the
# PR #51 timeslice-evaluation semantics), so brackets against the exact pointwise
# value are asserted only at candidates whose supports clear the threshold by
# more than the slack — [0.5, 0.8, 0.5, 0.8] puts weight 0.157 on a support whose
# margin is inside the slack band and is exercised by the identities below instead.
for candidate in ([0.2, 0.2, 0.2, 0.2], [0.5, 0.5, 0.5, 0.5], [0.8, 0.8, 0.8, 0.8])
    p_exact_leq = ouq_prob_pointwise.debug_info.objective_f(candidate, nothing)
    @test ouq_prob_leq_min.debug_info.objective_f(candidate, nothing) <= p_exact_leq + 1e-9
    p_exact_geq = ouq_prob_geq_pointwise.debug_info.objective_f(candidate, nothing)
    @test p_exact_geq <= ouq_prob_geq_max.debug_info.objective_f(candidate, nothing) + 1e-9
end

# Slack-immune checks of the resolver wiring, valid at EVERY candidate including
# the straddling one: certainly ≤ possibly, and the complementarity identities
# possibly(≲) + certainly(≳) = 1 = certainly(≲) + possibly(≳) (the same enclosure
# resolved from both directions must partition the mass, up to boundary ties):
for candidate in ([0.2, 0.2, 0.2, 0.2], [0.5, 0.5, 0.5, 0.5], [0.5, 0.8, 0.5, 0.8], [0.8, 0.8, 0.8, 0.8])
    p_possibly_leq = ouq_prob.debug_info.objective_f(candidate, nothing)
    p_certainly_leq = ouq_prob_leq_min.debug_info.objective_f(candidate, nothing)
    p_possibly_geq = ouq_prob_geq_max.debug_info.objective_f(candidate, nothing)
    p_certainly_geq = ouq_prob_geq_min.debug_info.objective_f(candidate, nothing)
    @test p_certainly_leq <= p_possibly_leq + 1e-12
    @test p_certainly_geq <= p_possibly_geq + 1e-12
    @test isapprox(p_possibly_leq + p_certainly_geq, 1.0; atol = 1e-9)
    @test isapprox(p_certainly_leq + p_possibly_geq, 1.0; atol = 1e-9)
end

# 𝔼 objectives bound the exact value the same way (upper bound under MaxSense;
# tolerance an order above the enclosure slack):
ouq_sys_E_reach = OUQSystem(;
    objective = 𝔼(EvalAt(2.5)(y)),
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_E_reach =
    OUQProblem(ouq_sys_E_reach, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
ouq_sys_E_pointwise = OUQSystem(;
    objective = 𝔼(EvalAt(2.5)(y)),
    model = ivp_model_pointwise,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_prob_E_pointwise =
    OUQProblem(ouq_sys_E_pointwise, OptimizationLang(Oracle()); sense = Optimization.MaxSense)
for candidate in ([0.2, 0.2, 0.2, 0.2], [0.5, 0.5, 0.5, 0.5], [0.8, 0.8, 0.8, 0.8])
    e_exact = ouq_prob_E_pointwise.debug_info.objective_f(candidate, nothing)
    e_upper = ouq_prob_E_reach.debug_info.objective_f(candidate, nothing)
    @test e_exact <= e_upper + 1e-3
end

# A shared random variable across states cannot form a hyperrectangular initial
# set — the reachability path must reject it:
rand_vars_shared = @random_variables begin
    Independent(z0, bounds = (0.8, 1.2))
end
ivp_model_shared =
    OUQIVPModel(model; u0map = Dict(x => z0, y => z0), tspan = (0.0, 5.0), flowmap_alg)
ouq_sys_shared = OUQSystem(;
    objective,
    model = ivp_model_shared,
    constraints = [𝔼(z0) ~ 1.0],
    random_variable_map = rand_vars_shared,
    reduction_alg = StengerCanonicalMoments(),
)
@test_throws "hyperrectangle" OUQProblem(ouq_sys_shared, OptimizationLang(Oracle()))
