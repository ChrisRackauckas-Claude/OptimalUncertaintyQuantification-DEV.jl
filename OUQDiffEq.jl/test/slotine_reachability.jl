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

# Root-level (polarity-safe) sense collapse — pr_review.md P1 fix (2026-07-04).
# The per-node collapse applied ONE sense-picked endpoint to every 𝔼/ℙ node,
# which reverses conservatism under negative polarity (max 𝔼(a)-𝔼(b) took
# sup(a)-sup(b) where an upper bound needs sup(a)-inf(b); 1-ℙ(A) resolved A with
# the wrong endpoint). Nodes now stay interval-valued and a single sup/inf is
# applied at the objective root (reduce_dynamic_objective).
using Symbolics
using DiscreteMeasures

# (a) 𝔼-difference compound (negative polarity on the second term) brackets the
#     exact pointwise value from both senses; tolerance = enclosure slack, as in
#     the single-𝔼 bound test above:
compound_diff = 𝔼(EvalAt(2.5)(y)) - 𝔼(EvalAt(4.5)(x))
make_compound(ivp, sense) = OUQProblem(
    OUQSystem(;
        objective = compound_diff,
        model = ivp,
        constraints,
        random_variable_map = rand_vars,
        reduction_alg = StengerCanonicalMoments(),
    ),
    OptimizationLang(Oracle());
    sense,
)
compound_reach_max = make_compound(ivp_model, Optimization.MaxSense)
compound_reach_min = make_compound(ivp_model, Optimization.MinSense)
compound_pw_max = make_compound(ivp_model_pointwise, Optimization.MaxSense)
compound_pw_min = make_compound(ivp_model_pointwise, Optimization.MinSense)
for candidate in ([0.2, 0.2, 0.2, 0.2], [0.5, 0.5, 0.5, 0.5], [0.8, 0.8, 0.8, 0.8])
    e_exact = compound_pw_max.debug_info.objective_f(candidate, nothing)
    e_lower = compound_reach_min.debug_info.objective_f(candidate, nothing)
    e_upper = compound_reach_max.debug_info.objective_f(candidate, nothing)
    @test e_lower <= e_exact + 1e-3
    @test e_exact <= e_upper + 1e-3
    # (b) the pointwise path never manufactures intervals, so its root collapse
    #     is the identity and the sense cannot change the compound VALUE:
    @test compound_pw_min.debug_info.objective_f(candidate, nothing) == e_exact
end

# (c) Discriminating straddle: place the ℙ threshold at the midpoint of one
#     support's y(2.5) enclosure, so possibly > certainly by that support's
#     weight — the regime where the per-node and root collapses actually differ.
straddle_candidate = [0.5, 0.5, 0.5, 0.5]
reduction_data_straddle = ouq_sys.reduction_data
function numeric_measure_straddle(discrete_measure, decision_vars, candidate)
    support_f = Symbolics.build_function(
        support(discrete_measure), decision_vars; expression = Val(false))[1]
    weight_f = Symbolics.build_function(
        weights(discrete_measure), decision_vars; expression = Val(false))[1]
    return DiscreteMeasure(float.(support_f(candidate)), float.(weight_f(candidate)))
end
measure_x0 = numeric_measure_straddle(
    reduction_data_straddle.discrete_measure_map[:_x0],
    reduction_data_straddle.decision_vars, straddle_candidate)
measure_y0 = numeric_measure_straddle(
    reduction_data_straddle.discrete_measure_map[:_y0],
    reduction_data_straddle.decision_vars, straddle_candidate)
straddle_weight = weights(measure_x0)[1] * weights(measure_y0)[1]
@test straddle_weight > 0.01
# The support's enclosure, through the same internals the lowering uses:
ordered_unknowns_s, uncertain_states_s, uncertain_rvs_s, uncertain_positions_s =
    OUQDiffEq.uncertain_initial_conditions(ouq_sys, ivp_model)
evaluator_for_s, _ = OUQDiffEq.build_flowmap_evaluators(
    ivp_model, ivp_model.flowmap_alg, [2.5],
    ordered_unknowns_s, uncertain_states_s, uncertain_positions_s)
support_values = Dict(x0 => support(measure_x0)[1], y0 => support(measure_y0)[1])
u0_values = [support_values[rv] for rv in uncertain_rvs_s]
y_unknown = ordered_unknowns_s[findfirst(
    u -> isequal(Symbolics.wrap(u), y), ordered_unknowns_s)]
support_enclosure = OUQDiffEq.evalat_f(
    2.5, evaluator_for_s(2.5), OUQDiffEq.StateRef(y_unknown), u0_values...)
@test OUQDiffEq.sup(support_enclosure) > OUQDiffEq.inf(support_enclosure)
straddle_threshold =
    (OUQDiffEq.inf(support_enclosure) + OUQDiffEq.sup(support_enclosure)) / 2

make_thr(obj, sense) = OUQProblem(
    OUQSystem(;
        objective = obj,
        model = ivp_model,
        constraints,
        random_variable_map = rand_vars,
        reduction_alg = StengerCanonicalMoments(),
    ),
    OptimizationLang(Oracle());
    sense,
)
leq_thr = ℙ(EvalAt(2.5)(y) ≲ straddle_threshold)
p_possibly_thr = make_thr(leq_thr, Optimization.MaxSense)
p_certainly_thr = make_thr(leq_thr, Optimization.MinSense)
possibly_value = p_possibly_thr.debug_info.objective_f(straddle_candidate, nothing)
certainly_value = p_certainly_thr.debug_info.objective_f(straddle_candidate, nothing)
@test possibly_value - certainly_value >= straddle_weight / 2   # straddle exercised

# (d) Complement identities at the straddling candidate: maximizing 1-ℙ(A) must
#     resolve A with its CERTAINLY endpoint (upper bound of the complement) and
#     minimizing with POSSIBLY — the per-node collapse used the opposite ones,
#     so these fail by ≈ straddle_weight on the pre-fix code:
complement_max = make_thr(1 - leq_thr, Optimization.MaxSense)
complement_min = make_thr(1 - leq_thr, Optimization.MinSense)
@test isapprox(
    complement_max.debug_info.objective_f(straddle_candidate, nothing),
    1 - certainly_value; atol = 1e-9)
@test isapprox(
    complement_min.debug_info.objective_f(straddle_candidate, nothing),
    1 - possibly_value; atol = 1e-9)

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
