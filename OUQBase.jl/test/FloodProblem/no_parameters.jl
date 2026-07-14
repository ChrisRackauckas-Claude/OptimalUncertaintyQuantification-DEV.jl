# Regression test for the parameter-free path (docs "Getting Started" tutorial).
#
# Every other test constructs `OUQSystem` with an explicit `parameters = pars`, so
# the default `parameters = SciMLBase.NullParameters()` was never exercised and the
# `OptimizationLang{Symbolic}` builders passed NullParameters straight into MTK's
# `OptimizationSystem`, which `collect`s it and threw
# `MethodError: length(::SciMLBase.NullParameters)` on MTK v11 (2026-07-14).
# This file is the tutorial's Q-only flood flow verbatim — no `parameters` kwarg.
using Symbolics, ModelingToolkit
using OUQBase
using Test
using Optimization
using OptimizationMOI, Ipopt

rand_vars_noparams = @random_variables begin
    Independent(Qnp, bounds=(160.0, 3580.0))
end

constraints_noparams = [𝔼(Qnp) ~ 1320.42]

H_noparams = (Qnp / (300 * 30.0 * ((54.5 - 50.0) / 5000)^(0.5)))^(3 / 5)

# Winkler reduction, Symbolic backend (the tutorial's exact combination — this is
# the call that crashed at winkler_optim.jl's OptimizationSystem):
ouq_sys_noparams_winkler = OUQSystem(;
    objective=𝔼(H_noparams),
    constraints=constraints_noparams,
    random_variable_map=rand_vars_noparams,
    reduction_alg=WinklerExtremalMeasures(),
)
ouq_prob_noparams_winkler =
    OUQProblem(ouq_sys_noparams_winkler, OptimizationLang(Symbolic()))
sol_noparams_winkler = solve(
    ouq_prob_noparams_winkler.optim_model,
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0),
)
@test round(sol_noparams_winkler.objective; digits=2) == 2.08

# Stenger reduction, Symbolic backend (covers the second unguarded
# OptimizationSystem call site, canonical_optim.jl; construction only):
ouq_sys_noparams_stenger = OUQSystem(;
    objective=𝔼(H_noparams),
    constraints=constraints_noparams,
    random_variable_map=rand_vars_noparams,
    reduction_alg=StengerCanonicalMoments(),
)
ouq_prob_noparams_stenger =
    OUQProblem(ouq_sys_noparams_stenger, OptimizationLang(Symbolic()))
@test ouq_prob_noparams_stenger.optim_model isa OptimizationProblem
