using Symbolics, ModelingToolkit
using OUQBase
using Test
using JuMP, Gurobi
using OptimizationBBO # maybe this is causing the negative fitness values

using OptimizationEvolutionary
# using OptimizationManopt


# Case1: R is independent
rand_vars = @random_variables begin
    # Independent(R, bounds=(0.9, 2.3))
    Independent(R, bounds=(0.9, 1.3))
end

μ = 0.7
r = 0.15
ϕ = pi / 4.0
x_b = 1
y_b = 1


# WARNING: when random variable bounds and mean are provided the variance is constrained
# WARNING: we should add in checks/errors to OUQ to make sure that the constraints are feasible
# FIXME: for many of these examples, the fitness ends up being a large negative number
Rμ = 1.2
constraints = [
    𝔼(R) ~ Rμ
    # 𝔼(R^2) ~ 1.2^2 + 0.00000 # doesn't work
    # 𝔼(R^2) ~ 1.2^2 + 0.00001 # does work
    # 𝔼(R^2) ~ Rμ^2 + 0.001 # works
    # 𝔼(R^2) ~ Rμ^2 + 0.025 # works
    𝔼(R^2) ~ Rμ^2 + 0.025 # works

    # works but gives negative fitness
    # 𝔼(R) ~ 1.1
    # 𝔼(R^2) ~ 1.1^2 + 0.03
]

admissible_set = AdmissibleSet(rand_vars, constraints)

# Single case: 
pars = @parameters begin
    # x = 0.0, [bounds = (0.0, 1.0)]
    # y = 0.0, [bounds = (0.0, 1.0)]
end

x = -5.0
y = -5.0

x = -0.05
y = 0.0

objective_f = (x - x_b + μ * R * cos(ϕ))^2 + (y - y_b + μ * R * sin(ϕ))^2 - (R - r)^2

objective_probability = ℙ(objective_f ≲ 0.0)
# objective_probability = -1. * ℙ(objective_f ≲ 0.0)


ouq_sys_probability_canonical_moments = OUQSystem(; objective=objective_probability, admissible_set, reduction_alg=StengerCanonicalMoments(; support_alg=PolyRootsSupportAlg(), weight_alg=PolyWeightAlg()), parameters=pars)
ouq_prob = OUQProblem(ouq_sys_probability_canonical_moments, OptimizationModel(), Oracle())
sol = solve(
    ouq_prob.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    # Evolutionary.CMAES(μ=40, λ=100);
    maxiters=100,
    maxtime=10.0,
    verbose=true,
)

ouq_prob.debug_info[:objective_f](sol.u, [])
ouq_prob.debug_info[:objective_f]([0.391771, 1.31608e-30, 0.973314], [])

ouq_prob.debug_info[:objective_f]([0.3917713794486183, 1.3160841869096968e-30, 0.9733144836140134], [])
ouq_prob.debug_info[:objective_f]([0.3917713794486183, 1.3160841869096968e-20, 0.9733144836140134], [])
ouq_prob.debug_info[:objective_f]([0.3917713794486183, 1.3160841869096968e-10, 0.9733144836140134], [])
ouq_prob.debug_info[:objective_f]([0.3917713794486183, 1.3160841869096968e-7, 0.9733144836140134], [])

######################### JuMP Gurobi #########################################################

# ouq_sys_probability_winkler = OUQSystem(;
#     objective = objective_probability,
#     admissible_set,
#     reduction_alg = WinklerExtremalMeasures(),
#     parameters = pars,
# )

# ouq_prob = OUQProblem(ouq_sys_probability_winkler, JuMPModel(), Symbolic())
# solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)
# set_optimizer(ouq_prob.optim_model, solver)
# optimize!(ouq_prob.optim_model)
# solution_summary(ouq_prob.optim_model)
# @show objective_value = objective_value(ouq_prob.optim_model)
# ouq_prob = OUQProblem(ouq_sys_probability_winkler, JuMPModel(), Symbolic())
# solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)
# set_optimizer(ouq_prob.optim_model, solver)
