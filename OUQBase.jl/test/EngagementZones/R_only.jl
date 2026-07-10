using Symbolics, ModelingToolkit
using OUQBase
using Test
using JuMP
using OptimizationBBO
using Optimization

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
    #𝔼(R) ~ Rμ
    #𝔼(R^2) ~ 1.2^2 + 0.00000 # doesn't work
    # 𝔼(R^2) ~ 1.2^2 + 0.00001 # does work
    # 𝔼(R^2) ~ Rμ^2 + 0.001 # works
    # 𝔼(R^2) ~ Rμ^2 + 0.025 # works
    #𝔼(R^2) ~ Rμ^2 + 0.025 # works

    # works but gives negative fitness
    𝔼(R) ~ 1.1
    𝔼(R^2) ~ 1.1^2 + 0.03
]

# Single case: 
pars = @parameters begin
    x = 0.25, [bounds = (-2.0, 2.0)]
    y = 1.25, [bounds = (-2.0, 2.0)]
end


#x = 0.2
#y = 0.0

objective_f = (x - x_b + μ * R * cos(ϕ))^2 + (y - y_b + μ * R * sin(ϕ))^2 - (R + r)^2

objective_probability = ℙ(objective_f ≲ 0.0)
# objective_probability = -1. * ℙ(objective_f ≲ 0.0)


# Ported from the retired AdmissibleSet API: constraints and the random-variable
# map are now passed to OUQSystem directly.
ouq_sys_probability_canonical_moments = OUQSystem(;
    objective=objective_probability,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg=StengerCanonicalMoments(; support_alg=EigvalSupportAlg(), weight_alg=EigvecWeightAlg()),
    parameters=pars,
)
#parammap = Dict()
parammap = Dict(x => 0.25, y => 1.25)
ouq_prob_max = OUQProblem(ouq_sys_probability_canonical_moments, OptimizationLang(Oracle()); sense=Optimization.MaxSense, parammap)
sol_max = solve(
    ouq_prob_max.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    # Evolutionary.CMAES(μ=40, λ=100);
    maxiters=100,
    maxtime=10.0,
    verbose=true,
)


# Minimization Problem: 
#parammap = Dict(x => 2.0, y => 0.0)
parammap = Dict(x => 0.25, y => 1.25)
ouq_prob_min = OUQProblem(ouq_sys_probability_canonical_moments, OptimizationLang(Oracle()); sense=Optimization.MinSense, parammap)

sol_min = solve(
    ouq_prob_min.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    # Evolutionary.CMAES(μ=40, λ=100);
    maxiters=100,
    maxtime=10.0,
    verbose=true,
)



#= @show ouq_prob_max.debug_info.objective_f([0.5, 0.5, 0.5], [])
@show ouq_prob_max.debug_info.objective_f([0.3, 0.3, 0.3], [])
@show ouq_prob_max.debug_info.objective_f([0.1, 0.1, 0.1], [])
@show ouq_prob_max.debug_info.objective_f([0.01, 0.01, 0.01], [])
@show ouq_prob_min.debug_info.objective_f([0.5, 0.5, 0.5], [])
@show ouq_prob_min.debug_info.objective_f([0.3, 0.3, 0.3], [])
@show ouq_prob_min.debug_info.objective_f([0.1, 0.1, 0.1], [])
@show ouq_prob_min.debug_info.objective_f([0.01, 0.01, 0.01], []) =#




#= ouq_prob.debug_info.objective_f(sol.u, [])
ouq_prob.debug_info.objective_f([0.391771, 1.31608e-30, 0.973314], [])

ouq_prob.debug_info.objective_f([0.3917713794486183, 1.3160841869096968e-30, 0.9733144836140134], [])
ouq_prob.debug_info.objective_f([0.3917713794486183, 1.3160841869096968e-20, 0.9733144836140134], [])
ouq_prob.debug_info.objective_f([0.3917713794486183, 1.3160841869096968e-10, 0.9733144836140134], [])
ouq_prob.debug_info.objective_f([0.3917713794486183, 1.3160841869096968e-7, 0.9733144836140134], [])
 =#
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

# Current objective values attained by the oracle optimization problems.
@test round(sol_max.objective; digits=2) == 1.0
@test round(sol_min.objective; digits=2) == 1.0
