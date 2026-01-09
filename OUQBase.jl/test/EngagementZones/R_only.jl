using Symbolics, ModelingToolkit
using OUQBase
using Test
using JuMP, Gurobi


# Case1: R is independent
rand_vars = @random_variables begin
    Independent(R, bounds = (0.9, 1.3))
end

μ = 0.7
r = 0.15
ϕ = pi/4.0
x_b = 1 
y_b = 1  


constraints = [
    𝔼(R) ~ 1.2
    𝔼(R^2) ~ 1.2^2 + 0.01
]

admissible_set = AdmissibleSet(rand_vars, constraints)

# Single case: 
pars = @parameters begin
    #x = 0.0, [bounds = (0.0, 1.0)]
    #y = 0.0, [bounds = (0.0, 1.0)]
end

x = 0.0
y = 0.0


objective_f = (x - x_b + μ*R*cos(ϕ))^2 + (y - y_b + μ*R*sin(ϕ))^2 - (R - r)^2

objective_probability = ℙ(objective_f ≲ 0.0) 


#= ouq_sys_probability_canonical_moments = OUQSystem(; objective = objective_probability, admissible_set, reduction_alg = StengerCanonicalMoments(; support_alg = PolyRootsSupportAlg(), weight_alg = PolyWeightAlg()), parameters = pars)
ouq_prob = OUQProblem(ouq_sys_probability_canonical_moments, OptimizationModel(), Oracle())
sol = solve(
            ouq_prob.optim_model,
            BBO_adaptive_de_rand_1_bin_radiuslimited();
            maxiters = 100,
            maxtime = 10.0,
            verbose = true,
            ) =#

######################### JuMP Gurobi #########################################################

ouq_sys_probability_winkler = OUQSystem(;
    objective = objective_probability,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
    parameters = pars,
)

ouq_prob = OUQProblem(ouq_sys_probability_winkler, JuMPModel(), Symbolic())
solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)
set_optimizer(ouq_prob.optim_model, solver)
optimize!(ouq_prob.optim_model)
solution_summary(ouq_prob.optim_model)
@show objective_value = objective_value(ouq_prob.optim_model)