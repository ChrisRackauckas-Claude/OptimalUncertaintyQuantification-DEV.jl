using Symbolics, ModelingToolkit
using SymbolicOUQ

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
    Independent(Kₛ, bounds = (12.55, 47.45))
    Independent(Zᵥ, bounds = (49.0, 51.0))
    Independent(Zₘ, bounds = (54.0, 55.0))
end

constraints = [
    𝔼(Q) ~ 1320.42
    𝔼(Kₛ) ~ 30.0
    𝔼(Zᵥ) ~ 50.0
    𝔼(Zₘ) ~ 54.5
    #=     𝔼(Q^2) ~ 2.1632e6
        𝔼(Kₛ^2) ~ 949.137
        𝔼(Zᵥ^2) ~ 7501.0/3.0
        𝔼(Zₘ^2) ~ 8911.0/3.0 =#
    #=     𝔼(Q^3) ~ 4.18e9
        𝔼(Kₛ^3) ~ 31422.3
        𝔼(Zᵥ^3) ~ 125050.0
        𝔼(Zₘ^3) ~ 647569.0/4.0 =#
]

admissible_set = AdmissibleSet(rand_vars, constraints)

# Design parameter: 
h = 2.0

#Zᵥ = 50.0
#Zₘ = 54.5

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = ℙ(H ≳ h)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = WinklerExtremalMeasures())

ENV["JULIA_DEBUG"] = "SymbolicOUQ"
ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
print(ouq_prob.optim_model)


using Gurobi, JuMP

solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0)#, "OutputFlag" => 0)
set_optimizer(ouq_prob.optim_model, solver)
optimize!(ouq_prob.optim_model)

solution_summary(ouq_prob.optim_model)
