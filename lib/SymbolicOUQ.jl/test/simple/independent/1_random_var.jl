using SymbolicOUQ
using Test
using Symbolics, ModelingToolkit
using OptimizationMOI, Ipopt  

rand_vars = @random_variables begin 
    Independent(θ)
end

constraints = [
    𝔼(θ) ~ 0.0
    𝔼(θ^2) ~ 1.0
    𝔼(θ^3) ~ 0.0
    𝔼(θ^4) ~ 3.0
]

admissible_set = AdmissibleSet(rand_vars, constraints)

ouq_sys = OUQSystem(; objective = 𝔼(θ^2), admissible_set) # JuMP can't handle abs

ouq_prob = OUQProblem(ouq_sys, WinklerExtremalMeasures())


#using Gurobi
#sol = solve(ouq_prob, Gurobi.Optimizer())

@named optprob = expand_ouq(prob)

sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> ones(9), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())  
@test sol.objective ≈ -1.0000599450963599 #should be 1.000


cstrs = [
    𝔼(θ,μ) ~ 0
    𝔼(θ^2,μ) ~ 1
    𝔼(θ^3,μ) ~ 0
    𝔼(θ^4,μ) ~ 3
    𝔼(θ^5,μ) ~ 0
    𝔼(θ^6,μ) ~ 15
]

prob = OUQSystem(𝔼(abs(θ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)

sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> ones(13), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())  
@test sol.objective ≈ -0.8880738339165023 #should be 0.8881


cstrs = [
    𝔼(θ,μ) ~ 0
    𝔼(θ^2,μ) ~ 1
    𝔼(θ^3,μ) ~ 0
    𝔼(θ^4,μ) ~ 3
    𝔼(θ^5,μ) ~ 0
    𝔼(θ^6,μ) ~ 15
    𝔼(θ^7,μ) ~ 0
    𝔼(θ^8,μ) ~ 105
]

prob = OUQSystem(𝔼(abs(θ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)

sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> ones(17), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())  
@test sol.objective ≈ -0.88792225846697 #should be 0.8881

cstrs = [
    𝔼(θ,μ) ~ 0
    𝔼(θ^2,μ) ~ 1
    𝔼(θ^3,μ) ~ 0
    𝔼(θ^4,μ) ~ 3
    𝔼(θ^5,μ) ~ 0
    𝔼(θ^6,μ) ~ 15
    𝔼(θ^7,μ) ~ 0
    𝔼(θ^8,μ) ~ 105
    𝔼(θ^9,μ) ~ 0
    𝔼(θ^10,μ) ~ 945
]

prob = OUQSystem(𝔼(abs(θ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)

sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> ones(21), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())  
@test sol.objective ≈ -0.8560680530843632