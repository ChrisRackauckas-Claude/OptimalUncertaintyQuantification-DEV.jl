#= using SymbolicOUQ
using Test
using Symbolics, ModelingToolkit

# Declare the random variables:
random_variables = Symbolics.@variables begin 
    a, [bounds = (-1.0, 1.0)]
    b, [bounds = (-10.0, 10.0)]
    c, [bounds = (5.0, 15.0)]
    d, [bounds = (-40.0, 1.0)]
end

@named μ = SymbolicMeasure(random_variables)

# Specify the information constraints: 
constraints = [
    𝔼(a, μ) ~ 0.0
    𝔼(b, μ) ~ 0.0
    𝔼(c, μ) ~ 10.0
    𝔼(d, μ) ~ -20.0
]

admissible_set = AdmissibleSet(μ, constraints)

((a,),(b,),(c,),(d,)) |> typeof
((a,b), (c,d)) |> typeof
# Specify whether random variables are independent or dependent
μ = measure([a, b, c, d]; dependency=((a,b,c,d),))


cstrs = [
    𝔼(θ,μ) ~ 0
    𝔼(θ^2,μ) ~ 1
    𝔼(θ^3,μ) ~ 0
    𝔼(θ^4,μ) ~ 3
]

prob = OUQSystem(𝔼(abs(θ),μ), AdmissableSet(μ, cstrs))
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
 =#