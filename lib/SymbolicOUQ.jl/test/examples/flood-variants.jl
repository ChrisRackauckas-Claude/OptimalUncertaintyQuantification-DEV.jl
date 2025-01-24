using SymbolicOUQ
using SafeTestsets
using Symbolics, ModelingToolkit
using OptimizationMOI, Ipopt 


Symbolics.@variables begin 
    Zᵥ, [bounds=(49,51)]
end

μ = measure([Zᵥ])

cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
]

H(Q, Kₛ, Zₘ, Zᵥ) = (Q/(300*Kₛ*sqrt((Zₘ - Zᵥ)/5000)))^(3//5)
H(Zᵥ) = H(500, 30, 54.5, Zᵥ)
prob = OUQSystem(𝔼(H(Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)

using OptimizationMOI, Ipopt    

sys = complete(optprob)
#probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(2), [], cons_j=true, cons_h=true, grad = true, hess = true)
#solve(probs, Ipopt.Optimizer())  

optprob = expand_ouq(prob; name=:optprob, enable_canonical_moments=false)
sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(3), [], cons_j=true, cons_h=true, grad = true, hess = true)
np = solve(probs, Ipopt.Optimizer())

μ = measure([Zᵥ])
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    𝔼(Zᵥ^2,μ) ~ 7501/3
]

H(Q, Kₛ, Zₘ, Zᵥ) = (Q/(300*Kₛ*sqrt((Zₘ - Zᵥ)/5000)))^(3//5)
H(Zᵥ) = H(500, 30, 54.5, Zᵥ)
prob = OUQSystem(𝔼(H(Zᵥ),μ), AdmissableSet(μ, cstrs))

#= optprob = expand_ouq(prob; name=:optprob)
sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(3), [], cons_j=true, cons_h=true, grad = true, hess = true)
np = solve(probs, Ipopt.Optimizer()) =#

optprob = expand_ouq(prob; name=:optprob, enable_canonical_moments=false)
sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(5), [], cons_j=true, cons_h=true, grad = true, hess = true)
np = solve(probs, Ipopt.Optimizer())

using DomainSets
μ = measure([Zᵥ])
cstrs = [
    𝔼(Zᵥ,μ) ∈ Interval(49.5,50.5)
]
prob = OUQSystem(𝔼(H(Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)

sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(3), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())


Symbolics.@variables begin 
    Zᵥ, [bounds=(50,51)]
    Q, [bounds=(160,3580)]
end
H(Q, Zᵥ) = H(Q, 30, 54.5, Zᵥ)

μ = measure([Zᵥ,Q]; dependency=((Zᵥ,),(Q,)))
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    𝔼(Q,μ) ∈ Interval(1300.42,1340.42)
]
prob = OUQSystem(𝔼(H(Q, Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob; enable_canonical_moments=false)
sys = complete(optprob)
@test length(unknowns(sys)) == 6
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(length(unknowns(sys))), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())


Symbolics.@variables begin 
    Zᵥ, [bounds=(50,51)]
    Q, [bounds=(160,3580)]
end
H(Q, Zᵥ) = H(Q, 30, 54.5, Zᵥ)

μ = measure([Zᵥ,Q]; dependency=((Zᵥ,Q,),))
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    𝔼(Q,μ) ∈ Interval(1300.42,1340.42)
]
prob = OUQSystem(𝔼(H(Q, Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob; enable_canonical_moments=false)
sys = complete(optprob)
@test length(unknowns(sys)) == 8
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(length(unknowns(sys))), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())


Symbolics.@variables begin 
    Zᵥ, [bounds=(49,51)]
    Q, [bounds=(160,3580)]
end
μ = measure([Q, Zᵥ], dependency=((Q,),(Zᵥ,)))
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    𝔼(Zᵥ^2,μ) ~ 7501/3
    𝔼(Q,μ) ~ 1320.32
    #𝔼(Q^2,μ) ~ 2.1632e6
]

prob = OUQSystem(𝔼(H(Q, Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)
sys = complete(optprob)
@test length(unknowns(sys)) == 8
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(length(unknowns(sys))), [], cons_j=true, cons_h=true, grad = true, hess = true)
solve(probs, Ipopt.Optimizer())

Symbolics.@variables begin 
    Q, [bounds=(160,3580)]
    Kₛ, [bounds=(12.55,47.45)]
    Zᵥ, [bounds=(49,51)]
    Zₘ, [bounds=(54,55)]
end

μ = measure([Q,Kₛ,Zᵥ,Zₘ]; dependency=((Q,),(Kₛ,),(Zᵥ,),(Zₘ,)))
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    #𝔼(Q,μ) ≲ 1340.42
    #1300.42 ≲ 𝔼(Q,μ)
    𝔼(Q,μ) ∈ Interval(1300.42,1340.42)
]
prob = OUQSystem(𝔼(H(Q, Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)
sys = complete(optprob)
@test length(unknowns(sys)) == 6
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(length(unknowns(sys))), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())

