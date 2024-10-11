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
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(3), [], cons_j=true, cons_h=true, grad = true, hess = true)
solve(probs, Ipopt.Optimizer())  


μ = measure([Zᵥ])
cstrs = [
    𝔼(Zᵥ,μ) ~ 50.0
    𝔼(Zᵥ^2,μ) ~ 7501/3
]

H(Q, Kₛ, Zₘ, Zᵥ) = (Q/(300*Kₛ*sqrt((Zₘ - Zᵥ)/5000)))^(3//5)
H(Zᵥ) = H(500, 30, 54.5, Zᵥ)
prob = OUQSystem(𝔼(H(Zᵥ),μ), AdmissableSet(μ, cstrs))
@named optprob = expand_ouq(prob)


sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(5), [], cons_j=true, cons_h=true, grad = true, hess = true)
solve(probs, Ipopt.Optimizer())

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
@named optprob = expand_ouq(prob)
sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(10), [], cons_j=true, cons_h=true, grad = true, hess = true)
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
@named optprob = expand_ouq(prob)
sys = complete(optprob)
probs = OptimizationProblem(sys, unknowns(sys) .=> zeros(8), [], cons_j=true, cons_h=true, grad = true, hess = true)
sol = solve(probs, Ipopt.Optimizer())

