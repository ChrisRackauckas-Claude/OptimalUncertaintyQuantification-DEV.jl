μ = measure([Zᵥ])

Symbolics.@variables begin 
    Zᵥ, [bounds=(49,51)]
end
cstrs = [
    𝔼x(Zᵥ,μ) ~ 50.0
]

prob = OUQSystem(𝔼x(H(Zᵥ),μ), AdmissableSet(μ, cstrs))