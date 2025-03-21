using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [
    𝔼(Q) ~ 1320.42
]

admissible_set = AdmissibleSet(rand_vars, constraints)

Kₛ = 30.0
Zₘ = 54.5
Zᵥ = 50.0

H = (Q/(300*Kₛ*((Zₘ - Zᵥ)/5000)^(0.5)))^(3/5)

objective = 𝔼(H)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = StengerCanonicalMoments())

discrete_measure_map(ouq_sys)[:_Q]
#= (; A, support_alg, weight_alg) = Main._deb_1
@which support_alg(A)
e_val = collect(support_alg(A))
methods(support_alg)
weight_alg(A, e_val)

import Base: nameof
nameof(::typeof(support_alg)) = Symbol("Eigvals result")

p_free_map(ouq_sys)

discrete_measure = discrete_measure_map(ouq_sys)[group_name] =#