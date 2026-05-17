using Symbolics, ModelingToolkit
using OUQBase
using Test
using NaNMath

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
    𝔼(Q^2) ~ 2.1632e6
    𝔼(Kₛ^2) ~ 949.137
    𝔼(Zᵥ^2) ~ 7501.0 / 3.0
    𝔼(Zₘ^2) ~ 8911.0 / 3.0
]

H = (Q / (300 * Kₛ * NaNMath.sqrt((Zₘ - Zᵥ) / 5000)))^(3 / 5)

pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

ouq_sys_probability_canonical_moments = OUQSystem(;
    objective = objective_probability,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
    parameters = pars,
)

parammap = Dict(h => 3.0)

partitioned_prob = OUQProblem(
    ouq_sys_probability_canonical_moments,
    OptimizationLang(Oracle());
    parammap,
    oracle_formulation = :partitioned,
)

substitution_prob = OUQProblem(
    ouq_sys_probability_canonical_moments,
    OptimizationLang(Oracle());
    parammap,
    oracle_formulation = :substitution,
)

partitioned_objective_f = partitioned_prob.debug_info[:objective_f]
substitution_objective_f = substitution_prob.debug_info[:objective_f]

candidate_length = length(partitioned_prob.debug_info[:decision_vars_cand])
candidates = [
    :low => fill(0.2, candidate_length)
    :mid => fill(0.5, candidate_length)
    :ramp => collect(range(0.15, 0.85; length = candidate_length))
]

function time_objective(objective_f, candidate, parammap; samples = 100)
    value = objective_f(candidate, parammap)
    elapsed = @elapsed begin
        for _ in 1:samples
            value = objective_f(candidate, parammap)
        end
    end
    return value, elapsed / samples
end

println("canonical moments oracle objective benchmark")
println("samples per candidate: 100")
for (name, candidate) in candidates
    partitioned_value, partitioned_time =
        time_objective(partitioned_objective_f, candidate, parammap)
    substitution_value, substitution_time =
        time_objective(substitution_objective_f, candidate, parammap)

    @test isapprox(partitioned_value, substitution_value; rtol = 1e-8, atol = 1e-8)

    println(
        name,
        ": partitioned=",
        partitioned_time,
        "s, substitution=",
        substitution_time,
        "s, speedup=",
        substitution_time / partitioned_time,
        "x, value=",
        partitioned_value,
    )
end
