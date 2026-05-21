using Symbolics, ModelingToolkit
using OUQBase
using Test
using BenchmarkTools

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

H = (Q / (300 * Kₛ * sqrt((Zₘ - Zᵥ) / 5000)))^(3 / 5)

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

generated_prob = OUQProblem(
    ouq_sys_probability_canonical_moments,
    OptimizationLang(Oracle());
    parammap,
    oracle_formulation = :generated,
)

partitioned_objective_f = partitioned_prob.debug_info[:objective_f]
substitution_objective_f = substitution_prob.debug_info[:objective_f]
generated_objective_f = generated_prob.debug_info[:objective_f]

candidate_length = length(partitioned_prob.debug_info[:decision_vars_cand])
candidates = [
    Symbol(:candidate_, i) =>
        collect(range(0.1 + 0.04 * i, 0.9 - 0.03 * i; length = candidate_length))
    for i in 1:10
]

function benchmark_objective(objective_f, candidate, parammap; samples = 30)
    value = objective_f(candidate, parammap)
    trial = @benchmark $objective_f($candidate, $parammap) samples = samples evals = 1
    estimate = median(trial)
    return (
        value = value,
        time_ns = estimate.time,
        time_s = estimate.time / 1e9,
        memory = estimate.memory,
        allocs = estimate.allocs,
    )
end

results_path = joinpath(@__DIR__, "canonical_oracle_objective_benchmark.txt")

open(results_path, "w") do io
    println(io, "canonical moments oracle objective benchmark")
    println(io, "samples per candidate/formulation: 30")
    println(io, "candidate,formulation,value,median_time_s,median_time_ns,memory_bytes,allocs")

    println("canonical moments oracle objective benchmark")
    println("samples per candidate/formulation: 30")
    println("writing results to: ", results_path)

    for (name, candidate) in candidates
        partitioned = benchmark_objective(partitioned_objective_f, candidate, parammap)
        generated = benchmark_objective(generated_objective_f, candidate, parammap)
        substitution = benchmark_objective(substitution_objective_f, candidate, parammap)

        @test isapprox(partitioned.value, substitution.value; rtol = 1e-8, atol = 1e-8)
        @test isapprox(partitioned.value, generated.value; rtol = 1e-8, atol = 1e-8)

        for (formulation, result) in (
            :partitioned => partitioned,
            :generated => generated,
            :substitution => substitution,
        )
            line = join((
                name,
                formulation,
                result.value,
                result.time_s,
                result.time_ns,
                result.memory,
                result.allocs,
            ), ",")
            println(io, line)
            println(line)
        end
    end
end
