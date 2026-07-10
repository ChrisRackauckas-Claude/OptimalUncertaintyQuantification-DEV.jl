using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using OptimizationBBO

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [𝔼(Q) ~ 1320.42]

Kₛ = 30.0
Zₘ = 54.5
Zᵥ = 50.0

H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

objective_expectation = 𝔼(H)

# Design parameter: 
pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

add_benchmark!(
    OUQBENCHMARK_SUITE,
    OUQBenchmarkBuilder(;
        id = :flood_q_only,
        random_variable_map = rand_vars,
        constraints = constraints,
        objectives = Dict(
            :expectation => objective_expectation,
            :probability => objective_probability,
        ),
        reduction_algs = [
            WinklerExtremalMeasures(),
            StengerCanonicalMoments(),
            StengerCanonicalMoments(;
                support_alg = PolyRootsSupportAlg(),
                weight_alg = PolyWeightAlg(),
            ),
        ],
        backends = [
            OptimizationLang(Oracle()),
            OptimizationLang(Symbolic()),
            JuMPLang(),
        ],
        parameters = pars,
        solver = BBO_adaptive_de_rand_1_bin_radiuslimited(),
        # maxiters=100 under-converges the ℙ×Stenger×BBO combos intermittently
        # (observed 0.18-0.20); 1000 iterations reach 0.17 reliably in seconds.
        solver_kwargs = (; maxiters = 1000, maxtime = 60.0, verbose = false),
        tests = Dict(
            :expectation => 2.08,
            :probability => 0.17,
        ),
        overrides = static_solver_overrides,
    ),
)
