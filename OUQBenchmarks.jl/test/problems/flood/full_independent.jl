using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using OptimizationBBO

# Case2: Q, Kₛ, Zᵥ, and Zₘ are all independent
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
    #=     
        𝔼(Q^3) ~ 4.18e9
        𝔼(Kₛ^3) ~ 31422.3
        𝔼(Zᵥ^3) ~ 125050.0
        𝔼(Zₘ^3) ~ 647569.0/4.0 =#
]

H = (Q / (300 * Kₛ * sqrt((Zₘ - Zᵥ) / 5000)))^(3 / 5)

objective_expectation = 𝔼(H)

# Design parameter: 
pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

objective_probability = ℙ(H ≳ h)

add_benchmark!(
    OUQBENCHMARK_SUITE,
    OUQBenchmarkBuilder(;
        id = :flood_full_independent,
        random_variable_map = rand_vars,
        constraints = constraints,
        objectives = Dict(
            :expectation => objective_expectation,
            :probability => objective_probability,
        ),
        reduction_algs = [
            WinklerExtremalMeasures(),
            StengerCanonicalMoments(),
        ],
        backends = [
            OptimizationLang(Oracle()),
            OptimizationLang(Symbolic()),
            JuMPLang(),
        ],
        parameters = pars,
        solver = BBO_adaptive_de_rand_1_bin_radiuslimited(),
        solver_kwargs = (; maxiters = 100, maxtime = 60.0, verbose = false),
        tests = Dict(:expectation => 2.51),
        overrides = static_solver_overrides,
    ),
)
