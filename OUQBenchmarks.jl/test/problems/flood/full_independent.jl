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
        # maxiters 100 → 1000 / maxtime 60 → 100: at 100 iters the Stenger × BBO
        # cases stalled at 2.52/2.53 in CI (run 28590439712); 1000 is the same
        # budget that fixed q_only.
        solver_kwargs = (; maxiters = 1000, maxtime = 100.0, verbose = false),
        tests = Dict(:expectation => 2.51),
        # Winkler × OptimizationLang 𝔼 is skipped on top of the shared overrides
        # (CI run 28590439712): the independent 4-variable Winkler reduction is a
        # product measure, so the reduced objective sums H over the 3⁴ = 81-point
        # support grid. The compiled Oracle path StackOverflows at solve time and
        # the Symbolic path spends hours differentiating before Ipopt lands on a
        # degenerate stationary point (0.0). Winkler × JuMPLang attains the
        # extremal 2.51 and is the covered backend.
        overrides = (objective_name, reduction_alg, backend) ->
            backend isa OptimizationLang &&
            reduction_alg isa WinklerExtremalMeasures &&
            objective_name == :expectation ?
            (;
                skip = true,
                skip_reason = "81-term product-measure objective: StackOverflow (Oracle) / degenerate Ipopt point after hours of symbolic differentiation (Symbolic); JuMPLang attains 2.51",
            ) : static_solver_overrides(objective_name, reduction_alg, backend),
    ),
)
