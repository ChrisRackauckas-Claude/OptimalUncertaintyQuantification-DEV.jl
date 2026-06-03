const FLOOD_BACKENDS = [:optimization_oracle, :optimization_symbolic, :jump]
const FLOOD_OBJECTIVES = [:expectation, :probability]
const FLOOD_INDEPENDENT_ALGORITHMS = [:winkler, :canonical, :canonical_analytic]

const FLOOD_INDEPENDENT_EXPECTED = let
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}()
    mark_expected!(
        expected,
        :ok,
        FLOOD_OBJECTIVES,
        [:canonical, :canonical_analytic],
        [:optimization_oracle, :optimization_symbolic],
    )
    expected
end

const FLOOD_DEPENDENT_EXPECTED = let
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}()
    mark_expected!(
        expected,
        :unsupported,
        FLOOD_OBJECTIVES,
        [:canonical],
        FLOOD_BACKENDS,
    )
    expected
end

const FLOOD_Q_ONLY = let
    rand_vars = @random_variables begin
        Independent(Q, bounds = (160.0, 3580.0))
    end

    constraints = [𝔼(Q) ~ 1320.42]

    Kₛ = 30.0
    Zₘ = 54.5
    Zᵥ = 50.0
    H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

    pars = @parameters begin
        h = 2.0, [bounds = (2.0, 4.0)]
    end

    OUQBenchmarkProblemSpec(
        :flood_q_only,
        :flood,
        rand_vars,
        constraints,
        Dict(:expectation => 𝔼(H), :probability => ℙ(H ≳ h)),
        pars,
        Dict{Symbol,Any}(:default => nothing),
        Dict{Symbol,Any}(
            :winkler => WinklerExtremalMeasures(),
            :canonical => StengerCanonicalMoments(),
            :canonical_analytic => StengerCanonicalMoments(;
                support_alg = PolyRootsSupportAlg(),
                weight_alg = PolyWeightAlg(),
            ),
        ),
        benchmark_method_matrix(;
            objectives = FLOOD_OBJECTIVES,
            algorithms = FLOOD_INDEPENDENT_ALGORITHMS,
            backends = FLOOD_BACKENDS,
            expected = FLOOD_INDEPENDENT_EXPECTED,
        ),
        Dict{Symbol,Any}(
            :expectation_solution_digits2 => 2.08,
            :probability_solution_digits2 => 0.17,
        ),
        Set([:fast, :flood, :independent]),
        String[],
    )
end

const FLOOD_FULL_INDEPENDENT = let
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

    # The old OUQBase script used NaNMath here while investigating invalid
    # regions. The benchmark spec keeps the mathematical flood expression and
    # leaves numerical safety choices to solver profiles.
    H = (Q / (300 * Kₛ * sqrt((Zₘ - Zᵥ) / 5000)))^(3 / 5)

    pars = @parameters begin
        h = 2.0, [bounds = (2.0, 4.0)]
    end

    OUQBenchmarkProblemSpec(
        :flood_full_independent,
        :flood,
        rand_vars,
        constraints,
        Dict(:expectation => 𝔼(H), :probability => ℙ(H ≳ h)),
        pars,
        Dict{Symbol,Any}(:default => nothing, :h3 => Dict(h => 3.0)),
        Dict{Symbol,Any}(
            :winkler => WinklerExtremalMeasures(),
            :canonical => StengerCanonicalMoments(),
            :canonical_analytic => StengerCanonicalMoments(;
                support_alg = PolyRootsSupportAlg(),
                weight_alg = PolyWeightAlg(),
            ),
        ),
        benchmark_method_matrix(;
            objectives = FLOOD_OBJECTIVES,
            algorithms = FLOOD_INDEPENDENT_ALGORITHMS,
            backends = FLOOD_BACKENDS,
            expected = FLOOD_INDEPENDENT_EXPECTED,
        ),
        Dict{Symbol,Any}(:expectation_solution_digits2 => 2.51),
        Set([:flood, :independent]),
        String[],
    )
end

const FLOOD_2D_INDEPENDENT = let
    rand_vars = @random_variables begin
        Independent(Q, bounds = (160.0, 3580.0))
        Independent(Kₛ, bounds = (12.55, 47.45))
        Independent(
            [Zᵥ, Zₘ],
            bounds = [
                (49.0, 51.0), # Zᵥ
                (54.0, 55.0), # Zₘ
            ],
        )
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

    H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

    pars = @parameters begin
        h = 2.0, [bounds = (2.0, 4.0)]
    end

    OUQBenchmarkProblemSpec(
        :flood_2d_independent,
        :flood,
        rand_vars,
        constraints,
        Dict(:expectation => 𝔼(H), :probability => ℙ(H ≳ h)),
        pars,
        Dict{Symbol,Any}(:default => nothing),
        Dict{Symbol,Any}(
            :winkler => WinklerExtremalMeasures(),
            # NOTE: Cannot use canonical moments because Zᵥ and Zₘ form a dependent group.
            :canonical => StengerCanonicalMoments(),
        ),
        benchmark_method_matrix(;
            objectives = FLOOD_OBJECTIVES,
            algorithms = [:winkler, :canonical],
            backends = FLOOD_BACKENDS,
            expected = FLOOD_DEPENDENT_EXPECTED,
        ),
        Dict{Symbol,Any}(),
        Set([:flood, :dependent_group]),
        ["Cannot use canonical moments because Zᵥ and Zₘ form a dependent group."],
    )
end

const FLOOD_FULL_DEPENDENT = let
    rand_vars = @random_variables begin
        Independent(
            [Q, Kₛ, Zᵥ, Zₘ],
            bounds = [
                (160.0, 3580.0), # Q
                (12.55, 47.45), # Kₛ
                (49.0, 51.0), # Zᵥ
                (54.0, 55.0), # Zₘ
            ],
        )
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

    H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

    pars = @parameters begin
        h = 2.0, [bounds = (2.0, 4.0)]
    end

    OUQBenchmarkProblemSpec(
        :flood_full_dependent,
        :flood,
        rand_vars,
        constraints,
        Dict(:expectation => 𝔼(H), :probability => ℙ(H ≳ h)),
        pars,
        Dict{Symbol,Any}(:default => nothing),
        Dict{Symbol,Any}(
            :winkler => WinklerExtremalMeasures(),
            # NOTE: Cannot use canonical moments for dependent random_variables.
            :canonical => StengerCanonicalMoments(),
        ),
        benchmark_method_matrix(;
            objectives = FLOOD_OBJECTIVES,
            algorithms = [:winkler, :canonical],
            backends = FLOOD_BACKENDS,
            expected = FLOOD_DEPENDENT_EXPECTED,
        ),
        Dict{Symbol,Any}(:expectation_solution_digits2 => 2.33),
        Set([:flood, :dependent_group]),
        ["Cannot use canonical moments for dependent random_variables."],
    )
end

"""
    flood_problem_specs()

Return all migrated flood benchmark problem specs. These specs preserve the old
OUQBase test problem definitions while leaving construction and solver behavior
to the shared benchmark harness.
"""
flood_problem_specs() = [
    FLOOD_Q_ONLY,
    FLOOD_FULL_INDEPENDENT,
    FLOOD_2D_INDEPENDENT,
    FLOOD_FULL_DEPENDENT,
]
