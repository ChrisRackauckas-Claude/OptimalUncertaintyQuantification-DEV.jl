const ENGAGEMENT_ZONE_OBJECTIVES = [:probability]
const ENGAGEMENT_ZONE_ALGORITHMS = [:winkler, :canonical]
const ENGAGEMENT_ZONE_BACKENDS = [:optimization_oracle, :optimization_symbolic, :jump]

const ENGAGEMENT_ZONE_EXPECTED = let
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}()
    mark_expected!(
        expected,
        :ok,
        ENGAGEMENT_ZONE_OBJECTIVES,
        [:canonical],
        [:optimization_oracle, :optimization_symbolic],
    )
    expected
end

const ENGAGEMENT_ZONE_R_ONLY = let
    rand_vars = @random_variables begin
        # Independent(R, bounds=(0.9, 2.3))
        Independent(R, bounds = (0.9, 1.3))
    end

    μ = 0.7
    r = 0.15
    ϕ = pi / 4.0
    x_b = 1
    y_b = 1

    # WARNING: when random variable bounds and mean are provided the variance is constrained
    # WARNING: we should add in checks/errors to OUQ to make sure that the constraints are feasible
    # FIXME: for many of these examples, the fitness ends up being a large negative number
    Rμ = 1.2
    constraints = [
        #𝔼(R) ~ Rμ
        #𝔼(R^2) ~ 1.2^2 + 0.00000 # doesn't work
        # 𝔼(R^2) ~ 1.2^2 + 0.00001 # does work
        # 𝔼(R^2) ~ Rμ^2 + 0.001 # works
        # 𝔼(R^2) ~ Rμ^2 + 0.025 # works
        #𝔼(R^2) ~ Rμ^2 + 0.025 # works

        # works but gives negative fitness
        𝔼(R) ~ 1.1
        𝔼(R^2) ~ 1.1^2 + 0.03
    ]

    pars = @parameters begin
        x = 0.25, [bounds = (-2.0, 2.0)]
        y = 1.25, [bounds = (-2.0, 2.0)]
    end

    objective_f =
        (x - x_b + μ * R * cos(ϕ))^2 +
        (y - y_b + μ * R * sin(ϕ))^2 -
        (R + r)^2

    OUQBenchmarkProblemSpec(
        :engagement_zone_r_only,
        :engagement_zones,
        rand_vars,
        constraints,
        Dict(:probability => ℙ(objective_f ≲ 0.0)),
        pars,
        Dict{Symbol,Any}(:default => Dict(x => 0.25, y => 1.25)),
        Dict{Symbol,Any}(
            :winkler => WinklerExtremalMeasures(),
            :canonical => StengerCanonicalMoments(;
                support_alg = EigvalSupportAlg(),
                weight_alg = EigvecWeightAlg(),
            ),
        ),
        benchmark_method_matrix(;
            objectives = ENGAGEMENT_ZONE_OBJECTIVES,
            algorithms = ENGAGEMENT_ZONE_ALGORITHMS,
            backends = ENGAGEMENT_ZONE_BACKENDS,
            expected = ENGAGEMENT_ZONE_EXPECTED,
        ),
        Dict{Symbol,Any}(:probability_solution_digits2 => 1.0),
        Set([:engagement_zones, :fast, :independent]),
        [
            "Random variable bounds and mean can make the variance constraint infeasible.",
            "Some historical engagement-zone examples produced negative fitness values.",
        ],
    )
end

"""
    engagement_zone_problem_specs()

Return all migrated engagement-zone benchmark problem specs. Exploratory sweeps
remain opt-in and are not part of the default construction matrix.
"""
engagement_zone_problem_specs() = [ENGAGEMENT_ZONE_R_ONLY]
