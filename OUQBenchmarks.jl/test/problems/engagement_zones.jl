using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using Test
using OptimizationBBO

# Case 1: R is independent.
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

objective_probability = ℙ(objective_f ≲ 0.0)

runs = ouq_method_matrix(;
    objectives = [:probability],
    reduction_algs = [:winkler, :canonical],
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    ok = ouq_cases(;
        objectives = [:probability],
        reduction_algs = [:canonical],
        backends = [:optimization_oracle, :optimization_symbolic],
    ),
)

objectives = (; probability = objective_probability)

reduction_algs = (;
    winkler = WinklerExtremalMeasures(),
    canonical = StengerCanonicalMoments(;
        support_alg = EigvalSupportAlg(),
        weight_alg = EigvecWeightAlg(),
    ),
)

parammaps = (; default = Dict(x => 0.25, y => 1.25))
expectations = (; probability_solution_digits2 = 1.0)
tags = [:engagement_zones, :fast, :independent]
notes = [
    "Random variable bounds and mean can make the variance constraint infeasible.",
    "Some historical engagement-zone examples produced negative fitness values.",
]

OUQBenchmarkBuilder(
    :engagement_zone_r_only,
    :engagement_zones;
    random_variable_map = rand_vars,
    constraints = constraints,
    objectives = objectives,
    reduction_algs = reduction_algs,
    runs = runs,
    parameters = pars,
    parammaps = parammaps,
    expectations = expectations,
    tags = tags,
    notes = notes,
)
