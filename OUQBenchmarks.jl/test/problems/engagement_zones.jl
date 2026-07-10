using Symbolics, ModelingToolkit
using OUQBase
using OUQBenchmarks
using Optimization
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

add_benchmark!(
    OUQBENCHMARK_SUITE,
    OUQBenchmarkBuilder(;
        id = :engagement_zone_r_only,
        random_variable_map = rand_vars,
        constraints = constraints,
        objectives = Dict(:probability => objective_probability),
        reduction_algs = [
            WinklerExtremalMeasures(),
            StengerCanonicalMoments(;
                support_alg = EigvalSupportAlg(),
                weight_alg = EigvecWeightAlg(),
            ),
        ],
        backends = [
            OptimizationLang(Oracle()),
            OptimizationLang(Symbolic()),
            JuMPLang(),
        ],
        parameters = pars,
        parammap = Dict(x => 0.25, y => 1.25),
        problem_kwargs = (; sense = Optimization.MaxSense),
        solver = BBO_adaptive_de_rand_1_bin_radiuslimited(),
        solver_kwargs = (; maxiters = 100, maxtime = 10.0, verbose = false),
        tests = Dict(:probability => 1.0),
        # The `sense` problem kwarg is silently dropped by the ModelingToolkit
        # kwarg filter in the Symbolic path (would minimize instead of maximize),
        # so that backend is skipped on top of the shared static overrides.
        overrides = (objective_name, reduction_alg, backend) ->
            backend isa OptimizationLang{Symbolic} ?
            (;
                skip = true,
                skip_reason = "MaxSense is not plumbed through the MTK Symbolic path",
            ) : static_solver_overrides(objective_name, reduction_alg, backend),
    ),
)
