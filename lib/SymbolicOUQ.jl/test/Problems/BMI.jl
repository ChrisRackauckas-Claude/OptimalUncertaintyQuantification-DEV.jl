using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test

rand_vars = @random_variables begin
    Independent(h, bounds = (1.5, 1.9))
    Independent(m, bounds = (60.0, 100.0))
end

constraints = [
    𝔼(h) ~ 1.8
    𝔼(m) ~ 80.0
    𝔼(h^2) ~ 3.31
    𝔼(m^2) ~ 6080
]

admissible_set = AdmissibleSet(rand_vars, constraints)

BMI = m/h^2 # Specify the quantity of interest

objective_expectation = 𝔼(BMI)


# Design parameter: 
BMI_upper_condition = 23.0

objective_probability = ℙ(BMI ≳ BMI_upper_condition)

#ENV["JULIA_DEBUG"] = "SymbolicOUQ"
ouq_sys_expectation_winkler = OUQSystem(;
    objective = objective_expectation,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
)
ouq_sys_expectation_canonical_moments = OUQSystem(;
    objective = objective_expectation,
    admissible_set,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_sys_expectation_canonical_moments_analytic = OUQSystem(;
    objective = objective_expectation,
    admissible_set,
    reduction_alg = StengerCanonicalMoments(;
        support_alg = PolyRootsSupportAlg(),
        weight_alg = PolyWeightAlg(),
    ),
)

ouq_sys_probability_winkler = OUQSystem(;
    objective = objective_probability,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
)
ouq_sys_probability_canonical_moments = OUQSystem(;
    objective = objective_probability,
    admissible_set,
    reduction_alg = StengerCanonicalMoments(),
)
ouq_sys_probability_canonical_moments_analytic = OUQSystem(;
    objective = objective_probability,
    admissible_set,
    reduction_alg = StengerCanonicalMoments(;
        support_alg = PolyRootsSupportAlg(),
        weight_alg = PolyWeightAlg(),
    ),
)

isdefined(Main, :expectation_winkler_problems) &&
    push!(expectation_winkler_problems, "BMI" => ouq_sys_expectation_winkler)
isdefined(Main, :expectation_canonical_moments_problems) && push!(
    expectation_canonical_moments_problems,
    "BMI" => ouq_sys_expectation_canonical_moments,
)
isdefined(Main, :expectation_canonical_moments_problems_analytic) && push!(
    expectation_canonical_moments_problems_analytic,
    "BMI" => ouq_sys_expectation_canonical_moments_analytic,
)
isdefined(Main, :expectation_solutions) && push!(expectation_solutions, "BMI" => 2.08)

isdefined(Main, :probability_winkler_problems) &&
    push!(probability_winkler_problems, "BMI" => ouq_sys_probability_winkler)
isdefined(Main, :probability_canonical_moments_problems) && push!(
    probability_canonical_moments_problems,
    "BMI" => ouq_sys_probability_canonical_moments,
)
isdefined(Main, :probability_canonical_moments_problems_analytic) && push!(
    probability_canonical_moments_problems_analytic,
    "BMI" => ouq_sys_probability_canonical_moments_analytic,
)
isdefined(Main, :probability_solutions) && push!(probability_solutions, "BMI" => 0.17)
