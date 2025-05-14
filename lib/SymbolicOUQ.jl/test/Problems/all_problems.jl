using OrderedCollections

expectation_winkler_problems = OrderedDict()
expectation_canonical_moments_problems = OrderedDict()
expectation_canonical_moments_problems_analytic = OrderedDict()
probability_winkler_problems = OrderedDict()
probability_canonical_moments_problems = OrderedDict()
probability_canonical_moments_problems_analytic = OrderedDict()
expectation_solutions = OrderedDict()
probability_solutions = OrderedDict()


@info "Adding 1 random var"
include("1_random_var.jl")

#= @info "Adding BMI"
include("BMI.jl") =#

@info "Adding Flood Q_only"
include("FloodProblem/Q_only.jl")

@info "Adding Flood 2D"
include("FloodProblem/2D_independent.jl")

@info "Adding Flood full independent"
include("FloodProblem/full_independent.jl")

@info "Adding Flood full dependent"
include("FloodProblem/full_dependent.jl")

