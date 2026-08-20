using SciMLTesting
using Test

if get(ENV, "GROUP", "All") == "QA"
    activate_group_env(joinpath(@__DIR__, "qa"))
    include(joinpath(@__DIR__, "qa", "qa.jl"))
else

using OUQBenchmarks

const OUQBENCHMARK_SUITE = OUQBenchmarkSuite()

include("problems/solver_overrides.jl")
include("problems/flood/q_only.jl")
# The two full 4-variable flood cases are excluded from CI for runtime (CI run
# 28590439712: full_independent took 232m56s — its Winkler × OptimizationLang
# paths StackOverflow / spend hours on symbolic differentiation of the 81-term
# product-measure objective; full_dependent took 14m19s). The benchmark files
# are kept working (per-case skips + BBO budgets updated) — re-enable locally by
# uncommenting:
# include("problems/flood/full_independent.jl")
include("problems/flood/two_d_independent.jl")
# include("problems/flood/full_dependent.jl")
include("problems/engagement_zones.jl")

const OUQBENCHMARK_BUILDERS = collect(values(OUQBENCHMARK_SUITE.benchmarks))

@testset "OUQBenchmarks" begin
    @test !isempty(OUQBENCHMARK_BUILDERS)
    for builder in OUQBENCHMARK_BUILDERS
        @testset "$(builder.id)" begin
            for result in run_ouq_benchmark(builder)
                label = "$(result.objective) / $(typeof(result.reduction_alg)) / $(typeof(result.backend))"
                @testset "$label" begin
                    if result.status == :ok
                        rounded_value = round(result.value; digits = 2)
                        # "solved", not "passed": this logs before the value
                        # assertion below, so it only records that the solver
                        # returned a value (CI once logged "passed" for 0.0 vs
                        # an expected 2.51).
                        @info "OUQBenchmark solved" benchmark = result.benchmark objective = result.objective reduction_alg = typeof(result.reduction_alg) backend = typeof(result.backend) value = rounded_value expected = result.expected
                        @test rounded_value == result.expected
                    elseif result.status == :skipped
                        @info "OUQBenchmark skipped" benchmark = result.benchmark objective = result.objective reduction_alg = typeof(result.reduction_alg) backend = typeof(result.backend) reason = result.error
                    else
                        @info "OUQBenchmark failed" benchmark = result.benchmark objective = result.objective reduction_alg = typeof(result.reduction_alg) backend = typeof(result.backend) error = result.error
                        @test false
                    end
                end
            end
        end
    end
end

end
