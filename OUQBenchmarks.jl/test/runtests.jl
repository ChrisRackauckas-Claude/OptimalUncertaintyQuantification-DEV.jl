using Test
using OUQBenchmarks

const OUQBENCHMARK_SUITE = OUQBenchmarkSuite()

include("problems/flood/q_only.jl")
include("problems/flood/full_independent.jl")
include("problems/flood/two_d_independent.jl")
include("problems/flood/full_dependent.jl")
include("problems/engagement_zones.jl")

const OUQBENCHMARK_BUILDERS = collect(values(OUQBENCHMARK_SUITE.benchmarks))

@testset "OUQBenchmarks" begin
    @test !isempty(OUQBENCHMARK_BUILDERS)
    for builder in OUQBENCHMARK_BUILDERS
        @testset "$(builder.id)" begin
            for result in run_ouq_benchmark(builder)
                @test round(result.value; digits = 2) == result.expected
            end
        end
    end
end
