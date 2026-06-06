@testset "benchmark method matrix" begin
    builders = benchmark_builders_for_group(OUQBENCHMARK_GROUP, OUQBENCHMARK_BUILDERS)
    @test !isempty(builders)

    for builder in builders
        @testset "$(builder.id)" begin
            @test validate_benchmark_builder(builder)
            for run in builder.runs
                result = construct_benchmark_run(builder, run)
                label = "$(run.objective)/$(run.reduction_alg)/$(run.backend)"
                if run.expected == :ok
                    @test result.status == :ok
                else
                    @test result.status == :failed
                    @test result.failure == run.expected
                end
                if result.status != :ok && result.failure != run.expected
                    @info "Unexpected benchmark method failure" builder = builder.id run = label err = result.error
                end
            end
        end
    end
end
