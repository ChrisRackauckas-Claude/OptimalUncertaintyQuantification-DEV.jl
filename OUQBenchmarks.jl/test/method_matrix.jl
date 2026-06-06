@testset "benchmark method matrix" begin
    @test !isempty(OUQBENCHMARK_BUILDERS)

    for builder in OUQBENCHMARK_BUILDERS
        @testset "$(builder.id)" begin
            @test validate_benchmark_builder(builder)
            for case in builder.cases
                result = construct_benchmark_case(builder, case)
                label = "$(case.objective)/$(case.reduction_alg)/$(case.backend)"
                if case.expected == :ok
                    @test result.status == :ok
                else
                    @test result.status == :failed
                    @test result.failure == case.expected
                end
                if result.status != :ok && result.failure != case.expected
                    @info "Unexpected benchmark method failure" builder = builder.id case = label err = result.error
                end
            end
        end
    end
end
