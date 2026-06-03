@testset "benchmark method matrix" begin
    specs = problem_specs_for_group(OUQBENCHMARK_GROUP, benchmark_problem_specs())
    @test !isempty(specs)

    for spec in specs
        @testset "$(spec.id)" begin
            @test validate_problem_spec(spec)
            for method in spec.methods
                result = construct_benchmark_method(spec, method)
                label = "$(method.objective)/$(method.algorithm)/$(method.backend)"
                if method.expected == :ok
                    @test result.status == :ok
                else
                    @test result.status == :failed
                    @test result.failure == method.expected
                end
                if result.status != :ok && result.failure != method.expected
                    @info "Unexpected benchmark method failure" spec = spec.id method = label err = result.error
                end
            end
        end
    end
end
