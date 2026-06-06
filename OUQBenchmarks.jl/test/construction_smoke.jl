@testset "benchmark builders" begin
    @test !isempty(OUQBENCHMARK_BUILDERS)
    @test all(validate_benchmark_builder, OUQBENCHMARK_BUILDERS)
    @test all(builder -> !isempty(builder.constraints), OUQBENCHMARK_BUILDERS)
    @test all(builder -> !isempty(builder.random_variable_map), OUQBENCHMARK_BUILDERS)
end
