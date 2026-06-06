@testset "benchmark builders" begin
    builders = benchmark_builders_for_group(OUQBENCHMARK_GROUP, OUQBENCHMARK_BUILDERS)
    @test !isempty(builders)
    @test all(validate_benchmark_builder, builders)
    @test all(builder -> !isempty(builder.constraints), builders)
    @test all(builder -> !isempty(builder.random_variable_map), builders)
end
