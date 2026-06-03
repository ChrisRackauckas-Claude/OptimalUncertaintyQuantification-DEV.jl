@testset "benchmark spec registry" begin
    specs = problem_specs_for_group(OUQBENCHMARK_GROUP, benchmark_problem_specs())
    @test !isempty(specs)
    @test all(validate_problem_spec, specs)
    @test all(spec -> !isempty(spec.constraints), specs)
    @test all(spec -> !isempty(spec.random_variable_map), specs)
end
