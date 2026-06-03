@testset "solver smoke" begin
    specs = filter(spec -> :fast in spec.tags, benchmark_problem_specs())
    @test !isempty(specs)

    # Solver execution stays opt-in for now. The migration establishes a place
    # for solver profiles without making CI pay solver cost before the method
    # construction matrix is stable.
    @test all(spec -> !isempty(spec.methods), specs)
end
