using SymbolicOUQ
using SafeTestsets
using Symbolics, ModelingToolkit
using Test

@safetestset "Expectation" begin 
    include("expectations/1_random_var.jl")
    include("expectations/stenger_flood_Q_only.jl")
    include("expectations/canonical_moments/stenger_flood_univariate_Q.jl")
end

@safetestset "Probability" begin 
    include("probability/stenger_flood_Q.jl")
    include("probability/stenger_flood_full_independent.jl")
    include("probability/stenger_flood_full_dependent.jl")
end