using SymbolicOUQ
using SafeTestsets

@safetestset "Measures" begin include("measures.jl")  end
@safetestset "Examples/Flood-Variants" begin include("examples/flood-variants.jl") end