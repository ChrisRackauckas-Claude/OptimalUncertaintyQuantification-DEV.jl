using SymbolicOUQ
using SafeTestsets
using Symbolics, ModelingToolkit
using OptimizationMOI, Ipopt    

#@safetestset "Measures" begin include("measures.jl")  end
#@safetestset "Examples/Flood-Variants" begin include("examples/flood-variants.jl") end
@safetestset "Examples/Simple" begin include("examples/simple.jl") end