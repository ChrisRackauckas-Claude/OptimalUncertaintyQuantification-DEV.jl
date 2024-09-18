using SpatialBranchAndBound
using SafeTestsets

@safetestset "Unconstrained 1D_quartic" begin include("Unconstrained/Oracle_form/1D_quartic_nonconvex.jl")  end
@safetestset "Unconstrained Rosenbrock" begin include("Unconstrained/Oracle_form/rosenbrock_function.jl")  end
