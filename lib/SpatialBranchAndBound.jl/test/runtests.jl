using OptimalUncertaintyQuantification
using SafeTestsets

@safetestset "Unconstrained 1D_quartic" begin
    include("Unconstrained/Oracle_form/1D_quartic_nonconvex.jl")
end
@safetestset "Unconstrained Rosenbrock" begin
    include("Unconstrained/Oracle_form/rosenbrock_function.jl")
end

@safetestset "Constrained oracle" begin
    include("Constrained/Oracle_form/1D_1constraint.jl")
    include("Constrained/Oracle_form/mathopt1.jl")
    include("Constrained/Oracle_form/Constrained_Rosenbrock.jl")
    include("Constrained/Oracle_form/SimpleTrig.jl")
end

@safetestset "Constrained Symbolic" begin
    include("Constrained/Symbolic_form/Stenger_flood.jl")
    include("Constrained/Symbolic_form/MINLPLIB/ex14_1_5.jl")
    include("Constrained/Symbolic_form/MINLPLIB/st_qpk2.jl")
end
