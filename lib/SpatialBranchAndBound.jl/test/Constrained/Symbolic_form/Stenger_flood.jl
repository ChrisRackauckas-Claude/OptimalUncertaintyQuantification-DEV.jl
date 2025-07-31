using ModelingToolkit, Symbolics, OptimizationMOI, Ipopt
using OptimalUncertaintyQuantification

unks = Symbolics.@variables begin
    x[1:2], [bounds=(49.0, 51.0)]
    y[1], [bounds=(0.0, 1.0)]
end
cstrs = [
    y[1] ≲ 1.0
    x[1]*y[1] + x[2]*(1.0 - y[1]) ~ 50.0
]
sys = OptimizationSystem(
    (-1.0 + y[1])*((1.0 / (18.0*sqrt((1/5000)*(54.5 - x[2]))))^(3/5)) -
    y[1]*((1 / (18sqrt((1/5000)*(54.5 - x[1]))))^(3/5)),
    reduce(vcat, Symbolics.scalarize.(unks)),
    [];
    constraints = cstrs,
    name = :sys,
)
sys = structural_simplify(sys)
prob = OptimizationProblem(
    sys,
    unknowns(sys) .=> [50.0, 50.5, 0.25],
    [],
    cons_j = true,
    cons_h = true,
    grad = true,
    hess = true,
)#, nanmath = false)

using OptimalUncertaintyQuantification

ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 12),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol = 1e-2,
)

#ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"

try
    global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
catch e
    @warn "Failed to solve the problem $e"
end
