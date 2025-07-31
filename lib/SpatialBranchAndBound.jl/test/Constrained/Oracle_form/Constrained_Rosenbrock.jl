using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff

rosenbrock(x, p) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2
xL = [-1.0, -1.0]
xU = [1.0, 1.0]
x0 = (xL .+ xU) ./ 2.0
_p = [1.0, 1.0]

cons(res, x, p) = (res .= [x[1]^2 + x[2]^2, x[1] * x[2]])

opt_f = OptimizationFunction(rosenbrock, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(
    opt_f,
    x0,
    _p,
    lb = xL,
    ub = xU,
    lcons = [-Inf, -1.0],
    ucons = [0.8, 2.0],
)

# %%: using OptimalUncertaintyQuantification: 
using OptimalUncertaintyQuantification

ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 40),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 200,
    abstol = 1e-2,
)

#ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"

global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
