using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff

using IntervalArithmetic

f(x, p = nothing) = x[1]

xL = [-4.0]
xU = [4.0]
x0 = (xL .+ xU) ./ 2.0
host_set = IntervalBox(xL, xU)

g(x) = (x[1] + 1)*(3 − x[1])
cons(res, x, p = nothing) = (res .= (x[1] + 1)*(3 − x[1]))

optprob = OptimizationFunction(f, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(optprob, x0, [], lb = xL, ub = xU, lcons = [-Inf], ucons = [0.0])

#sol = solve(prob, Ipopt.Optimizer())

# %% 
using OptimalUncertaintyQuantification
#exportall(SpatialBranchAndBound)

ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 3),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol = 1e-6,
)

#ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
