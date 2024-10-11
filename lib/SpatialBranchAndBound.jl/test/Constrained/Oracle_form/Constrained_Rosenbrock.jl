using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff

rosenbrock(x, p) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2
xL = [-1.0, -1.0]
xU = [1.0, 1.0]
x0 = (xL .+ xU) ./ 2.0
_p = [1.0, 1.0]

cons(res, x, p) = (res .= [x[1]^2 + x[2]^2, x[1] * x[2]])

optprob = OptimizationFunction(rosenbrock, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(optprob, x0, _p, lb = xL, ub = xU, lcons = [-Inf, -1.0], ucons = [0.8, 2.0])

# %%: Using SpatialBranchAndBound: 
using SpatialBranchAndBound
exportall(SpatialBranchAndBound)

ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 12),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol =  1e-6
)

using DataStructures

sol = solve(prob, Ipopt.Optimizer())

x = [x0; 6.0]


# %% 
using McCormick
using Setfield
using DataStructures

# %%
host_set = current_node.host_set
num_linearizations = LBD_routine.num_linearizations
