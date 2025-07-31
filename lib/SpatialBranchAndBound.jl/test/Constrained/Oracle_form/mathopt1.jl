using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff
using Test

# Original example: https://github.com/GAMS-dev/gamsworld/ GLOBALLIB benchmark suite

obj_f(x, p = nothing) = 10*((x[1])^0.5 - x[2])^0.5 + (x[1] - 1)^0.5
xL = [-10.0, -15.0]
xU = [20.0, 20.0]
x0 = [8.0, -14.0]

cons(res, x, p = nothing) = (res .= [
    x[1] - x[1]*x[2]
    3*x[1] + 4*x[2]
])

opt_f = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(
    opt_f,
    x0,
    [],
    lb = xL,
    ub = xU,
    lcons = [0.0, -Inf],
    ucons = [0.0, 25],
)

#sol_local = solve(prob, Ipopt.Optimizer())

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

try
    global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
catch e
    @warn "Failed to solve the problem"
end
