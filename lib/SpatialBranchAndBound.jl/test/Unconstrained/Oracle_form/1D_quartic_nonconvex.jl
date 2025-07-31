using Optimization, OptimalUncertaintyQuantification, IntervalArithmetic
using Test
using ForwardDiff

f(x, p = nothing) = (x[1]^2 - 2)^2

xL = [-2.5]
xU = [2.5]
X = IntervalBox(xL, xU)
u0 = [0.0] # Not important for a global solver
opt_f = OptimizationFunction(f, Optimization.AutoForwardDiff())

prob = OptimizationProblem(opt_f, u0; lb = xL, ub = xU)

#= x_r = LinRange(xL[1], xU[1], 100)
f_r = [f(x) for x in x_r]
plot(x_r, f_r, label="1D quartic") =#


# %% 1. Interval UBD and LBD routine 
prob = OptimizationProblem(opt_f, u0; lb = xL, ub = xU)
alg = SpatialBABOptimizer(;
    LBD_routine = IntervalLBD(),
    UBD_routine = IntervalMidPoint(),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol = 1e-6,
)

@time global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
@show bab_tree.num_iters
@test isapprox(only(global_sol), 1.4143898, atol = 1e-6) ||
      isapprox(only(global_sol), -1.414, atol = 1e-3)

# 2: IPOPT UBD routine, Interval LBD routine
# reconstruct prob
prob = OptimizationProblem(opt_f, u0; lb = xL, ub = xU)

using OptimizationMOI, Ipopt

alg = SpatialBABOptimizer(;
    LBD_routine = IntervalLBD(),
    UBD_routine = OptimizationMOI.MOI.OptimizerWithAttributes(
        Ipopt.Optimizer,
        "print_level" => 0,
    ),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol = 1e-6,
)
#my_ref = Ref(Vector{Any}())
@time global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
@show bab_tree.num_iters
@test isapprox(only(global_sol), 1.4143898, atol = 1e-6) ||
      isapprox(only(global_sol), -1.414, atol = 1e-3)

# 3: McCormick Convex LBD routine: 
prob = OptimizationProblem(opt_f, u0; lb = xL, ub = xU)
using OptimizationMOI, Ipopt

ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 12),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol = 1e-6,
)

global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
@test isapprox(only(global_sol), 1.4143898, atol = 1e-6) ||
      isapprox(only(global_sol), -1.414, atol = 1e-3)
