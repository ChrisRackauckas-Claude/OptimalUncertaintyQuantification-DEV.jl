using Optimization, ModelingToolkit, Symbolics, OptimizationMOI, Ipopt
using ForwardDiff

vars = @variables begin
    x1, [bounds = (-2.0, 2.0)]
    x2, [bounds = (-2.0, 2.0)]
    x3, [bounds = (-2.0, 2.0)]
    x4, [bounds = (-2.0, 2.0)]
    x5, [bounds = (-2.0, 2.0)]
    x6, [bounds = (-2.0, 2.0)]
    obj, [bounds = (-2.0, 2.0)]
end

obj = x6

eqns = [
    2*x1 + x2 + x3 + x4 + x5 ~ 6.0
    x1 + 2*x2 + x3 + x4 + x5 ~ 6.0
    x1 + x2 + 2*x3 + x4 + x5 ~ 6.0
    x1 + x2 + x3 + 2*x4 + x5 ~ 6.0
    x1*x2*x3*x4*x5 - x6 ≲ 1.0
    -x1*x2*x3*x4*x5 - x6 ≲ -1.0
]

@named opt_sys = OptimizationSystem(obj, vars, []; constraints = eqns)
sysRed = structural_simplify(opt_sys)

prob = OptimizationProblem(
    sysRed,
    unknowns(sysRed) .=> 0.01,
    [],
    cons_j = true,
    cons_h = true,
    grad = true,
    hess = true,
)

sol_local = solve(prob, Ipopt.Optimizer())

using OptimalUncertaintyQuantification

ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 5),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 200,
    abstol = 1e-2,
)

#ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"

try
    global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
catch
    @warn "Failed to solve the problem"
end
