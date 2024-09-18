using Optimization, SpatialBranchAndBound
using Plots
using Test
using ForwardDiff 


rosenbrock(x, p = [1.0, 100.0]) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2
xL = [-1.0, -1.0]
xU = [1.0, 1.0]
x_range = LinRange(xL[1], xU[1], 100)
y_range = LinRange(xL[2], xU[2], 100)
z = [rosenbrock([u1_i, u2_i]) for u1_i in x_range, u2_i  in y_range]

#surface(y_range, y_range, z, title="Rosenbrock Function")
#p = heatmap(y_range, y_range, z, title="Rosenbrock Function")

# %%: Formulate OptimizationProblem: 
u0 = [0.0, 0.0]
opt_f = OptimizationFunction(rosenbrock, Optimization.AutoForwardDiff())


prob = OptimizationProblem(opt_f, u0, [1.0, 100.0]; lb = xL, ub = xU)

# %% 
#= alg = SpatialBABOptimizer(; 
LBD_routine = IntervalLBD(),
UBD_routine = IntervalMidPoint(),
branching_strategy = BreadthFirstSearch(),
node_selection_strategy = HighestLBD(),
termination_criterion = CompleteEpsilonTol(),
max_iters = 1000,
abstol =  1e-6
)

@time sol_u, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
@show bab_tree.num_iters
#@test isapprox(only(sol_u), 1.4143898, atol = 1e-6) || isapprox(only(sol_u), -1.414, atol = 1e-3)
 =#

# %% Interval bounds: 
#= using IntervalOptimisation, IntervalArithmetic
#my_ref_IO = Ref(Vector{Any}())
global_min, minimisers = minimise(X -> prob.f(X, [1.0, 100.0]), IntervalBox(xL, xU))

#= p = plot(;title = "Rosenbrock - IntervalOpt")
for i in 1:length(my_ref_IO.x)
    plot!(p, my_ref_IO.x[i], legend = false) |> display
end =#

prob.f(collect(mid.(minimisers[1])), [1.0, 100.0])

prob.f([1.0, 1.0], [1.0, 100.0])
prob.f
 =#
# %%
using OptimizationMOI, Ipopt

prob = OptimizationProblem(opt_f, u0, [1.0, 100.0]; lb = xL, ub = xU)

alg = SpatialBABOptimizer(; 
    LBD_routine = IntervalLBD(),
    UBD_routine = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol =  1e-6
)

#= my_ref = Ref(Vector{Any}())
ENV["JULIA_DEBUG"] = "SpatialBranchAndBound" =#
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)



@test all(isapprox.(global_sol, [1.0, 1.0], atol = 1e-2) )


#= p = plot(;title = "Rosenbrock - sBAB - Ipopt")
for i in 1:length(my_ref.x)
    plot!(p, my_ref.x[i].host_set, legend = false) |> display
end =#

# %% 3: McCormick Convex LBD routine:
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

global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)