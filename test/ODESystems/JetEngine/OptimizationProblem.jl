include("JetEngine_Problem.jl")

# %% Using Optimization.jl and Nelder-Mead: 
# Optimizer lower bound
using Optimization, OptimizationOptimJL, ForwardDiff 
F = OptimizationFunction(G_low, Optimization.AutoForwardDiff())

t = 4.0

prob_min = OptimizationProblem(F, zeros(2), t, 
            lb = -ones(2), ub = ones(2),
            sense = MinSense
)
sol_min = solve(prob_min, NelderMead())

minval = sol_min.objective
minimizer = unnormalize(sol_min)


# Optimize Upper bound
#F = OptimizationFunction(G_high; grad = G_grad)
F = OptimizationFunction(G_high, Optimization.AutoForwardDiff())
prob_max = OptimizationProblem(F, zeros(2), t, 
            lb = -ones(2), ub = ones(2),
            sense = MaxSense
)
sol_max = solve(prob_max, NelderMead())

maxval = -sol_max.objective
maximizer = unnormalize(sol_max; dom)

# %% Using IntervalOptimisation
using IntervalOptimisation, IntervalArithmetic

# Lower bound: 

global_min, minimisers = minimise(X -> prob_min.f(X, t), IntervalBox(-ones(2), ones(2)))

prob_min.f(mid(minimisers[3]), t)

minimizer = unnormalize(mid(minimisers[3]))

# %% Using SpatialBranchAndBound: 
using SpatialBranchAndBound
using OptimizationMOI, Ipopt

# using OptimizationMOI, Ipopt # Ipopt requires a Hessian

prob_min = OptimizationProblem(F, zeros(2), t, 
            lb = -ones(2), ub = ones(2),
            sense = MinSense
)

alg = SpatialBABOptimizer(; 
    LBD_routine = IntervalLBD(),
    UBD_routine = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0, "constr_viol_tol" => 1e-10),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 100,
    abstol =  1e-6
)

@time global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob_min, alg)



# %% Using SpatialBranchAndBound: 
using SpatialBranchAndBound
using OptimizationMOI, Ipopt

# using OptimizationMOI, Ipopt # Ipopt requires a Hessian

prob_min = OptimizationProblem(F, zeros(2), t, 
            lb = -ones(2), ub = ones(2),
            sense = MinSense
)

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

@time global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob_min, alg)

prob_min.f(global_sol.solution, t)

# %% 
# Plot Results
using OrdinaryDiffEq
prob_de = ODEProblem(jet_engine!, minimizer, (0.0, t), t)
sol_demin = solve(prob_de, Tsit5())
sol_demax = solve(remake(prob_de, u0 = maximizer), Tsit5())

begin
    plt_base = plot(sol; vars = (1,2), alpha = .05, aspect_ratio = :equal)
    plot!(dom, alpha = 1)
    plot!(sol(t), vars = (1,2))
    plot!(sol_demax, vars = (1,2), lw = 2, label = "maximizer")
    plot!(sol_demin, vars = (1,2), lw = 2, label = "minimizer")
    xlabel!("x")
    ylabel!("y")

    plts = map(1:2, ("x", "y")) do i, lab
        p = plot(sol, vars = (0,i), linealpha =0, leg = false)
        plot!(sol_demax, vars = (0,i), lw = 2)
        plot!(sol_demin, vars = (0,i), lw = 2)
        vline!([t], color = :green)
        xlabel!("t")
        ylabel!(lab)
        xlims!(0.0, T)
        p
    end

    layout = @layout [a{0.5w} grid(2,1)]
    p1 = plot(plt_base, plts...; layout)
end
