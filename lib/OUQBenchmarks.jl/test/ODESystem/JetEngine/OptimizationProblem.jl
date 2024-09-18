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

# Nelder-Mead failure: 
#= f(x, p = nothing) = - 0.17416892598381517 - 0.04003064633247909*x[1] + 0.04583730611180919*x[2] + 0.005229901524626298*x[1]^2 + 0.0017265452658399075*x[1]*x[2] + 0.0017180217574026728*x[2]^2 + 0.000161111153452011*x[1]^3 + 0.0006761257889020228*x[1]^2*x[2] + 0.0008832150720625505*x[1]*x[2]^2 + 0.0001704260769958016*x[2]^3
lb = [0.744094729423523, -1.0]
ub = [1.0, -0.755813717842102]
x0 = (lb .+ ub) ./ 2

opt_f = OptimizationFunction(f, Optimization.AutoForwardDiff())
opt_prob = OptimizationProblem(opt_f, x0; lb = lb, ub = ub, sense = MinSense)  
sol = solve(opt_prob, NelderMead()) =#

# %% Using IntervalOptimisation
using IntervalOptimisation, IntervalArithmetic

# Lower bound: 
#my_ref_IO = Ref(Vector{Any}())

global_min, minimisers, num_bisections = minimise(X -> prob_min.f(X, t), IntervalBox(-ones(2), ones(2)))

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

ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"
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

ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"
@time global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob_min, alg)

prob_min.f(global_sol.solution, t)


#= my_ref = Ref(Vector{Any}())
UBDP_refs = Ref(Vector{Any}())
=#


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

# %% 
#= ## Test functions:
alg_2 = TMJets(abstol=1e-2, orderT=3, orderQ=2, adaptive=false)

# Solve for flowmap
@time sol_big_res = solve(prob; T, alg_2);

yTM = evaluate(sol_big_res(4.0), 4.0)[2]

# 1. yTM at a point: Returns an interval
x_pt = fill(0.5, 2)
yTM(x_pt)

x_pt = [0.52, 0.52]
yTM(x_pt)

# 2. yTM at an interval: Should return an interval of intervals or interval vector
x_interval = IntervalBox(fill(0.48, 2), fill(0.52, 2))
yTM(x_interval)

# 3. Doing it manually: 
yTM_pol(x) = yTM.pol(x)
yTM_pol(x_pt)
yTM_pol(x_interval)

yTM_low(x) = Kg(sol, t).pol(x) + low(yTM.rem)

yTM_low(x_pt)
yTM_low(x_interval)

yTM_high(x) = yTM.pol(x) + high(yTM.rem)

yTM_high(x_pt)
yTM_high(x_interval)


G_low(zeros(2), 4.0)

# Interval argument: 
X_root = IntervalBox(fill(-1, 2), fill(1, 2))

Kg(sol, 4.0)(zeros(2))
Kg(sol, 4.0)(X_root) 


G_low(X_root, 4.0)

# Evaluate pull-back of quantity of interest g at time t. G is the set of possible response functions for OUQ
#t = 4.0
#G_low(sol, 4.0, [1.0, 1.0])

#G = Kg(sol, t) # This computes the appropriate TaylorModel at time `t` ::TaylorModelN

# Extract high/low for set of response functions at time `t`, evaluated at point `x`


# G_low_opt(X, G) = G_low(mid.(X), G)
# G_high_opt(X, G) = G_high(mid.(X), G)



# RA.jl normalizes the domain to [-1, 1]ⁿ. Maps back to original domain

# Problem Setup, play around with changing the observable. Note that we don't need to resolve the ODE. Once the TaylorModel ODE solution is available, any observable can be computed quickly.
#g(x) = x[2] # quantity of interest
#g_grad(x) = [0, 1]

# %% Jet engine POC: 

# %% Use IntervalOptimisation
using IntervalOptimisation, IntervalArithmetic

# Lower bound: 
global_min, minimisers = minimise( X -> G_low_opt(X, G), interval(-1,1) × interval(-1,1))

unnormalize(minimisers, dom)

# Upper bound: 
global_min, maximizers = minimise( X -> -1*G_high_opt(X, G), interval(-1,1) × interval(-1,1))
unnormalize(maximizers, dom)



 =#





# Test functions to compute high, low, grad of response set G evaluated at zero
#=
G_low(zeros(2), G)
G_high(zeros(2), G)
dx = zeros(2); G_grad(dx, zeros(2), G); dx


Kg(sol, t).pol([0.5, 0.5]) 

Kg(sol, t).pol(Interval[0.5, 0.5]) 


G_low_before(x, t; sol = sol) = low(Kg(sol, t)(x))

low(Kg(sol, t))(x)

G_low_before([0.5, 0.5], 4.0)
G_low_before(IntervalBox(interval(-1, 2)), 4.0)
=#