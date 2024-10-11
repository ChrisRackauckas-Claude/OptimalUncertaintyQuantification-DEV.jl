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
using SpatialBranchAndBound
#exportall(SpatialBranchAndBound)

ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 3),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol =  1e-6
)

ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)

lcons = _deb_1.lcons
ucons = _deb_1.ucons
cons1 = _deb_1.f.cons

res = Vector{Float64}(undef, length(lcons))
cons1(res, [x0; 6.0], nothing)

#= #%%
using McCormick
using Setfield
using DataStructures


(; UBD_routine, LBD_routine, branching_strategy, node_selection_strategy, termination_criterion, abstol, max_iters) = alg
# 1. Initialize at root node
bab_tree = initialize_bab_tree(prob; abstol, max_iters)

bab_tree.num_iters += 1
@debug "Iteration: $(bab_tree.num_iters)"
# 2. Fathom    
fathom!(bab_tree)

# 3. Update global lower bound
set_global_lbd!(bab_tree)

# 4. Get current node
current_node = dequeue!(bab_tree.node_list)
host_set = current_node.host_set

# 5. Solve upper bounding problem.
sol_ubd = get_UBD(prob, current_node.host_set, UBD_routine)
@set! current_node.ubd = sol_ubd.bound

if (sol_ubd.retcode == FEASIBLE || sol_ubd.retcode == OPTIMAL)
    set_global_ubd!(bab_tree, sol_ubd.bound, sol_ubd.solution)
end

N = length(prob.u0)
M = length(prob.lcons)

num_linearizations = LBD_routine.num_linearizations
# Assume we use the same linearization points for convexifying the constraints and the objective
LBP_linpoints = LinRange(inf.(host_set), sup.(host_set), num_linearizations)

MC_f_out_vec = Vector{MC{N, Diff}}(undef, num_linearizations) # Potentially try Core.Compiler.return_type
MC_g_out_vec = Vector{Vector{MC{N, Diff}}}(undef, num_linearizations)

for i in 1:num_linearizations # i indexes the number of linearizations
    MC_f_out_vec[i], MC_g_out_vec[i] = propagate_McCormick(prob, host_set, LBP_linpoints[i], N)
end

# 1. Objective function: 
obj_f(x, p) = x[end]

# Formulate LP. x[N+1] where x[N+1] is the `η`
n_cvx_i = 2M+1 # Number of convexification constraints per linearization point
n_cvx_all = n_cvx_i*num_linearizations # Total number of convexification constraints

lcons = [] # fill(-Inf, n_cvx_all)
ucons = [] # zeros(n_cvx_all)

res = Vector{Float64}(undef, n_cvx_all)

res_loc = []

x = [x0; 6.0]
x_orig = x[1:end-1]

for i in 1:num_linearizations
    #println("i: ", i)
    # 1:num_linearizations are the constraints in f
    push!(res_loc, MC_f_out_vec[i].cv + MC_f_out_vec[i].cv_grad' * (x_orig .- LBP_linpoints[i]) - x[end])
    push!(lcons, -Inf)
    push!(ucons, 0.0)

    #println("f:", i*(n_cvx_i) + 1 - n_cvx_i)
    # TODO: Can potentially put the constraint equations separately incase we want different numbers of linearizations: 
    # g <= ucons
    for k in 1:M # k indexes the number of constraints
        #println("k: ", k)
        push!(res_loc, MC_g_out_vec[i][k].cv + MC_g_out_vec[i][k].cv_grad' * (x_orig .- LBP_linpoints[i]))# - prob.ucons[k]
        #println("k_cv: ", i*(n_cvx_i) + k + 1 - n_cvx_i)
        push!(lcons, -Inf)
        push!(ucons, prob.ucons[k])

        push!(res_loc, MC_g_out_vec[i][k].cc + MC_g_out_vec[i][k].cc_grad' * (x_orig .- LBP_linpoints[i]))
        #println("k_cc: ", i*(n_cvx_i) + k + 4 - n_cvx_i)
        push!(lcons, prob.lcons[k])
        push!(ucons, +Inf)
    end
end
res .= res_loc
@show res_loc

u0 = collect(mid(host_set))
push!(u0, MC_f_out_vec[1].Intv.hi)

lb, ub = collect(inf.(host_set)), collect(sup.(host_set))
push!(lb, -Inf)
push!(ub, Inf)

cons1 = function(res, x, p)
    #res = Vector{Float64}(undef, n_cvx_all)
    res_loc = []
    
    x_orig = x[1:end-1]
    
    for i in 1:num_linearizations
        #println("i: ", i)
        # 1:num_linearizations are the constraints in f
        push!(res_loc, MC_f_out_vec[i].cv + MC_f_out_vec[i].cv_grad' * (x_orig .- LBP_linpoints[i]) - x[end])
        push!(lcons, -Inf)
        push!(ucons, 0.0)

        #println("f:", i*(n_cvx_i) + 1 - n_cvx_i)
        # TODO: Can potentially put the constraint equations separately incase we want different numbers of linearizations: 
        # g <= ucons
        for k in 1:M # k indexes the number of constraints
            #println("k: ", k)
            push!(res_loc, MC_g_out_vec[i][k].cv + MC_g_out_vec[i][k].cv_grad' * (x_orig .- LBP_linpoints[i]))# - prob.ucons[k]
            #println("k_cv: ", i*(n_cvx_i) + k + 1 - n_cvx_i)
            push!(lcons, -Inf)
            push!(ucons, prob.ucons[k])

            push!(res_loc, MC_g_out_vec[i][k].cc + MC_g_out_vec[i][k].cc_grad' * (x_orig .- LBP_linpoints[i]))
            #println("k_cc: ", i*(n_cvx_i) + k + 4 - n_cvx_i)
            push!(lcons, prob.lcons[k])
            push!(ucons, +Inf)
        end
    end
    res .= res_loc
end    
# 3. Formulate the LP problem:
MC_LP_fun = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(); cons = cons1)
MC_LP_prob = OptimizationProblem(MC_LP_fun, u0, prob.p; lb, ub, lcons, ucons) 

sol_lbd = solve(MC_LP_prob, LBD_routine.alg)
 =#
# %%:
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)

using ModelingToolkit
opt_sys = modelingtoolkitize(MC_LP_prob)


# %%


# %%
p1 = plot_f(g, host_set, 100)
p2 = plot_MC(LBP_linpoints, MC_vec, :cv) 
p3 = plot_MC(LBP_linpoints, MC_vec, :cc) 
plot!(p1, p2, p3)
MC_vec = map(i -> i[1], MC_g_out_vec)