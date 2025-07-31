using Distributed, QuasiMonteCarlo, ModelingToolkit
using Distributions
using Plots

#addprocs(10)
nprocs()
@everywhere using SymbolicOUQ, OptimizationBBO, Test, SciMLBase

# Load problems: 
include(joinpath(@__DIR__, "../../../../Problems/all_problems.jl"))

name = "Flood Q only"
#name = "Flood full independent"
ouq_sys_base = probability_canonical_moments_problems[name]

# ouq_sys_base is the one in the 1st process. 
@everywhere const ouq_sys = $ouq_sys_base

# Closure captures ouq_sys
@everywhere function create_and_solve_ouq_prob(parammap)
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle(); parammap)
    sol = solve(
        ouq_prob.optim_model,
        BBO_adaptive_de_rand_1_bin_radiuslimited();
        maxiters = 100000,
        maxtime = 200.0,
        verbose = true,
    )
    return sol
end

num_samples = 10
num_params = length(ouq_sys.parameters)
(; lb, ub) = ModelingToolkit.getbounds(ouq_sys.parameters)
param_samples_vec = QuasiMonteCarlo.sample(num_samples, lb, ub, SobolSample())
param_dict_vec =
    [Dict(ouq_sys.parameters .=> param_samples_vec[:, i]) for i = 1:num_samples]


#= parammap = param_dict_vec[1]

ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle(); parammap)
objective_f = ouq_prob.debug_info[:objective_f]
objective_f(sol.u, []) =#

# sol.u 
#= 
julia> sol.u
12-element Vector{Float64}:
 0.1517289712646933
 0.003990764964508416
 0.9999999999993479
 0.9999999999996655
 0.5389799151214594
 0.3174751204827855
 0.004014674669389686
 1.7037539298238084e-11
 0.672737251873815
 0.8962757501909716
 0.3346769275229455
 0.3333333333378328
=#
# gives objective_f of -145.708 which doesn't make any sense. Go through the multivariate canonical moment case. 




sols = pmap(create_and_solve_ouq_prob, param_dict_vec)

function plot_param_optim_results(param)
    param_vals = [param_dict[param] for param_dict in param_dict_vec]
    obj_vals = [sols[i].objective for i = 1:num_samples]
    sort_indices = sortperm(param_vals)
    param_vals = param_vals[sort_indices]
    obj_vals = obj_vals[sort_indices]
    @show param_vals
    @show obj_vals
    Plots.scatter(
        param_vals,
        obj_vals,
        title = "Minimum probability",
        xlabel = "$param",
        legend = false,
        ylims = (0.0, 1.0),
    )
    Plots.plot!(
        param_vals,
        obj_vals,
        title = "Minimum probability",
        xlabel = "$param",
        legend = false,
        ylims = (0.0, 1.0),
    )
end


plot_param_optim_results(ouq_sys.parameters[1])
