using Distributed, QuasiMonteCarlo, ModelingToolkit
using Distributions
using Plots

addprocs(10)

@everywhere using SymbolicOUQ, OptimizationBBO, Test, SciMLBase

# Load problems: 
include(joinpath(@__DIR__, "../../../../Problems/all_problems.jl" ))

#name = "Flood Q only"
name = "Flood full independent"
ouq_sys_base = probability_canonical_moments_problems[name]

# ouq_sys_base is the one in the 1st process. 
@everywhere const ouq_sys = $ouq_sys_base

# Closure captures ouq_sys
@everywhere function create_and_solve_ouq_prob(parammap)
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle(); parammap)
    sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 100.0, verbose = true)
    return sol 
end

num_samples = 10
num_params = length(ouq_sys.parameters)
(; lb, ub)= ModelingToolkit.getbounds(ouq_sys.parameters)
param_samples_vec = QuasiMonteCarlo.sample(num_samples, lb, ub, SobolSample())
param_dict_vec = [Dict(ouq_sys.parameters .=> param_samples_vec[:, i]) for i in 1:num_samples]


sols = pmap(create_and_solve_ouq_prob, param_dict_vec)

function plot_param_optim_results(param)
    param_vals = [param_dict[param] for param_dict in param_dict_vec]
    obj_vals = [sols[i].objective for i in 1:num_samples]
    sort_indices = sortperm(param_vals)
    param_vals = param_vals[sort_indices]
    obj_vals = obj_vals[sort_indices]
    return Plots.plot(param_vals, obj_vals, title = "Minimum probability", xlabel = "$param", legend = false)
end


plot_param_optim_results(ouq_sys.parameters[1])
