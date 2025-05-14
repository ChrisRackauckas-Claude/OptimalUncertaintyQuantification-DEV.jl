using Distributed 
addprocs(3)

@everywhere using SymbolicOUQ, OptimizationBBO, Test, SciMLBase

# Load problems: 
include(joinpath(@__DIR__, "../../../../Problems/all_problems.jl" ))

name = "Flood Q only"
ouq_sys_base = probability_canonical_moments_problems[name]

@everywhere const ouq_sys = $ouq_sys_base

# Closure captures ouq_sys
@everywhere function create_and_solve_ouq_prob(parammap)
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle(); parammap)
    sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 10.0, verbose = true)
    return sol 
end

parammap_vec = [Dict(h => 1.0), Dict(h => 2.0)]

sols = pmap(create_and_solve_ouq_prob, parammap_vec)

q_sys = deepcopy(ouq_sys_base)


@everywhere begin 
    using SymbolicOUQ, OptimizationBBO
end


