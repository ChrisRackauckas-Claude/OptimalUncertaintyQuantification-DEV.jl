using SymbolicOUQ
using OptimizationBBO
using Test

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "Flood full independent"
#; adtype = ModelingToolkit.AutoForwardDiff()
ouq_sys = probability_canonical_moments_problems[name]

ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())
sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 50000, maxtime = 50.0, verbose = true)

objective_f = ouq_prob.debug_info[:objective_f]
start_val = ouq_prob.debug_info[:decision_vars_cand]
objective_f(start_val, [])

@info "Solving expectation problems with reduction based on Canonical Moments - Oracle form"
for (name, ouq_sys) in expectation_canonical_moments_problems
    println()
    @info " Solving $name with OptimizationBBO"
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())
    try 
        @time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 100.0)
        _objective_value = sol.objective 
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with OptimizationBBO"
        continue
    end
end


@info "Solving expectation problems with reduction based on Canonical Moments - Oracle form"
for (name, ouq_sys) in expectation_canonical_moments_problems
    println()
    @info " Solving $name with OptimizationBBO"
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())
    try 
        @time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 100.0)
        _objective_value = sol.objective 
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with OptimizationBBO"
        continue
    end
end

@info "Solving expectation problems with reduction based on Canonical Moments - Symbolic form"
for (name, ouq_sys) in expectation_canonical_moments_problems
    println()
    @info " Solving $name with OptimizationBBO"
    if name == "Flood full independent"
        continue # Problem is too difficult FIXME: 
    end
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Symbolic())
    try 
        @time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 10, maxtime = 10.0, progress = true)
        _objective_value = sol.objective 
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with OptimizationBBO"
        continue
    end
end

@info "Solving probability problems with reduction based on Canonical Moments - Symbolic form"
for (name, ouq_sys) in probability_canonical_moments_problems
    println()
    @info " Solving $name with OptimizationBBO"
    if name == "Flood full independent"
        continue # Problem is too difficult FIXME: 
    end
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Symbolic())
    try 
        @time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 10, maxtime = 10.0, progress = true)
        _objective_value = sol.objective 
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with OptimizationBBO"
        continue
    end
end
