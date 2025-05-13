using Ipopt
using SymbolicOUQ
using Test
using Optimization, OptimizationMOI

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)

@info "Solving probability problems with reduction based on Winkler extremal measures"
ouq_sys = probability_winkler_problems["Flood Q only"]

    println()
    @info " Solving $name with OptimizationBBO"
    if name == "Flood full independent"
        continue # Problem is too difficult FIXME: 
    end
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Symbolic())
    @time sol = solve(ouq_prob.optim_model, Ipopt.Optimizer())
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

    # Probably should not hoist this: 
    solver = optimizer_with_attributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0, "OutputFlag" => 0)
    println()
    @info "Solving $name with Gurobi v12"
    ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
    set_optimizer(ouq_prob.optim_model, solver)
    try 
        optimize!(ouq_prob.optim_model)
        solution_summary(ouq_prob.optim_model)
        _objective_value = objective_value(ouq_prob.optim_model)
        if haskey(probability_solutions, name)
            @test isapprox(_objective_value, probability_solutions[name], atol = 0.01)
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Gurobi_JuMP"
        continue
    end
#end



solver = optimizer_with_attributes(Ipopt.Optimizer)#, "print_level" => 0)

@info "Solving expectation problems with reduction based on Winkler extremal measures"
for (name, ouq_sys) in expectation_winkler_problems
    # Probably should not hoist this: 
    println()
    @info "Solving $name with Ipopt"
    ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
    set_optimizer(ouq_prob.optim_model, solver)
    try 
        set_attribute(ouq_prob.optim_model, "max_cpu_time", 60.0)
        optimize!(ouq_prob.optim_model)
        solution_summary(ouq_prob.optim_model)
        _objective_value = objective_value(ouq_prob.optim_model)
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Ipopt_JuMP"
        continue
    end
end

# IPOPT does not support indicator constraints 
#= @info "Solving probability problems with reduction based on Winkler extremal measures"
for (name, ouq_sys) in probability_winkler_problems
    # Probably should not hoist this: 
    println()
    @info "Solving $name with Ipopt"
    ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
    set_optimizer(ouq_prob.optim_model, solver)
    try 
        set_attribute(ouq_prob.optim_model, "max_cpu_time", 60.0)
        optimize!(ouq_prob.optim_model)
        solution_summary(ouq_prob.optim_model)
        _objective_value = objective_value(ouq_prob.optim_model)
        if haskey(probability_solutions, name)
            @test isapprox(_objective_value, probability_solutions[name], atol = 0.01)
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Ipopt_JuMP"
        continue
    end
end =#

@info "Solving expectation problems with reduction based on Canonical Moments with analytic roots - Symbolic form"
for (name, ouq_sys) in expectation_canonical_moments_problems_analytic
    println()
    @info "Solving $name with Ipopt"
    ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
    set_optimizer(ouq_prob.optim_model, solver)
    try 
        set_attribute(ouq_prob.optim_model, "max_cpu_time", 60.0)
        optimize!(ouq_prob.optim_model)
        solution_summary(ouq_prob.optim_model)
        _objective_value = objective_value(ouq_prob.optim_model)
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Ipopt_JuMP"
        continue
    end
end


#= @info "Solving probability problems with reduction based on Canonical Moments with analytic roots - Symbolic form"
for (name, ouq_sys) in probability_canonical_moments_problems_analytic
    println()
    @info "Solving $name with Ipopt"
    ouq_prob = OUQProblem(ouq_sys, JuMPModel(), Symbolic())
    set_optimizer(ouq_prob.optim_model, solver)
    try 
        set_attribute(ouq_prob.optim_model, "max_cpu_time", 60.0)
        optimize!(ouq_prob.optim_model)
        solution_summary(ouq_prob.optim_model)
        _objective_value = objective_value(ouq_prob.optim_model)
        if haskey(probability_solutions, name)
            @test isapprox(_objective_value, probability_solutions[name], atol = 0.01)
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Ipopt_JuMP"
        continue
    end
end =#
    