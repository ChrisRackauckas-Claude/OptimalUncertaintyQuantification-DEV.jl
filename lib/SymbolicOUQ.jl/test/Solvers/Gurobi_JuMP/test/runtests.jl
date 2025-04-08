using JuMP, Gurobi
using SymbolicOUQ
using Test

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))


@info "Solving expectation problems with reduction based on Winkler extremal measures"
for (name, ouq_sys) in expectation_winkler_problems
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
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Gurobi_JuMP"
        continue
    end
end

@info "Solving probability problems with reduction based on Winkler extremal measures"
for (name, ouq_sys) in probability_winkler_problems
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
            @info "Test passed"
        end
        @info "Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "Solution of $name failed with Gurobi_JuMP"
        continue
    end
end