using SymbolicOUQ
using SpatialBranchAndBound
using Test

using OptimizationMOI, Ipopt

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl"))

ENV["JULIA_DEBUG"] = @__MODULE__

alg = SpatialBABOptimizer(;
    LBD_routine = IntervalLBD(),
    UBD_routine = OptimizationMOI.MOI.OptimizerWithAttributes(
        Ipopt.Optimizer,
        "print_level" => 0,
    ),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 20,
    abstol = 1e-2,
)

@info "Solving expectation problems with reduction based on Canonical Moments - Oracle form"
for (name, ouq_sys) in expectation_canonical_moments_problems
    println()
    @info " Solving $name with SpatialBranchAndBound"
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())
    try
        global_sol, bab_tree = SpatialBranchAndBound.global_solve(ouq_prob.optim_model, alg)
        _objective_value = bab_tree.global_ubd
        @debug "global_ubd: $(_objective_value)"
        @debug "global_lbd: $(bab_tree.global_lbd)"
        @debug "global_sol: $(global_sol)"
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with SpatialBranchAndBound - Interval"
        continue
    end
end

@info "Solving expectation problems with reduction based on Canonical Moments - Symbolic form"
for (name, ouq_sys) in expectation_canonical_moments_problems
    println()
    @info " Solving $name with SpatialBranchAndBound - Interval"
    if name == "Flood full independent"
        continue # Problem is too difficult FIXME: 
    end
    ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Symbolic())
    try
        global_sol, bab_tree = SpatialBranchAndBound.global_solve(ouq_prob.optim_model, alg)
        _objective_value = bab_tree.global_ubd
        @debug "global_ubd: $(_objective_value)"
        @debug "global_lbd: $(bab_tree.global_lbd)"
        @debug "global_sol: $(global_sol)"
        if haskey(expectation_solutions, name)
            @test isapprox(_objective_value, expectation_solutions[name], atol = 0.01)
            @info "     Test passed: $name"
        end
        @info "     Solution of $name: Objective: $_objective_value"
    catch e
        @show e
        @info "     Solution of $name failed with SpatialBranchAndBound - Interval"
        continue
    end
end


# TODO
#=
@info "Solving probability problems with reduction based on Winkler extremal measures"
for (name, ouq_sys) in probability_canonical_moments_problems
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
end
=#
