using Optimization
using Setfield
using DataStructures

# Removing the B <: AbstractUBDRoutine to allow any algorithm without wrapping.
@kwdef struct SpatialBABOptimizer{A <: AbstractLBDRoutine, B, C <: AbstractBranchingStrategy, D <: AbstractNodeSelectionStrategy, E <: AbstractTerminationCriterion} <: AbstractBABOptimizer
    LBD_routine::A
    UBD_routine::B
    branching_strategy::C
    node_selection_strategy::D
    termination_criterion::E
    max_iters::Int = 1000
    abstol::Float64 = 1e-6
end
# TODO: Make max_iters and abstol part of termination_criterion

SciMLBase.supports_opt_cache_interface(opt::AbstractBABOptimizer) = true
SciMLBase.allowsbounds(opt::AbstractBABOptimizer) = true
SciMLBase.allowsconstraints(opt::AbstractBABOptimizer) = true

# TODO: Make SciMLBase.__solve compatible. Requires OptimizationCache and OptimizationSolution
function global_solve(prob::OptimizationProblem, alg::SpatialBABOptimizer{A,B,C,D}) where {A,B,C,D}
    #global_sol = DefaultSubProblemSolution() # TODO: Fix type instability and return OptimizationSolution. 2) Hold this in the BAB tree.
    (; UBD_routine, LBD_routine, branching_strategy, node_selection_strategy, termination_criterion, abstol, max_iters) = alg
    # 1. Initialize at root node
    bab_tree = initialize_bab_tree(prob; abstol, max_iters)
    
    while !converged(bab_tree)
        bab_tree.num_iters += 1
        @debug "Iteration: $(bab_tree.num_iters)"
        # 2. Fathom    
        fathom!(bab_tree)
        
        # 3. Update global lower bound
        set_global_lbd!(bab_tree)

        # 4. Get current node
        current_node = dequeue!(bab_tree.node_list)
        
        # 5. Solve upper bounding problem.\
        sol_ubd = get_UBD(prob, current_node.host_set, UBD_routine)
        @set! current_node.ubd = sol_ubd.bound
        
        if (sol_ubd.retcode == FEASIBLE || sol_ubd.retcode == OPTIMAL)
            set_global_ubd!(bab_tree, sol_ubd.bound, sol_ubd.solution)
        end
        
        # 6. Solve lower bounding problem: 
        sol_lbd = get_LBD(prob, current_node.host_set, LBD_routine)
        if sol_lbd.retcode == OPTIMAL
            # 7. TODO: Test feasibility of sol_l in UBDP. 
            # Note the function below requires  current_node to have updated bounds for use in setting child priorities.
            @set! current_node.lbd = sol_lbd.bound
            if test_feasibility(sol_lbd.solution, prob)
                ubd_from_lbd = prob.f(sol_lbd.solution, prob.p)
                set_global_ubd!(bab_tree, ubd_from_lbd, sol_lbd.solution)
            end
            
            #push!(Main.my_ref[], current_node)
            # 8. Branching
            if sol_lbd.bound < bab_tree.global_ubd && !isinf(sol_lbd.bound) && !isnan(sol_lbd.bound)
                branch_on_node!(bab_tree, current_node, node_selection_strategy, branching_strategy)
            end
        end

    end
    return bab_tree.global_sol, bab_tree
end

