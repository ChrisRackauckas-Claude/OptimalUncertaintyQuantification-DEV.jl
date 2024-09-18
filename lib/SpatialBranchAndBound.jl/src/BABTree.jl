using DataStructures, IntervalArithmetic
import DataStructures: popfirst!

# TODO: Constructor for this should dispatch on node_selection_strategy
@kwdef struct BABNode{A,B} <: AbstractBABNode
    host_set::A # Usually ::AbstractVector{<:Interval}
    lbd::B
    ubd::B
    # priority::B
end

@kwdef mutable struct BABTree{A,B,C} <: AbstractBABTree
    node_list::PriorityQueue{BABNode{A,B}, B}
    global_lbd::B
    global_ubd::B
    global_sol::C
    abstol::B
    num_iters::Int
    max_iters::Int
end

# To allow switch to IntervalArithmetic >v0.22 after IntervalBox is deprecated
function construct_root_host_set(prob::OptimizationProblem)
    IntervalBox(prob.lb, prob.ub)
end

# 1. Construct Initial B&B tree: # TODO: should also take in the OptimizationCache
function initialize_bab_tree(prob::OptimizationProblem; abstol, max_iters)
    root_host_set = construct_root_host_set(prob)
    X_root = BABNode(root_host_set, -Inf, Inf)
    node_list = PriorityQueue(Base.Order.Reverse, X_root => -Inf)
    BABTree(; node_list, global_lbd = -Inf, global_ubd = Inf, global_sol = fill(NaN, length(prob.u0)), abstol, num_iters = 0, max_iters)
end

#= # 2. Construct upper bounding problem: 

# 3. Construct lower bounding problem:
function construct_LBDProblem(prob, current_node)
end =#


# TODO: Performance optimization: Delete ALL nodes in PriorityQueue below certain priority.
function fathom!(bab_tree)
    for node in bab_tree.node_list
        if node.first.lbd >= bab_tree.global_ubd
            delete!(bab_tree.node_list, node.first)
            @debug "Fathoming: $(node)"
        end
    end
end

#=
TODO: Major perf opt. required here: 
1. Using `xs` which is internal functionality. 
2. Potentially keep a vector of lower bounds just for this operation? 
3. Use two PriorityQueues. All enqueue and dequeue operations need to be done on both.
=#
function get_global_lbd(bab_tree)
    return minimum(map(n -> getproperty(n, :lbd), first.(bab_tree.node_list.xs)))
end

function set_global_lbd!(bab_tree)
    global_lbd = get_global_lbd(bab_tree)
    if global_lbd > bab_tree.global_lbd
        bab_tree.global_lbd = global_lbd
        @debug "New LBD: $(bab_tree.global_lbd)"
    end
end   

function set_global_ubd!(bab_tree, bound, solution)
    if bound < bab_tree.global_ubd
        @debug "New UBD: $(bound)"
        bab_tree.global_ubd = bound
        bab_tree.global_sol = solution # TODO: Make this into a proper OptimizationSolution
    end
end   

# TODO: Performance optimization: inline? 
function converged(bab_tree)
    if bab_tree.global_ubd - bab_tree.global_lbd < bab_tree.abstol
        @debug "Converged to ϵ-optimality"
        return true
    elseif isempty(bab_tree.node_list)
        @debug "All nodes explored"
        return true
    elseif bab_tree.num_iters >= bab_tree.max_iters
        @info "Max iterations reached"
        return true
    end
    return false
end

# Need fewer than SciML/JuMP.
@enum SubProbRetcodes begin
    OPTIMAL
    FEASIBLE
    INFEASIBLE
    UNDEFINED
end

## Structs to hold the subproblem solutions: 
@kwdef struct SubProblemSolution{A, B}
    retcode::SubProbRetcodes
    bound::A
    solution::B
end
    
DefaultSubProblemSolution() = SubProblemSolution(; retcode = UNDEFINED, bound = NaN, solution = NaN)
#TODO: Dispatch for constrained problem: 
function test_feasibility(x, prob)
    all(x .<= prob.ub) && all(x .>= prob.lb)
end