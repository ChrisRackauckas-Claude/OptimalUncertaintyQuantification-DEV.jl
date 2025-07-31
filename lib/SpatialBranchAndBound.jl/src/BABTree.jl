using DataStructures, IntervalArithmetic
import DataStructures: popfirst!

@kwdef struct BABNode{A,B} <: AbstractBABNode
    host_set::A # Usually ::AbstractVector{<:Interval}
    lbd::B
    ubd::B
    # priority::B
end

@kwdef mutable struct BABTree{A,B,C} <: AbstractBABTree
    node_list::PriorityQueue{BABNode{A,B},B}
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

# 1. Construct Initial B&B tree:
function initialize_bab_tree(prob::OptimizationProblem; abstol, max_iters)
    root_host_set = construct_root_host_set(prob)
    X_root = BABNode(root_host_set, -Inf, Inf)
    node_list = PriorityQueue(Base.Order.Reverse, X_root => -Inf)
    BABTree(;
        node_list,
        global_lbd = -Inf,
        global_ubd = Inf,
        global_sol = fill(NaN, length(prob.u0)),
        abstol,
        num_iters = 0,
        max_iters,
    )
end

function fathom!(bab_tree)
    for node in bab_tree.node_list
        if node.first.lbd >= bab_tree.global_ubd
            delete!(bab_tree.node_list, node.first)
            @show "Fathoming: $(node)"
        end
    end
end

function get_global_lbd(bab_tree)
    return minimum(map(n -> getproperty(n, :lbd), first.(bab_tree.node_list.xs)))
end

function set_global_lbd!(bab_tree)
    global_lbd = get_global_lbd(bab_tree)
    if global_lbd > bab_tree.global_lbd
        bab_tree.global_lbd = global_lbd
        @show "New LBD: $(bab_tree.global_lbd)"
    end
end

function set_global_ubd!(bab_tree, bound, solution)
    if bound < bab_tree.global_ubd
        @show "New UBD: $(bound)"
        bab_tree.global_ubd = bound
        bab_tree.global_sol = solution
    end
end

function converged(bab_tree)
    if bab_tree.global_ubd - bab_tree.global_lbd < bab_tree.abstol
        @show "Converged to ϵ-optimality"
        return true
    elseif isempty(bab_tree.node_list)
        @show "All nodes explored"
        return true
    elseif bab_tree.num_iters >= bab_tree.max_iters
        @show "Max iterations reached"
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
@kwdef struct SubProblemSolution{A,B}
    retcode::SubProbRetcodes
    bound::A
    solution::B
end

DefaultSubProblemSolution() =
    SubProblemSolution(; retcode = UNDEFINED, bound = NaN, solution = NaN)
function test_feasibility(x, prob)
    num_cons = isnothing(prob.lcons) ? 0 : length(prob.lcons)
    res = Vector{eltype(prob.u0)}(undef, num_cons)
    if num_cons == 0 # Potentially dispatch here.
        return all(x .<= prob.ub) && all(x .>= prob.lb)
    else
        prob.f.cons(res, x, prob.p)
        return all(x .<= prob.ub) &&
               all(x .>= prob.lb) &&
               all(res .<= prob.ucons) &&
               all(res .>= prob.lcons)
    end
end
