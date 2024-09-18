struct BreadthFirstSearch <: AbstractBranchingStrategy end

# TODO: This also should dispatch on node selection strategy
function branch_on_node!(bab_tree, current_node, node_selection_strategy, branching_strategy::BreadthFirstSearch)
    x1, x2 = bisect(current_node.host_set)
    (; lbd, ubd) = current_node
    priority = calc_priority(current_node, node_selection_strategy; num_iters = bab_tree.num_iters)

    if diam(x1) >= bab_tree.abstol
        enqueue!(bab_tree.node_list, BABNode(x1, lbd, ubd) => priority)
    end
    if diam(x2) >= bab_tree.abstol
        enqueue!(bab_tree.node_list, BABNode(x2, lbd, ubd) => priority)
    end
end
