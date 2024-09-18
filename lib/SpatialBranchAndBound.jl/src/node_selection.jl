"""
    `HighestLBD()` prioritizes nodes with highest lower bounds. For ties, older nodes are prioritized; these will also be higher in the BAB tree.
"""
struct HighestLBD <: AbstractNodeSelectionStrategy end 

# host_sets methods could be used for later multisect approaches for GPU etc. 
function calc_priority(current_node, ::HighestLBD; num_iters)
    return current_node.lbd - num_iters*eps()
end
