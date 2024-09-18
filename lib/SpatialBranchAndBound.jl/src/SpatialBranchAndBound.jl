module SpatialBranchAndBound

using SciMLBase, OptimizationBase

# Top level algorithm
abstract type AbstractBABOptimizer end

# B&B tree data structures
abstract type AbstractBABNode end
abstract type AbstractBABTree end

include("BABTree.jl")

# Subproblem algorithms
abstract type AbstractUBDRoutine end
abstract type AbstractLBDRoutine end

# Lower Bounding Routines: 
export IntervalLBD
include("LowerBounding/IntervalLBD.jl")

export McCormickLP
include("LowerBounding/McCormickLP.jl")

#include("LowerBounding/McCormickConvexLBDSampler.jl")

# Upper Bounding Routines:
export IntervalMidPoint
include("UpperBounding/upper_bounding.jl")

# Branching strategy
abstract type AbstractBranchingStrategy end
# Currently only implemented breadth-first so on current_node and largest dimension `bisect(X::IntervalBox)`. Can also do depth-first with `bisect(X::IntervalBox, dim::Int)` for a chosen `i`
export BreadthFirstSearch
include("branching.jl")

abstract type AbstractTerminationCriterion end
export CompleteEpsilonTol
include("termination_criterion.jl")
# Currently global_ubd - global_lbd < abstol. TODO: make flexible

abstract type AbstractNodeSelectionStrategy end
export HighestLBD
include("node_selection.jl") # Placeholder

export SpatialBABOptimizer
include("top_level_alg.jl")

end
