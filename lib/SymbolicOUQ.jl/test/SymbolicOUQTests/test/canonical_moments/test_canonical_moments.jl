using CanonicalMoments, ModelingToolkit
using SymbolicOUQ
import SymbolicOUQ: get_group_names

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

name = "Flood full independent"
ouq_sys = probability_canonical_moments_problems[name]

# Test: construct OUQProblem with oracle, get debug_info and test that it is correct. 

