module SymbolicOUQ
using ModelingToolkit, Symbolics
using OrderedCollections
using DiscreteMeasures
using Optimization, JuMP

export 𝔼
include("operators.jl")


export @random_variables, AdmissibleSet, OUQSystem, OUQProblem, WinklerExtremalMeasures
include("interface.jl")

include("reduction_transformations/discrete_measures.jl")

end
