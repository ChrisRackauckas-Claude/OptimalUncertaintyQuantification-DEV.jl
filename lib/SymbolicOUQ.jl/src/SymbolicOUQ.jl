module SymbolicOUQ
using ModelingToolkit, Symbolics
using OrderedCollections
using DiscreteMeasures
using Optimization, JuMP

export 𝔼
export 𝔼_ # for nicer printing 
include("operators.jl")


export @random_variables, AdmissibleSet, OUQSystem, OUQProblem, WinklerExtremalMeasures
include("interface.jl")

include("reduction_transformations/discrete_measures.jl")
include("reduction_transformations/winkler_extremal_measures.jl")

end
