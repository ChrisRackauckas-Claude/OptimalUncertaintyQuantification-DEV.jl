module SymbolicOUQ
using ModelingToolkit, Symbolics
using OrderedCollections
using DiscreteMeasures
using Optimization, JuMP

export 𝔼
include("operators.jl")


export @random_variables, OUQSystem, AdmissibleSet
include("interface.jl")

include("reduction_transformations/discrete_measures.jl")

end
