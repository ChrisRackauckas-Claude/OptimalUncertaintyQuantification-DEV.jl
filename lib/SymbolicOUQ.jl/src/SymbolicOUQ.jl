module SymbolicOUQ
using ModelingToolkit, Symbolics

include("interface.jl")
include("operators.jl")

export measure, 𝔼, OUQSystem, expand_ouq, AdmissableSet
end