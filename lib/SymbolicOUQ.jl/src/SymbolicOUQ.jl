module SymbolicOUQ
using ModelingToolkit, Symbolics#, CanonicalMoments2

include("interface.jl")
include("operators.jl")

export measure, 𝔼, OUQSystem, expand_ouq, AdmissableSet
end