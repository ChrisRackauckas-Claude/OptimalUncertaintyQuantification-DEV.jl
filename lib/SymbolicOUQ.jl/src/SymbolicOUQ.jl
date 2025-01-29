module SymbolicOUQ
using ModelingToolkit, Symbolics#, CanonicalMoments2

export 𝔼
include("operators.jl")

#export OUQSystem, AdmissibleSet
export @random_variables
include("interface.jl")



end
