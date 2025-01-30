module SymbolicOUQ
using ModelingToolkit, Symbolics#, CanonicalMoments2

export 𝔼
include("operators.jl")


export @random_variables, OUQSystem, AdmissibleSet
include("interface.jl")



end
