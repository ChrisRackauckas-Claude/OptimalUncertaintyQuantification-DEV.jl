module SymbolicOUQ
using ModelingToolkit, Symbolics#, CanonicalMoments2

export 𝔼
include("operators.jl")

export SymbolicMeasure, OUQSystem, expand_ouq, AdmissibleSet
#include("interface.jl")



end
