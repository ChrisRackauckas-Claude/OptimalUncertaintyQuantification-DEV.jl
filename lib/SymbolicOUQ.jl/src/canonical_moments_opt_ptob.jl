using CanonicalMoments
using OrderedCollections
using ModelingToolkit

using SymbolicOUQ
exportall(SymbolicOUQ)

#include("../test/expectations/canonical_moments/stenger_flood_full_independent.jl")
include("../test/expectations/canonical_moments/stenger_flood_univariate_Q.jl")

objective = ouq_sys.objective
kwargs = (; )
