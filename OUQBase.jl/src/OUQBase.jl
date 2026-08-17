module OUQBase
using ADTypes: AbstractADType
using DocStringExtensions
using ModelingToolkit, Symbolics
using OrderedCollections
using DiscreteMeasures
using Optimization, JuMP
using SymbolicUtils

import Symbolics: BasicSymbolic
using CanonicalMoments
import CanonicalMoments: RawMomentSequence

using Reexport
# User should not have to depend on CanonicalMoments to use OUQBase. 
@reexport using CanonicalMoments:
    PolyRootsSupportAlg, PolyWeightAlg, EigvalSupportAlg, EigvecWeightAlg

using SciMLBase

anydict(x::Dict) = x 
anydict(::SciMLBase.NullParameters) = Dict()
anydict(::Any) = Dict()

export 𝔼, ℙ#, 𝟙
export 𝔼_, ℙ#_, 𝟙_ # for nicer printing 
include("operators.jl")


export @random_variables, OUQSystem, OUQProblem, WinklerExtremalMeasures, StengerCanonicalMoments
export JuMPLang, OptimizationLang, Oracle, Symbolic
include("interface.jl")

include("populate_reduction_data.jl")

include("optimization_problems/canonical_optim.jl")

# Winkler extremal-measure formulations (uses expectation_rewrite_rule from
# canonical_optim.jl):
include("optimization_problems/winkler_optim.jl")

# JuMPLang backend for both reductions (uses the reduction helpers from the two
# files above):
include("optimization_problems/jump_lang.jl")

#include("reduction_transformations/winkler_extremal_measures.jl")

# Canonical Moments methods: 
#include("reduction_transformations/canonical_moments.jl")

end
