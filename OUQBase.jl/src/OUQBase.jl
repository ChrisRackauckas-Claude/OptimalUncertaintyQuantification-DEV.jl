module OUQBase
using DocStringExtensions: TYPEDEF, TYPEDFIELDS
using ADTypes: AbstractADType
import ModelingToolkit
using ModelingToolkit: @named, OptimizationSystem, constraints, getbounds, mtkcompile,
    parameters, unknowns
import Symbolics
using Symbolics: Equation, Inequality, Num
import OrderedCollections
using OrderedCollections: OrderedDict
import DiscreteMeasures
using DiscreteMeasures: DiscreteMeasure, ProductDiscreteMeasure, expectation, support, weights
import Optimization
using Optimization: MaxSense, MinSense, OptimizationFunction, OptimizationProblem
import JuMP
using JuMP: @constraint, @objective, @variable, MAX_SENSE, MIN_SENSE, VariableRef,
    set_lower_bound, set_name, set_start_value, set_upper_bound
import SymbolicUtils
using SymbolicUtils: @rule, BasicSymbolic, Rewriters, substitute, symtype
import CanonicalMoments
using CanonicalMoments: EigvalSupportAlg, EigvecWeightAlg, PolyRootsSupportAlg,
    PolyWeightAlg, DiscreteMeasureTransform1
import CanonicalMoments: RawMomentSequence
using Reexport: @reexport
# User should not have to depend on CanonicalMoments to use OUQBase. 
@reexport using CanonicalMoments:
    PolyRootsSupportAlg, PolyWeightAlg, EigvalSupportAlg, EigvecWeightAlg

import SciMLBase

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
