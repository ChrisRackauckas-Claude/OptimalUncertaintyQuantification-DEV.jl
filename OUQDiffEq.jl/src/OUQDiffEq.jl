module OUQDiffEq

using OUQBase
using OUQBase: OUQSystem, ProbabilityObjective, ExpectationObjective,
    StengerReductionData, OptimizationLang, Oracle,
    anydict,
    𝔼, ℙ, ℙ_
# Static-pipeline internals reused by the dynamic reduction (dynamic.jl):
using OUQBase: process_expression, ouq_substitute_filter,
    compile_oracle_optimization_problem, AbstractReductionData,
    convert_inequality_to_jump_leq_lhs

using ModelingToolkit
using ModelingToolkit: mtkcompile, unknowns, EvalAt
using Symbolics
import Symbolics: Inequality, Equation
using SymbolicUtils
using SciMLBase
using DiscreteMeasures
using CanonicalMoments
using OrderedCollections
using TaylorModels
using ReachabilityAnalysis
using MathematicalSystems
using LazySets
using Optimization

const RA = ReachabilityAnalysis

export AbstractOUQFlowmapAlgorithm, ReachabilityFlowmapAlgorithm,
    PointwiseSolveFlowmapAlgorithm, OUQIVPModel

include("interface.jl")
include("flowmap.jl")
include("optimization_problems/dynamic.jl")

end # module OUQDiffEq
