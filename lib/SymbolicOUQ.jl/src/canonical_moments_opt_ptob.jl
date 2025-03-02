using CanonicalMoments
using OrderedCollections
using ModelingToolkit

import SymbolicUtils.Rewriters: Chain
import Symbolics: wrap
import CanonicalMoments: RawMomentSequence

using SymbolicOUQ
exportall(SymbolicOUQ)

using Optimization

function construct_optimization_problem(ouq_sys::OUQSystem, ::OptimizationModel)
end

transform_functors = DiscreteMeasureTransform1.(values(ouq_sys.reduction_data.raw_moments_map))

# Question: 
# Can we always reuse the discrete_measures.jl code to construct the p_free:
p_frees = [v.w for (k,v) in ouq_sys.reduction_data.discrete_measure_map]

transformed_discrete_measure_map = map(transform_functors, p_frees) do t, p
    t(p; support_alg = ouq_sys.reduction_data.support_alg, weight_alg = ouq_sys.reduction_data.weight_alg)
end



lb = [160, 12.55, 49., 54.]    # lower bounds on random variables
ub = [3580., 47.45, 51., 55.]  # upper bounds on random variables

raws = [
    [1320.42, 2.1632e6, 4.18e9], # Q, 1,2, 3 raw moments
    [30., 949.137, 31422.3], #Ks
    [50., 7501/3., 125050.], #Zv
    [54.5, 8911/3., 647569/4.] #Zm
]

raw_seqences = RawMomentSequence.(raws, lb, ub)
transforms = DiscreteMeasureTransform1.(raw_seqences)

p_frees = fill.([.1, .2, .3, .4], length.(raws).+1)

support_alg = EigvalSupportAlg()
weight_alg = PolyWeightAlg()

independent_μs = map(transforms, p_frees) do t, p
    t(p; support_alg, weight_alg)
end

