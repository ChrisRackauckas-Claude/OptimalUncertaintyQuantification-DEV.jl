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


# Single random variable case: 
lb, ub = 160, 3580
#raw_moment_sequence = RawMomentSequence([1320.42, 2.1632e6, 4.18e9], lb, ub)
raw_moment_sequence = RawMomentSequence([1320.42], lb, ub)


n = 1
p_frees = @variables p_free[1:n+1]
p_frees = reduce(vcat, Symbolics.scalarize.(p_frees))

transform_functor = DiscreteMeasureTransform1(raw_moment_sequence)
@register_symbolic (transform_functor::DiscreteMeasureTransform1)(p_free::AbstractVector)

support_alg = PolyRootsSupportAlg()
weight_alg = PolyWeightAlg()

#@register_symbolic measure(SR::StieltjesTransform, c, support_alg::PolyRootsSupportAlg, weight_alg::PolyWeightAlg)

#@register_symbolic CanonicalMoments.measure(SR::StieltjesTransform, c, support_alg::PolyRootsSupportAlg, weight_alg::PolyWeightAlg)
independent_μ = transform_functor(p_frees);#; support_alg, weight_alg)
ProductDiscreteMeasure([independent_μ, independent_μ])

# Multivariable case; 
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
p_frees_num = Num[]
for i in 1:size(raws, 1)
    for j in 1:size(raws[1], 1)
        _name = Symbol(:p_free, i, :_, j)
        @show _name
        push!(p_frees_num, only(Symbolics.@variables $_name))
    end
end

#p_frees_num = reduce(vcat, Symbolics.scalarize.(p_frees_num))

support_alg = PolyRootsSupportAlg()
weight_alg = PolyWeightAlg()

independent_μs = map(transforms, p_frees_num) do t, p
    t(p; support_alg, weight_alg)
end

