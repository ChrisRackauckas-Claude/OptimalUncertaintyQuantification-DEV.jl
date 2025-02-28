using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test

# Case1: Q is independent
rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

constraints = [
    𝔼(Q) ~ 1320.42
    #𝔼(Q^2) ~ 2.1632e6
    #𝔼(Q^3) ~ 4.18e9
]

exportall(CanonicalMoments)

n = 1
p_free = fill(1/2, n+1) # Should be symbolics.@variable.

p_free = collect(@variables p_free[1:n+1])
p_free = reduce(vcat, Symbolics.scalarize.(p_free))

#
using CanonicalMoments  # Bounds need to squared? 
#raw_moment_truth = RawMomentSequence([1320.42, 2.1632e6], 160.0, 3580.0)
raw_moment_truth = RawMomentSequence([1320.42], 160.0, 3580.0)
# 
#raw_moment_partial = RawMomentSequence([1320.42, 2.1632e6], 160.0, 3580.0)

canonical_moment_sequence = CanonicalMomentSequence(raw_moment_truth)




dmt = DiscreteMeasureTransform1(raw_moment_truth)

support_alg = PolyRootsSupportAlg()
weight_alg = PolyWeightAlg()

μ = dmt(p_free; support_alg, weight_alg)

st = StieltjesTransform(canonical_moment_sequence, p_free)
poly = denominator(st)

#p_free_vals = fill(1/2, n+1)

vars = @variables x 
poly(x)

# 
opt_constraints = [
    poly(x) ~ 0.0
]
w = weights(st, x, zeros(n), weight_alg)

comp_mat = _companion_matrix(st)
 



