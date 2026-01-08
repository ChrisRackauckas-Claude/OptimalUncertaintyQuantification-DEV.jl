using CanonicalMoments,
    InteractiveUtils,
    Statistics,
    SpecialFunctions,
    LinearAlgebra,
    PolynomialRoots,
    StaticArrays
function beta_canonical_moment(α, β, n)
    if isodd(n)
        j = (n + 1)/2
        (β + j) / (2j + α + β)
    else
        j = n/2
        j / (2j + 1 + α + β)
    end
end
# Raw to Canonical: 
#Beta Distribution
beta_raw_moment(α, β, n) = beta(β + 1 + n, α + 1) / beta(β + 1, α + 1)
# Mean: 
α = 5
β = 1

c1 = beta_raw_moment(α, β, 1)
c2 = beta_raw_moment(α, β, 2)
#c3 = beta_raw_moment(α, β, 3)

rms = RawMomentSequence([c1, c2], 0.0, 1.0)
urms = UnitIntervalRawMomentSequence(rms)
cms = CanonicalMomentSequence(rms)

cms_truth = CanonicalMomentSequence(beta_canonical_moment.(α, β, 1:2), 0.0, 1.0)

# Getting the weight and supports of the extremal measure associated with the canonical moments: 
support_alg = PolyRootsSupportAlg()
weight_alg = LinearSolveWeightAlg()

n = 3 # number of raw moments
m = 2n+1 # Number of support points? 
as = (1, 0)
bs = (10, 1)

uniform_raw_moment(a, b, n) = (b^(n+1) - a^(n+1)) / ((n+1)*(b-a))

raws_truth = (uniform_raw_moment.(as[1], bs[1], 1:m), beta_raw_moment.(5, 7, 1:m))

i = 1
rms = RawMomentSequence(raws_truth[i], as[i], bs[i])
cms = CanonicalMomentSequence(rms)

rms_part = RawMomentSequence(raws_truth[i][1:n], as[i], bs[i])
dmt = DiscreteMeasureTransform1(rms_part)


μ = dmt(moments(cms)[(n+1):end]; support_alg, weight_alg)

x = support(dm)
w = weights(dm)

for (k, truth) in enumerate(raws_truth[i])
    @show "k: $k, truth: $truth"
    @show "expectation: $(expectation(x->x^k, μ))"
    expectation(x->x^k, μ) ≈ truth
end
