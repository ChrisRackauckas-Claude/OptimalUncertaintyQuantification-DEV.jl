using Symbolics, SymbolicOUQ
using OptimizationBBO
using SciMLBase
using CanonicalMoments

rand_vars = @random_variables begin
    Independent(x, bounds = (0.0, 2.0))
end

constraints = [
    𝔼(x) ~ 1.0
    𝔼(x^2) ~ 1.3333333333333333
    𝔼(x^3) ~ 2.0
    𝔼(x^4) ~ 3.2
]

admissible_set = AdmissibleSet(rand_vars, constraints)

objective = 𝔼(sin(x))
ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = StengerCanonicalMoments());
constraints_map(ouq_sys)
raw_moments_map(ouq_sys)
p_free_map(ouq_sys)
discrete_measure_map(ouq_sys);

dm_map = discrete_measure_map(ouq_sys)
