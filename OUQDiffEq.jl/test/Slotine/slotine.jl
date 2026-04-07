using Symbolics, ModelingToolkit
using TaylorModels
using ReachabilityAnalysis
using OUQBase, OUQDiffEq, DiscreteMeasures


using CanonicalMoments

using OrdinaryDiffEqRosenbrock
using Plots
using ModelingToolkit: t_nounits as t, D_nounits as D
using SciMLBase

const RA = ReachabilityAnalysis

using LazySets

using Test

using OrderedCollections


using Optimization, OptimizationBBO

###########################################################
# 1. ODE model definition: 
vars = @variables begin 
    x(t),
    y(t)
end

pars = @parameters begin 
    #d = -0.5
end

model_eqns = [
    D(x) ~ -y - 1.5 * x^2 - 0.5 * x^3 - 0.5,#+ d
    D(y) ~ 3 * x - y
] 

@named model = ODESystem(model_eqns, t, vars, [])


###########################################################
# 2. Uncertainty information: 

rand_vars = @random_variables begin
    Independent(x0, bounds = (0.8, 1.2))
    Independent(y0, bounds = (0.8, 1.2))
end

information_constraints = [
    𝔼(x0) ~ 1.0
    𝔼(y0) ~ 1.0
#=     𝔼(x0^2) ~ 1.0
    𝔼(y0^2) ~ 1.0 =#
]

admissible_set = AdmissibleSet(rand_vars, information_constraints)

objective = ℙ(EvalAt(2.5)(y) ≲ -3.1)

# Currently only initial conditions can be uncertain. 
u0_map = Dict(x => x0, y => y0)

ouq_sys = OUQSystem(; objective, admissible_set, reduction_alg = StengerCanonicalMoments(), model, metadata = Dict(:timespan => (0.0, 5.0), :u0_map => u0_map))

sense = :Minimize
range_bounding_alg = TMJets(abstol=1e-4, orderT=4, orderQ=2, adaptive=true)
ouq_prob = OUQProblem(ouq_sys, sense, OptimizationModel(), Oracle(); range_bounding_alg)


# In the OptimizationBBO_Solver tests package:
@time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 20.0, verbose = true)