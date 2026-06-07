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

@named model = System(model_eqns, t, vars, [])


###########################################################
# 2. Uncertainty information: 

rand_vars = @random_variables begin
    Independent(x0, bounds = (0.8, 1.2))
    Independent(y0, bounds = (0.8, 1.2))
end

constraints = [
    𝔼(x0) ~ 1.0
    𝔼(y0) ~ 1.0
#=     𝔼(x0^2) ~ 1.0
    𝔼(y0^2) ~ 1.0 =#
]

objective = ℙ(EvalAt(2.5)(y) ≲ -3.1)

# Currently only initial conditions can be uncertain.
u0_map = Dict(x => x0, y => y0)
flowmap = ReachabilityFlowmap(TMJets(abstol=1e-4, orderT=4, orderQ=2, adaptive=true))
ivp_model = OUQIVPSystem(model; u0map = u0_map, tspan = (0.0, 5.0), flowmap)

ouq_sys = OUQSystem(;
    objective,
    model = ivp_model,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg = StengerCanonicalMoments(),
)

ouq_prob = OUQProblem(ouq_sys, OptimizationLang(Oracle()))


# In the OptimizationBBO_Solver tests package:
@time sol = solve(ouq_prob.optim_model, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 1000, maxtime = 20.0, verbose = true)
