using Optimization, OptimizationMOI, SpatialBranchAndBound, Ipopt
using Test
using ForwardDiff

f(x, p = nothing) = (500/(300*30*sqrt((54.5 - x[1])/5000)))^(3//5)

500, 30, 54.5, Zᵥ

xL = [49.0]
xU = [51.0]

x0 = (xL .+ xU)/2

x_range = LinRange(xL[1], xU[1], 100)

IntervalBox(xL, xU)
z = [H([x]) for x in x_range]

using Plots
Plots.plot(x_range, z)

# Relaxations: 
using McCormick

N = length(x0)
MC_f_in = [MC{N,Diff}(x0[j], IntervalBox(xL, xU)[j], j) for j in 1:N]
H(MC_f_in)