using TaylorModels, ReachabilityAnalysis
using Plots, LinearAlgebra
const RA = ReachabilityAnalysis

# %%: 1. Example problem: 
@taylorize function jet_engine!(dx, x, params, t)
    dx[1] = -x[2] - 1.5 * x[1]^2 - 0.5 * x[1]^3 - 0.5
    dx[2] = 3 * x[1] - x[2]
    return dx
end

u0_lb = [0.8, 0.8]
u0_high=[1.2, 1.2]

#u0_lb = [0.8, 0.8]
#u0_high=[1.2, 1.2]

T = 5.0 # Total time horizon
dom = Hyperrectangle(; low=u0_lb, high=u0_high)  #define from LazySets.jl
sys = @system(x' = jet_engine!(x), dim:2)
prob = IVP(sys, dom)
alg = TMJets(abstol=1e-15, orderT=8, orderQ=3, adaptive=true)

# Solve for flowmap
@time sol = solve(prob; T, alg);

# %%: Helper functions: 
# Compute set of Kooman pullbacks for given time. 
function Kg(S::RA.ReachSolution, t) # Computes the f[2]
    Sₜ = evaluate(S(t), interval(t))
    Sₜ[2]  
end

G_low(x, t; sol = sol) = Kg(sol, t).pol(x) + low(Kg(sol, t).rem) # Vector{Float64} to Float64, IntervalBox to Interval
G_high(x, t; sol = sol) = Kg(sol, t).pol(x) + high(Kg(sol, t).rem)  # Float64 to Float64, Intervals to Interval

#G_low_xt(xt; sol = sol) = Kg(sol, xt[3]).pol(xt[1:2]) + low(Kg(sol, xt[1:2]).rem) # Vector{Float64} to Float64, IntervalBox to Interval


function G_grad(dx, x, t; sol = sol) 
    # Symbolic gradient due to Taylor polynomial
    # NOTE: becasue a TaylorModel is of the form pₘ(x-x₀) + [I] (polynomial + interval), the derivative of the upper and lower bounds is equal to the derivative of the pₘ
    dx[1] = derivative(polynomial(Kg(sol, t)), (1, 0))(x)
    dx[2] = derivative(polynomial(Kg(sol, t)), (0, 1))(x)
    nothing
end

unnormalize(x; dom = dom) = x .* RA.radius_hyperrectangle(dom) + RA.center(dom)
unnormalize_x1(x1; dom = dom) = x1 * RA.radius_hyperrectangle(dom)[1] + RA.center(dom)[1]
unnormalize_x2(x2; dom = dom) = x2 * RA.radius_hyperrectangle(dom)[2] + RA.center(dom)[2] 


