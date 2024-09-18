using OrdinaryDiffEq, IntervalArithmetic
# This is just passing the Interval typre to OrdinaryDiffEq: 

# initial condition
X0 = [-1 .. 1]

# define the problem
function f(dx, x, p, t)
    dx[1] = -x[1] * sin(t)
end

# pass to solvers
@which SciMLBase.prepare_initial_state(X0)
@which ODEProblem(f, X0, (0.0, 2.0))
prob = ODEProblem(f, X0, (0.0, 2.0))

@which solve(prob, Tsit5(), adaptive=false, dt=0.05, reltol=1e-6)
sol = solve(prob, Tsit5(), adaptive=false, dt=0.05, reltol=1e-6)

using LazySets, Plots
using LazySets: Interval

out = [Interval(sol.t[i]) × Interval(sol.u[i][1]) for i in 1:20]

fig = plot(out, xlab="t", ylab="x(t)", lw=3.0, alpha=1., c=:black, marker=:none, lab="", title="Standard integrator with an interval initial condition")

# %% :
using ReachabilityAnalysis

# define the model (same as before)
function f(dx, x, p, t)
    dx[1] = -x[1] * sin(1.0 * t)
end

# define the set of initial states

# define the initial-value problem
dom = Hyperrectangle(; low = [-1.0], high = [1.0])
sys = @system(x' = f(x), dim = 1)

prob = IVP(sys, dom)

alg = TMJets(abstol=1e-15, orderT=8, adaptive=true)
sol = solve(prob; T = 15, alg);


#prob = @ivp(x' = f(x), x(0) ∈ X0, dim=1) # fails

# solve it using a Taylor model method
sol = solve(prob, alg=TMJets21a(abstol=1e-10), T=15)

# visualize the solution in time
fig = plot(sol, vars=(0, 1), xlab="t", ylab="x(t)", title="Specialized (Taylor-model based) integrator")