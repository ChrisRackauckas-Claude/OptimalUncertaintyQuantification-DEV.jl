using ReachabilityAnalysis, TaylorModels, Optimization, OptimizationOptimJL, Plots, LinearAlgebra
const RA = ReachabilityAnalysis

# Helper functions

# Compute set of Kooman pullbacks for given time. 
function Kg(S::RA.ReachSolution, t)
    Sₜ = evaluate(S(t), interval(t))
    g(Sₜ)
end

# Extract high/low for set of response functions
G_low(x, G::TaylorModelN) = low(G(x))
G_high(x, G::TaylorModelN) = high(G(x))

function G_grad(dx, x, G::TaylorModelN) 
    # Symbolic gradient due to Taylor polynomial
    # NOTE: becasue a TaylorModel is of the form pₘ(x-x₀) + [I] (polynomial + interval), the derivative of the upper and lower bounds is equal to the derivative of the pₘ
    dx[1] = derivative(polynomial(G), (1, 0))(x)
    dx[2] = derivative(polynomial(G), (0, 1))(x)
    nothing
end

# RA.jl normalizes the domain to [-1, 1]ⁿ. Maps back to original domain
unnormalize(x, dom) = x .* RA.radius_hyperrectangle(dom) + RA.center(dom)

# Problem Setup, play around with changing the observable. Note that we don't need to resolve the ODE. Once the TaylorModel ODE solution is available, any observable can be computed quickly.
g(x) = x[2] # quantity of interest
g_grad(x) = [0, 1]

# g(x) = (x[2] + 3.0)^2 # distance from y = -3
# g_grad(x) = [0, 2*x[2]]

# g(x) = sum(x.^2) # distance from origin
# g_grad(x) = 2*x

@taylorize function jet_engine!(dx, x, params, t)
    dx[1] = -x[2] - 1.5 * x[1]^2 - 0.5 * x[1]^3 - 0.5
    dx[2] = 3 * x[1] - x[2]
    return dx
end

T = 5.0 # Total time horizon
dom = Hyperrectangle(; low=[0.8, 0.8], high=[1.2, 1.2])  #define from LazySets.jl
sys = @system(x' = jet_engine!(x), dim:2)
prob = IVP(sys, dom)
alg = TMJets(abstol=1e-15, orderT=8, orderQ=3, adaptive=true)

# Solve for flowmap
@time S = solve(prob; T, alg);

# Evaluate pull-back of quantity of interest g at time t. G is the set of possible response functions for OUQ
t = 2.5
G = Kg(S, t)

# Test functions to compute high, low, grad of response set G evaluated at zero
G_low(zeros(2), G)
G_high(zeros(2), G)
dx = zeros(2); G_grad(dx, zeros(2), G); dx

# Optimize Lower bound
# NOTE the optimization bounds and starting point. Because RA.jl normalizes the domain to [-1, 1]ⁿ, I am optimizing over that domain and the "unnormalize" the solution
#= F = OptimizationFunction(G_low; grad = G_grad)
param = G
prob_min = OptimizationProblem(F, zeros(2), param, 
            lb = -ones(2), ub = ones(2),
            sense = MinSense
)
sol_min = solve(prob_min, NelderMead())

minval = sol_min.objective
minimizer = unnormalize(sol_min, dom)

# Optimize Upper bound
F = OptimizationFunction(G_high; grad = G_grad)
prob_max = OptimizationProblem(F, zeros(2), param, 
            lb = -ones(2), ub = ones(2),
            sense = MaxSense
)
sol_max = solve(prob_max, NelderMead())

maxval = -sol_max.objective
maximizer = unnormalize(sol_max, dom) =#

# Plot Results
#= using OrdinaryDiffEq
prob_de = ODEProblem(jet_engine!, minimizer, (0.0, t), param)
sol_demin = solve(prob_de, Tsit5())
sol_demax = solve(remake(prob_de, u0 = maximizer), Tsit5())

begin
    plt_base = plot(S; vars = (1,2), alpha = .05, aspect_ratio = :equal)
    plot!(dom, alpha = 1)
    plot!(S(t), vars = (1,2))
    plot!(sol_demax, vars = (1,2), lw = 2, label = "maximizer")
    plot!(sol_demin, vars = (1,2), lw = 2, label = "minimizer")
    xlabel!("x")
    ylabel!("y")

    plts = map(1:2, ("x", "y")) do i, lab
        p = plot(S, vars = (0,i), linealpha =0, leg = false)
        plot!(sol_demax, vars = (0,i), lw = 2)
        plot!(sol_demin, vars = (0,i), lw = 2)
        vline!([t], color = :green)
        xlabel!("t")
        ylabel!(lab)
        xlims!(0.0, T)
        p
    end

    layout = @layout [a{0.5w} grid(2,1)]
    p1 = plot(plt_base, plts...; layout)
end =#

# Extension for optimizing for all times
function time_state(z, S)
    t = z[1]
    x = @view z[2:end]
    G = Kg(S, t)
    G_low(x, G)
end

function time_state_grad(dz, z, S)
    t = z[1]
    x = z[2:3] # @view not working downstream w/ TaylorModels

    Sₜ = S(t)
    dt = derivative.(polynomial(Sₜ), 1)
    dz[1] = g_grad(x)' * dt(t)(x)

    G = Kg(S, t)
    @views G_grad(dz[2:3], x, G) 
    nothing
end

z = [2.5, 0.5, 0.5]
z = sol_min.u
dz = zeros(3)

time_state_grad(dz, z, S)

using FiniteDifferences

function time_state_fd_grad!(dz, z, S)
    #dz .=  grad(central_fdm(2, 1), time_state, z)[1]
    dz .=  grad(backward_fdm(4, 1), time_state, z)[1]
    nothing
end

time_state_fd_grad!(dz, z, S)


F = OptimizationFunction(time_state; grad = time_state_grad);
F = OptimizationFunction(time_state; grad = time_state_fd_grad!);
param = S;
prob_min = OptimizationProblem(F, [1.0, 0, 0,], param, 
            lb = [0.0, -1, -1], ub = [T, 1, 1],
            sense = MinSense
);
sol_min = solve(prob_min, NelderMead())

minval = sol_min.objective
t_min, minimizer = sol_min[1], unnormalize(sol_min[2:3], dom)

F = OptimizationFunction(time_state; grad = time_state_grad)
param = deepcopy(S)
prob_max = OptimizationProblem(F, [1.0, 0, 0,], param, 
            lb = [0.0, -1, -1], ub = [T, 1, 1],
            sense = MaxSense
)
sol_max = solve(prob_max, NelderMead())

maxval = -sol_max.objective
t_max, maximizer = sol_max[1], unnormalize(sol_max[2:3], dom)

# Optimization using OptimizationBBO:
using OptimizationBBO
sol_min_BBO = solve(prob_min, BBO_adaptive_de_rand_1_bin_radiuslimited())#; max_iters = 100000)

# Plot
prob_de = ODEProblem(jet_engine!, minimizer, (0.0, t_min), param)
sol_demin = solve(prob_de, Tsit5())
sol_demax = solve(remake(prob_de, u0 = maximizer, tspan = (0.0, t_max)), Tsit5())

begin
    scatter!(plt_base, [sol_demax[end][1]], [sol_demax[end][2]], label = "max, t=$(round(t_max, digits= 3))")
    scatter!(plt_base, [sol_demin[end][1]], [sol_demin[end][2]], label = "min, t=$(round(t_min, digits= 3))")

    _p = map(plts) do p
        vline!(p, [t_min, t_max])
    end

    scatter!(_p[2], [t_min], [minval])
    scatter!(_p[2], [t_max], [maxval])

    layout = @layout [a{0.5w} grid(2,1)]
    p2 = plot(plt_base, plts...; layout)
end