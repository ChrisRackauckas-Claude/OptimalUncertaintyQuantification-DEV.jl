using Pkg;
cd(@__DIR__);
Pkg.activate(".")
using CanonicalMoments,
    ForwardDiff,
    SpatialBranchAndBound,
    OptimizationMOI,
    Ipopt,
    ReachabilityAnalysis,
    TaylorModels,
    Plots,
    Polyhedra,
    OrdinaryDiffEq
import GLMakie
const RA = ReachabilityAnalysis

# Helper functions
# Compute set of Kooman pullbacks for given time. 
function Kg(S::RA.ReachSolution, t)
    Sₜ = evaluate(S(t), interval(t))
    g(Sₜ)
end

# RA.jl normalizes the domain to [-1, 1]ⁿ. Maps back to original domain
unnormalize(x, dom) = x .* RA.radius_hyperrectangle(dom) + RA.center(dom)
normalize_tm(x, dom) = (x - RA.center(dom)) ./ RA.radius_hyperrectangle(dom)

# Extract high/low for set of response functions
function G_low(p::T, params) where {T}
    G, lb, ub, constraints, dom = params
    n = length(constraints[1]) + 1
    _p = [p[1:n], p[(n+1):2n]]
    myG(x) = G.pol(normalize_tm(x, dom)) + (eltype(T) <: ForwardDiff.Dual ? 0 : G.rem)

    inf(pof(lb, ub, constraints, myG, _p))
end
function G_high(p::T, params) where {T}
    G, lb, ub, constraints, dom = params
    n = length(constraints[1]) + 1
    _p = [p[1:n], p[(n+1):2n]]
    myG(x) = G.pol(normalize_tm(x, dom)) + (eltype(T) <: ForwardDiff.Dual ? 0 : G.rem)

    -sup(pof(lb, ub, constraints, myG, _p))
end


# define ambiguity set
lb = [0.8, 0.8]
ub = [2, 2.0]
μx1 = (lb[1] + ub[1])/2
μy1 = (lb[2] + ub[2])/2
μx2 = ((ub[1] - μx1)/3)^2 + μx1^2
μy2 = ((ub[2] - μy1)/3)^2 + μy1^2

σx = (ub[1] - μx1)/3
σy = (ub[2] - μy1)/3

constraints = [   #1st, 2nd raw moments
    [μx1],#, μx2],
    [μy1],#, μy2],
]

# Define quantity of interest
g(x) = x[1]^3 + x[2]^2

# Solve TaylorModel rigorous surrogate for EOM.
@taylorize function mg!(dx, x, params, t)
    dx[1] = -x[2] - 1.5 * x[1]^2 - 0.5 * x[1]^3 - 0.5
    dx[2] = 3 * x[1] - x[2]
    return dx
end

T = 5.0 # Total time horizon
dom = Hyperrectangle(; low = lb, high = ub)  #define from LazySets.jl
sys = @system(x' = mg!(x), dim:2)
prob = IVP(sys, dom)
alg = TMJets(abstol = 1e-15, orderT = 8, orderQ = 4, adaptive = true)

# Solve for flowmap
@time S = solve(prob; T, alg);

# Evaluate pull-back of quantity of interest g at time t. G is the set of possible response functions for OUQ
t = 2.3737262692890924
G = Kg(S, t)

# Define OUQ model params.
params = (G, lb, ub, constraints, dom)

# Test functions to compute high, low, grad of response set G evaluated at zero
n = length(constraints[1])+1
G_low(zeros(2n), params)
G_high(zeros(2n), params)
ForwardDiff.gradient(x->G_low(x, params), 0.5ones(2n))
ForwardDiff.gradient(x->G_high(x, params), 0.5ones(2n))

# Solve global min
alg = SpatialBABOptimizer(;
    LBD_routine = IntervalLBD(),
    UBD_routine = OptimizationMOI.MOI.OptimizerWithAttributes(
        Ipopt.Optimizer,
        "print_level" => 0,
        "constr_viol_tol" => 1e-10,
    ),
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 10,
    abstol = 1e-3,
)

F_low = OptimizationFunction(G_low, Optimization.AutoForwardDiff())
prob_min = OptimizationProblem(
    F_low,
    0.5*ones(2n),
    params,
    lb = zeros(2n),
    ub = ones(2n),
    sense = MinSense,
)
@time global_sol_min, bab_tree_min = SpatialBranchAndBound.global_solve(prob_min, alg)
global_min = bab_tree_min.global_ubd#bound
xmin = bab_tree_min.global_sol

# Solve global max
F_high = OptimizationFunction(G_high, Optimization.AutoForwardDiff())
prob_max = OptimizationProblem(
    F_high,
    0.5*ones(2n),
    params,
    lb = zeros(2n),
    ub = ones(2n),
    sense = MinSense,
)
@time global_sol_max, bab_tree_max = SpatialBranchAndBound.global_solve(prob_max, alg)
global_max = -bab_tree_max.global_ubd#bound
xmax = bab_tree_max.global_sol

# Construct measure from solution
weight_tol = 1e-3
μ_lb = measure(lb, ub, constraints, [xmin[1:n], xmin[(n+1):2n]]; tol = weight_tol)
μ_ub = measure(lb, ub, constraints, [xmax[1:n], xmax[(n+1):2n]]; tol = weight_tol)

# Plot data setup
nxpts = 51;
nypts = 51
xpts = LinRange(lb[1], ub[1], nxpts)
ypts = LinRange(lb[2], ub[2], nypts)
pullback_mid = [mid(G(normalize_tm([_x, _y], dom))) for _y in ypts, _x in xpts]
pullback_err = [diam(G(normalize_tm([_x, _y], dom)))/2 for _y in ypts, _x in xpts]

# Plot pull-back and support of extremizing measures
begin
    plt1 = scatter([1.0], [1.0], lab = nothing, ms = 0, aspect_ratio = :equal)
    plot!(dom, leg = :topleft)
    contourf!(xpts, ypts, pullback_mid)
    xlb = μ_lb.x
    xub = μ_ub.x
    scatter!(
        getindex.(xlb, 1),
        getindex.(xlb, 2),
        lab = "μ lower",
        c = :black,
        markersize = 8,
    )
    scatter!(
        getindex.(xub, 1),
        getindex.(xub, 2),
        lab = "μ upper",
        c = :red,
        markersize = 8,
    )
    xlabel!("x")
    ylabel!("y")
    # title!("Kₜg")
end


# Simulate trajectory of support of measure
prob_de = ODEProblem(mg!, μ_lb.x[1], (0.0, T))
eprob = EnsembleProblem(prob_de, μ_lb.x)
sol_demin = solve(eprob, Tsit5(), trajectories = length(μ_lb.x))

eprob = EnsembleProblem(prob_de, μ_ub.x)
sol_demax = solve(eprob, Tsit5(), trajectories = length(μ_ub.x))

# Plot true reachset
## Sim boundary
u0sx = [
    LinRange(lb[1], ub[1], 50);
    fill(ub[1], 50);
    LinRange(ub[1], lb[1], 50);
    fill(lb[1], 50);
]

u0sy = [
    fill(ub[2], 50);
    LinRange(ub[2], lb[2], 50);
    fill(lb[2], 50);
    LinRange(lb[2], ub[2], 50);
]

boundary = map(u0sx, u0sy) do x, y
    [x, y]
end

prob_func(prob, i, repeat) = remake(prob, u0 = boundary[i])
eprob = EnsembleProblem(prob_de; prob_func)
esol = solve(eprob, Tsit5(), trajectories = length(u0sx))
pts_boundary = map(esol) do sol
    sol(t)
end

# Plot reachset and extremizing measures
begin
    plt_base = plot(S; vars = (1, 2), alpha = 0.05, aspect_ratio = :equal)
    plot!(dom, alpha = 1)
    plot!(S(t), vars = (1, 2))
    plot!(getindex.(pts_boundary, 1), getindex.(pts_boundary, 2), c = :black, lab = nothing)
    plot!(sol_demax, vars = (1, 2), tspan = (0, t), lw = 2, label = "maximizer", c = :red)
    plot!(sol_demin, vars = (1, 2), tspan = (0, t), lw = 2, label = "minimizer", c = :black)
    xlabel!("x")
    ylabel!("y")

    plts = map(1:2, ("x", "y")) do i, lab
        p = plot(S, vars = (0, i), linealpha = 0, leg = false)
        plot!(sol_demax, vars = (0, i), tspan = (0, t), lw = 2, c = :red)
        plot!(sol_demin, vars = (0, i), tspan = (0, t), lw = 2, c = :black)
        vline!([t], color = :green)
        xlabel!("t")
        ylabel!(lab)
        xlims!(0.0, T)
        p
    end

    layout = @layout [a{0.5w} grid(2, 1)]
    p1 = plot(plt_base, plts...; layout)
end

#### Evolution of pullback and support. Solving OUQ at discrete times
ts = LinRange(0, 4.5, 200)[2:(end-1)]

u0_min = deepcopy(prob_min.u0)
u0_max = deepcopy(prob_max.u0)
ress = map(ts) do t
    G = Kg(S, t)

    prob = remake(prob_min, p = (G, lb, ub, constraints, dom), u0 = u0_min)
    global_sol_min, bab_tree_min = SpatialBranchAndBound.global_solve(prob, alg)
    # global_min = global_sol_min.bound
    # xmin = global_sol_min.solution
    global_min = bab_tree_min.global_ubd#bound
    xmin = bab_tree_min.global_sol
    u0_min .= xmin


    prob = remake(prob_max, p = (G, lb, ub, constraints, dom), u0 = u0_max)
    global_sol_max, bab_tree_max = SpatialBranchAndBound.global_solve(prob, alg)
    # global_max = -global_sol_max.bound
    # xmax = global_sol_max.solution
    global_max = -bab_tree_max.global_ubd#bound
    xmax = bab_tree_max.global_sol
    u0_max .= xmax

    weight_tol = 1e-2
    q_lb = [xmin[1:n], xmin[(n+1):2n]]
    q_ub = [xmax[1:n], xmax[(n+1):2n]]
    μ_lb = measure(lb, ub, constraints, q_lb; tol = weight_tol)
    μ_ub = measure(lb, ub, constraints, q_ub; tol = weight_tol)


    q_lb_filt = map(q_lb, μ_lb.ind_weights) do q, w
        r = filter(z->z[2] > weight_tol, collect(zip(q, w)))
        getindex.(r, 1)
    end

    q_ub_filt = map(q_ub, μ_ub.ind_weights) do q, w
        r = filter(z->z[2] > weight_tol, collect(zip(q, w)))
        getindex.(r, 1)
    end





    q_lb = CanonicalMoments._tensor(q_lb_filt)
    # @show q_lb
    # P = CanonicalMoments.moments_to_canonical.(lb, ub, constraints, q_lb)
    # X = CanonicalMoments.canonical_to_position.(lb, ub, P)
    # Ω = CanonicalMoments.position_to_weight.(X, constraints)



    q_ub = CanonicalMoments._tensor(q_ub_filt)




    (; global_min, global_max, μ_lb, μ_ub, q_lb, q_ub)
end

# Animate flow of measures
anim = @animate for idx ∈ 1:length(ts)
    t = ts[idx]
    res = ress[idx]
    G = Kg(S, t)
    pullback_mid = [mid(G(normalize_tm([_x, _y], dom))) for _y in ypts, _x in xpts]'
    plt1 = scatter([1.0], [1.0], lab = nothing, ms = 0, aspect_ratio = :equal)
    plot!(dom, leg = :topleft)
    contourf!(xpts, ypts, pullback_mid)
    xlb = res.μ_lb.x
    xub = res.μ_ub.x
    scatter!(
        getindex.(xlb, 1),
        getindex.(xlb, 2),
        lab = "μ lower",
        c = :black,
        markersize = 8,
    )
    scatter!(
        getindex.(xub, 1),
        getindex.(xub, 2),
        lab = "μ upper",
        c = :red,
        markersize = 8,
        marker = :square,
    )
    # scatter!(getindex.(xlb, 1), getindex.(xlb, 2), lab = "μ lower", marker_z = res.μ_lb.weight, markersize = 8, colorbar_entry = false, color = :bamako)
    # scatter!(getindex.(xub, 1), getindex.(xub, 2), lab = "μ upper", marker_z = res.μ_ub.weight, markersize = 8, colorbar_entry = false, color = :devon, marker = :square)
    xlabel!("x")
    ylabel!("y")
    _title = "t = $(round(t, digits = 2)),   𝔼[g] ∈ [$(round(res.global_min, digits = 3)), $(round(res.global_max, digits = 3))]"

    prob_de = ODEProblem(mg!, res.μ_lb.x[1], (0.0, t))
    eprob = EnsembleProblem(prob_de, res.μ_lb.x)
    sol_demin = solve(eprob, Tsit5(), trajectories = length(res.μ_lb.x))

    eprob = EnsembleProblem(prob_de, res.μ_ub.x)
    sol_demax = solve(eprob, Tsit5(), trajectories = length(res.μ_ub.x))

    # plts = map(1:2, ("x", "y")) do i, lab
    #     p = plot(S, vars = (0,i), linealpha =0, leg = false)
    #     scatter!(sol_demin, vars = (0, i), tspan = (t,t), c = :black, markersize=2)
    #     scatter!(sol_demax, vars = (0, i), tspan = (t,t), c = :red, marker = :square, markersize = 2)
    #     vline!([t], color = :green)
    #     xlabel!("t")
    #     ylabel!(lab)
    #     xlims!(0.0, T)
    #     p
    # end

    pts_boundary = map(esol) do sol
        sol(t)
    end

    plt2 = plot(S, vars = (1, 2), linealpha = 0, leg = false)
    plot!(dom, alpha = 1)
    plot!(S(t), vars = (1, 2))
    plot!(getindex.(pts_boundary, 1), getindex.(pts_boundary, 2), c = :black, lab = nothing)

    scatter!(sol_demin, vars = (1, 2), tspan = (t, t), c = :black, markersize = 4)
    scatter!(
        sol_demax,
        vars = (1, 2),
        tspan = (t, t),
        c = :red,
        markersize = 4,
        marker = :square,
    )
    # layout = @layout [a{0.65w} grid(2,1)]
    # p1 = plot(plt1, plts...; layout, plot_title = _title)
    plot(plt1, plt2, plot_title = _title)
end

# save animation
gif(anim, "measure_flow.gif"; fps = 6)

# Plot flow in free Canonical moment space
ypts_norm = LinRange(0, 1, length(ypts))
xpts_norm = LinRange(0, 1, length(xpts))
anim = @animate for idx ∈ 1:length(ts)
    t = ts[idx]
    res = ress[idx]
    G = Kg(S, t)
    pullback_mid = [mid(G(normalize_tm([_x, _y], dom))) for _y in ypts, _x in xpts]'
    plt1 = scatter([1.0], [1.0], lab = nothing, ms = 0, aspect_ratio = :equal)
    plot!(dom, leg = :topleft)
    contourf!(xpts, ypts, pullback_mid)
    xlb = res.μ_lb.x
    xub = res.μ_ub.x
    scatter!(
        getindex.(xlb, 1),
        getindex.(xlb, 2),
        lab = "μ lower",
        c = :black,
        markersize = 8,
    )
    scatter!(
        getindex.(xub, 1),
        getindex.(xub, 2),
        lab = "μ upper",
        c = :red,
        markersize = 8,
        marker = :square,
    )
    # scatter!(getindex.(xlb, 1), getindex.(xlb, 2), lab = "μ lower", marker_z = res.μ_lb.weight, markersize = 8, colorbar_entry = false, color = :bamako)
    # scatter!(getindex.(xub, 1), getindex.(xub, 2), lab = "μ upper", marker_z = res.μ_ub.weight, markersize = 8, colorbar_entry = false, color = :devon, marker = :square)
    xlabel!("x")
    ylabel!("y")
    _title = "t = $(round(t, digits = 2)),   𝔼[g] ∈ [$(round(res.global_min, digits = 3)), $(round(res.global_max, digits = 3))]"

    qlb = res.q_lb
    qub = res.q_ub

    P = moments_to_canonical.(ql, qu, c, p_free)
    X = canonical_to_position.(ql, qu, P)

    q_pullback_mid =
        [mid(G(normalize_tm([_x, _y], dom))) for _y in ypts_norm, _x in xpts_norm]'
    plt2 = scatter(
        getindex.(qlb, 1),
        getindex.(qlb, 2),
        c = :black,
        markersize = 8,
        aspect_ratio = :equal,
        lab = nothing,
    )
    scatter!(
        getindex.(qub, 1),
        getindex.(qub, 2),
        c = :red,
        markersize = 8,
        marker = :square,
        lab = nothing,
    )
    xlims!(0.0, 1.0)
    ylims!(0.0, 1.0)
    xlabel!("q₁")
    ylabel!("q₂")

    plot(plt1, plt2, plot_title = _title)
end

gif(anim, "measure_flow_v_momentspace.gif"; fps = 6)

# plot in canonical moment space
begin
    qlb = getfield.(ress, :q_lb)
    qub = getfield.(ress, :q_ub)
    qlb
    # scatter([1.0], [1.0], lab = nothing, ms = 0, aspect_ratio = :equal)
    qlbx = mapreduce(vcat, qlb) do q
        getindex.(q, 1)
    end
    qlby = mapreduce(vcat, qlb) do q
        getindex.(q, 2)
    end
    qubx = mapreduce(vcat, qub) do q
        getindex.(q, 1)
    end
    quby = mapreduce(vcat, qub) do q
        getindex.(q, 2)
    end

    plt = scatter(qlbx, qlby, aspect_ratio = :equal, lab = nothing, c = :black)#, markersize = 8, aspect_ratio = :equal, marker = :square)
    scatter!(qubx, quby, lab = nothing, c = :red, marker = :square)#, markersize = 8)
    xlims!(0.0, 1.0)
    ylims!(0.0, 1.0)
    xlabel!("q₁")
    plt
end





# Plot evolution of expectation 
begin
    plot(
        ts,
        getfield.(ress, :global_min),
        fillrange = getfield.(ress, :global_max),
        lab = "𝔼[g]",
    )
    d = getfield.(ress, :global_max) - getfield.(ress, :global_min)
    plot!(ts, d, lw = 3, lab = "𝔼[g] Diameter")
    xlabel!("t")
    # ylabel!("𝔼[g]")
end



### 3D animate flow via Makie Animation
import GLMakie

# get extrema of pull-back
Gext = map(1:length(ts)) do idx
    t = ts[idx]
    G = Kg(S, t)
    pullback_mid = [mid(G(normalize_tm([_x, _y], dom))) for _y in ypts, _x in xpts]
    extrema(pullback_mid)
end

Gmin = minimum(x->x[1], Gext)
Gmax = maximum(x->x[2], Gext)

# Makie plot w/ time slider
begin
    cmap = :viridis
    figsize = (1250, 600)
    fig = GLMakie.Figure(size = figsize)

    sl_x = GLMakie.Slider(fig[2, 1:3], range = 1:length(ts), startvalue = 1)
    t = GLMakie.@lift(ts[$(sl_x.value)])
    res = GLMakie.@lift(ress[$(sl_x.value)])
    G = GLMakie.@lift(Kg(S, $t))

    ax = GLMakie.Axis3(
        fig[1, 1],
        aspect = :data,
        perspectiveness = 0.5,
        elevation = π / 9,
        xzpanelcolor = (:black, 0.75),
        yzpanelcolor = (:black, 0.75),
        xypanelcolor = (:black, 0.75),
        zgridcolor = :grey,
        ygridcolor = :grey,
        xgridcolor = :grey,
        zlabel = "Weight",
        zticks = LinRange(0.0, 1.0, 5),
        title = GLMakie.@lift("t = $(round($t, digits = 2))"),
        titlesize = 30,
    )

    pullback_mid =
        GLMakie.@lift([mid($G(normalize_tm([_x, _y], dom))) for _y in ypts, _x in xpts]')

    levels = 20
    cf = GLMakie.contourf!(
        ax,
        xpts,
        ypts,
        pullback_mid;
        levels,
        transformation = (:xy, 0),
        colormap = cmap,
    )

    xlb = GLMakie.@lift($res.μ_lb.x)
    wlb = GLMakie.@lift($res.μ_lb.weight)
    ps_lb = GLMakie.@lift(map($xlb, $wlb) do x, w
        GLMakie.Point3(x..., w)
    end)
    xub = GLMakie.@lift($res.μ_ub.x)
    wub = GLMakie.@lift($res.μ_ub.weight)
    ps_ub = GLMakie.@lift(map($xub, $wub) do x, w
        GLMakie.Point3(x..., w)
    end)

    GLMakie.stem!(
        ax,
        ps_lb,
        trunkwidth = 0,
        stemwidth = 5,
        markersize = 20,
        color = :black,
        overdraw = true,
    )
    GLMakie.stem!(
        ax,
        ps_ub,
        trunkwidth = 0,
        stemwidth = 5,
        stemcolor = :red,
        markersize = 20,
        marker = :rect,
        color = :red,
        overdraw = true,
    )

    GLMakie.zlims!(ax, 0, 1)
    GLMakie.xlims!(ax, lb[1], ub[1])
    GLMakie.ylims!(ax, lb[2], ub[2])

    ax2 = GLMakie.Axis3(
        fig[1, 3],
        aspect = :equal,
        perspectiveness = 0.5,
        elevation = π / 9,
        xzpanelcolor = (:black, 0.75),
        yzpanelcolor = (:black, 0.75),
        xypanelcolor = (:black, 0.75),
        zgridcolor = :grey,
        ygridcolor = :grey,
        xgridcolor = :grey,
        zlabel = "g(x)",
        title = GLMakie.@lift("t = $(round($t, digits = 2))"),
        titlesize = 30,
    )
    surf = GLMakie.surface!(
        ax2,
        xpts,
        ypts,
        pullback_mid;
        colormap = cf._computed_colormap,
        transparency = false,
    )


    ps_lb2 = GLMakie.@lift(map($xlb, $wlb) do x, w
        v = mid($G(normalize_tm(x, dom)))
        GLMakie.Point3(x..., v)
    end)
    ps_ub2 = GLMakie.@lift(map($xub) do x
        GLMakie.Point3(x..., mid($G(normalize_tm(x, dom))))
    end)

    GLMakie.scatter!(
        ax2,
        ps_lb2,
        color = :black,
        depthsorting = true,
        markersize = 20,
        overdraw = true,
    )
    GLMakie.scatter!(
        ax2,
        ps_ub2,
        color = :red,
        depthsorting = true,
        markersize = 20,
        overdraw = true,
        marker = :rect,
    )

    GLMakie.zlims!(ax2, Gmin, Gmax)
    GLMakie.xlims!(ax2, lb[1], ub[1])
    GLMakie.ylims!(ax2, lb[2], ub[2])

    GLMakie.Colorbar(
        fig[1, 2],
        cf,
        height = GLMakie.Relative(0.5),
        colorrange = (Gmin, Gmax),
        width = 15,
        ticklabelspace = 10,
    )
    fig
end

# animate and save plot
GLMakie.record(fig, "measure_flow3D.mp4", 1:length(ts); framerate = 6) do idx
    sl_x.value[] = idx
end
