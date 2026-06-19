using OrdinaryDiffEq
using LazySets, TaylorModels, ReachabilityAnalysis
using CairoMakie
using OUQBase
using Symbolics, ModelingToolkit
using TaylorSeries
using Optimization
using OptimizationBBO

using Random
Random.seed!(1235)

# ============================================================
# 1. Path setup (same RNG + params as wind-example.jl)
# ============================================================
N = 5
r_max = 5.0
r_path = rand(-r_max:0.1:r_max, N)
Δs_path = rand(1:0.1:2, N)

ix = Int(floor(N / 2))
insert!(r_path, ix, Inf)
insert!(Δs_path, ix, 3)

cs = vcat(0.0, cumsum(Δs_path))
Δθ_seg = Δs_path ./ r_path
θ_all = vcat(-π / 4, -π / 4 .+ cumsum(Δθ_seg))

p0 = Point2f(1.0, 1.0)
θ0 = -π / 4
v̄ = 1.0
r_term = 1.0

inv_r_all = [isinf(ri) ? 0.0 : 1.0 / ri for ri in r_path]
N_seg = length(r_path)

println("Path: $N_seg segments, total arc length = $(round(cs[end]; digits=2))")

# ============================================================
# 2. @taylorize dynamics for a single segment (augmented state)
#
#    State:  u = [t_accum, w̄, θw, θ_base, inv_r, τ]
#    τ is carried as a state variable instead of using the integrator's
#    internal Taylor time variable, because TMJets validation evaluates the
#    RHS on TaylorModel states where `t * u[5]` triggers incompatible
#    Taylor1/TaylorModel promotion.
#
#    Heading on segment:  θ(τ) = θ_base + τ · inv_r
#    Ground speed (velocity triangle):
#        g = w̄ cos(θw − θ) + √( v̄² − w̄² sin²(θw − θ) )
#    ODE:  dt_accum / dτ = 1 / g(τ, w̄, θw)
# ============================================================
@taylorize function seg_dynamics!(du, u, p, t)
    local v_sq = 1.0

    τ_invr = u[6] * u[5]
    heading = u[4] + τ_invr

    delta = u[3] - heading
    c_delta = cos(delta)
    s_delta = sin(delta)

    w_cos = u[2] * c_delta
    w_sin = u[2] * s_delta
    w_sin_sq = w_sin * w_sin
    radical = v_sq - w_sin_sq
    g_speed = w_cos + sqrt(radical)

    du[1] = 1.0 / g_speed
    du[2] = zero(u[2])
    du[3] = zero(u[3])
    du[4] = zero(u[4])
    du[5] = zero(u[5])
    du[6] = one(u[6])

    return du
end


"""
    state_hyperrectangle(vTM)

Return a box enclosure for a TMJets reach set represented as a vector of
`TaylorModel1{TaylorN}` entries. The reach set has two uncertainty layers: the
TaylorModel1 time domain for the last reach-set slice and the normalized
TaylorN state box used internally by validated integration. Evaluating both
layers directly avoids LazySets' zonotope conversion path, which is brittle for
constant TaylorN components in this package combination.
"""
function state_hyperrectangle(vTM)
    normalized_box = symmetric_box(length(vTM), Float64)
    bounds = [evaluate(evaluate(tm, domain(tm)), normalized_box) for tm in vTM]
    @show bounds
    return Hyperrectangle(; low=inf.(bounds), high=sup.(bounds))
end


"""
    flowpipe_rectangles(seg_results)

Project the segment-by-segment TMJets flowpipes onto global arc length and
accumulated travel time. The local arc-length state `τ` is shifted by each
segment's `s_offset`, while state 1 gives the accumulated time bounds.
"""
function flowpipe_rectangles(seg_results)
    rects = []
    for result in seg_results
        s_offset = result.s_offset
        for reachset in result.sol
            H = state_hyperrectangle(set(reachset))
            lo = low(H)
            hi = high(H)
            push!(rects, (
                s_low = s_offset + lo[6],
                s_high = s_offset + hi[6],
                t_low = lo[1],
                t_high = hi[1]))
        end
    end
    return rects
end


"""
    plot_time_flowpipe(seg_results)

Draw the reachable accumulated-time flowpipe over global path arc length. Each
polygon is one boxed TMJets reach set projected to `(s, t_accum)`.
"""
function plot_time_flowpipe(seg_results)
    rects = flowpipe_rectangles(seg_results)
    f = Figure()
    ax = Axis(f[1, 1];
        xlabel="arc length s",
        ylabel="accumulated time",
        title="Reachable travel-time flowpipe")

    for rect in rects
        poly!(ax,
            Point2f[
                (rect.s_low, rect.t_low),
                (rect.s_high, rect.t_low),
                (rect.s_high, rect.t_high),
                (rect.s_low, rect.t_high)
            ];
            color=(:dodgerblue, 0.18),
            strokecolor=(:dodgerblue, 0.45),
            strokewidth=0.5)
    end

    ylims = (
        minimum(rect.t_low for rect in rects),
        maximum(rect.t_high for rect in rects))
    xlims = (
        minimum(rect.s_low for rect in rects),
        maximum(rect.s_high for rect in rects))
    xlims!(ax, xlims...)
    ylims!(ax, ylims...)
    return f
end




# ============================================================
# 3. Segment-by-segment reachability solve
# ============================================================
w̄_lb = 0.1
w̄_ub = 0.7
θw_lb = π / 6
θw_ub = π / 3

X0 = Hyperrectangle(;
    low  = [0.0, w̄_lb, θw_lb, θ_all[1], inv_r_all[1], 0.0],
    high = [0.0, w̄_ub, θw_ub, θ_all[1], inv_r_all[1], 0.0])

alg = TMJets(; abstol=1e-10, orderT=6, orderQ=2, adaptive=true)

seg_results = []
current_X0 = X0

for i in 1:N_seg
    global current_X0

    r_disp = isinf(r_path[i]) ? "∞" : string(round(r_path[i]; digits=2))
    println("  segment $i/$N_seg  Δs=$(round(Δs_path[i]; digits=2))  r=$r_disp")

    sys = @system(x' = seg_dynamics!(x), dim: 6)
    ivp = IVP(sys, current_X0)
    @time sol_seg = solve(ivp; T=Δs_path[i], alg=alg)

    push!(seg_results, (sol=sol_seg, s_offset=cs[i]))

    if i < N_seg
        R_end = state_hyperrectangle(set(sol_seg[end]))
        lo = low(R_end)
        hi = high(R_end)
        current_X0 = Hyperrectangle(;
            low  = [lo[1], lo[2], lo[3], θ_all[i + 1], inv_r_all[i + 1], 0.0],
            high = [hi[1], hi[2], hi[3], θ_all[i + 1], inv_r_all[i + 1], 0.0])
    end
end
println("All segments solved.")

flowpipe_fig = plot_time_flowpipe(seg_results)
save(joinpath(@__DIR__, "reachability_formulation_flowpipe.svg"), flowpipe_fig)

# OUQ formulation :

rand_vars = @random_variables begin
    Independent(w̄, bounds = (w̄_lb, w̄_ub))
    Independent(θw, bounds = (θw_lb, θw_ub))
end

constraints = [
    𝔼(w̄) ~ 0.4
    𝔼(θw) ~ 2*π/9
]

n = 1
reach_sol_normalized_n = TaylorModels.evaluate(seg_results[n].sol(Δs_path[n]), Δs_path[n])

p_1 = TaylorModels.polynomial(reach_sol_normalized_1[1])       # TaylorN polynomial
rem = TaylorModels.remainder(reach_sol_normalized_1[1])      # interval remainder

reach_sol_normalized_2 = TaylorModels.evaluate(seg_results[2].sol(Δs_path[2]), Δs_path[2])
reach_sol_normalized_end = TaylorModels.evaluate(seg_results[end].sol(Δs_path[end]), Δs_path[end])

x_cand_1 = [
    0.0
    w̄
    θw
    0.5
    0.5
    0.5
]

#x_cand_1 = fill(0.5, 6)

time_to_go_1 = TaylorSeries.evaluate(p_1, x_cand_1; sorting = false)

#time_to_go_1 = inf(reach_sol_normalized_1[1](x_cand_1))

#H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

objective_expectation = 𝔼(time_to_go_1) + sup(rem)

ouq_sys_expectation_canonical_moments = OUQSystem(;
    objective=objective_expectation,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg=StengerCanonicalMoments())

ouq_prob = OUQProblem(ouq_sys_expectation_canonical_moments, OptimizationLang(Oracle()))
sol = solve(
    ouq_prob.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters=1000,
    maxtime=60.0,
    verbose=true,
)

sol.objective

R1 = seg_results[1].sol(Δs_path[1])
H1 = state_hyperrectangle(set(R1))

# OUQ objective of expected time to go after 1st segment: 
sol.objective 

# Get reachable set: 
t1_lower = low(H1)[1]
t1_upper = high(H1)[1]

# For all segments: 

# Reconstruct the exact segment input boxes used by the reachability solve.
segment_X0s = Any[X0]

for i in 1:(N_seg - 1)
    R_end = state_hyperrectangle(set(seg_results[i].sol[end]))
    lo = low(R_end)
    hi = high(R_end)

    push!(segment_X0s, Hyperrectangle(;
        low  = [lo[1], lo[2], lo[3], θ_all[i + 1], inv_r_all[i + 1], 0.0],
        high = [hi[1], hi[2], hi[3], θ_all[i + 1], inv_r_all[i + 1], 0.0],
    ))
end

normalize_or_zero(z, lo, hi) = isapprox(lo, hi; atol = 0.0, rtol = 0.0) ?
    0.0 :
    (z - 0.5 * (lo + hi)) / (0.5 * (hi - lo))

state_expr = Any[
    0.0,
    w̄,
    θw,
    θ_all[1],
    inv_r_all[1],
    0.0,
]

remainder_sup = 0.0

for i in 1:N_seg
    reach_sol_i = TaylorModels.evaluate(seg_results[i].sol(Δs_path[i]), Δs_path[i])

    lo = low(segment_X0s[i])
    hi = high(segment_X0s[i])

    x_cand_i = [
        normalize_or_zero(state_expr[1], lo[1], hi[1])
        normalize_or_zero(state_expr[2], lo[2], hi[2])
        normalize_or_zero(state_expr[3], lo[3], hi[3])
        normalize_or_zero(state_expr[4], lo[4], hi[4])
        normalize_or_zero(state_expr[5], lo[5], hi[5])
        normalize_or_zero(state_expr[6], lo[6], hi[6])
    ]

    state_expr = Any[
        TaylorSeries.evaluate(TaylorModels.polynomial(reach_sol_i[j]), x_cand_i; sorting = false)
        for j in 1:6
    ]

    remainder_sup += sup(TaylorModels.remainder(reach_sol_i[1]))

    if i < N_seg
        state_expr[4] = θ_all[i + 1]
        state_expr[5] = inv_r_all[i + 1]
        state_expr[6] = 0.0
    end
end

time_to_go_upper = state_expr[1] + remainder_sup

objective_expectation = 𝔼(time_to_go_upper)

ouq_sys_expectation_canonical_moments = OUQSystem(;
    objective=objective_expectation,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg=StengerCanonicalMoments())

ouq_prob = OUQProblem(ouq_sys_expectation_canonical_moments, OptimizationLang(Oracle()))
sol = solve(
    ouq_prob.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters=500,
    maxtime=60.0,
    verbose=true,
)

sol.objective





#= 


# Recursive approach:    
time_to_go = nothing
remainder_sup = 0.0

for i in 1:N_seg
    reach_sol_i = TaylorModels.evaluate(seg_results[i].sol(Δs_path[i]), Δs_path[i])

    tm_i = reach_sol_i[1]
    p_i = TaylorModels.polynomial(tm_i)
    rem_i = TaylorModels.remainder(tm_i)

    lo = low(segment_X0s[i])
    hi = high(segment_X0s[i])

    t_initial = i == 1 ? 0.0 : time_to_go

    x_cand_i = [
        normalize_or_zero(t_initial, lo[1], hi[1])
        normalize_or_zero(w̄,        lo[2], hi[2])
        normalize_or_zero(θw,        lo[3], hi[3])
        0.0
        0.0
        0.0
    ]

    time_to_go = TaylorSeries.evaluate(p_i, x_cand_i; sorting = false)
    remainder_sup += sup(rem_i)
end

time_to_go_upper = time_to_go + remainder_sup
objective_expectation = 𝔼(time_to_go_upper)


#= 
time_to_go = nothing
remainder_sup = 0.0

for i in 1:N_seg
    reach_sol_i = TaylorModels.evaluate(seg_results[i].sol(Δs_path[i]), Δs_path[i])

    tm_i = reach_sol_i[1]
    p_i = TaylorModels.polynomial(tm_i)
    rem_i = TaylorModels.remainder(tm_i)

    x_cand_i = if i == 1
        [
            0.0
            w̄
            θw
            0.5
            0.5
            0.5
        ]
    else
        [
            time_to_go
            w̄
            θw
            0.5
            0.5
            0.5
        ]
    end

    time_to_go = TaylorSeries.evaluate(p_i, x_cand_i; sorting = false)
    remainder_sup += sup(rem_i)
end

time_to_go_upper = time_to_go + remainder_sup

objective_expectation = 𝔼(time_to_go_upper)
 =#
ouq_sys_expectation_canonical_moments = OUQSystem(;
    objective=objective_expectation,
    constraints,
    random_variable_map = rand_vars,
    reduction_alg=StengerCanonicalMoments())

ouq_prob = OUQProblem(ouq_sys_expectation_canonical_moments, OptimizationLang(Oracle()))
sol = solve(
    ouq_prob.optim_model,
    BBO_adaptive_de_rand_1_bin_radiuslimited();
    maxiters=500,
    maxtime=60.0,
    verbose=true,
)

sol.objective

 =#