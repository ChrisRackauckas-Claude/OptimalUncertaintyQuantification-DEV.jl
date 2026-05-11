using OrdinaryDiffEq
using LazySets, TaylorModels, ReachabilityAnalysis
using CairoMakie

using Random
Random.seed!(1235)

# ============================================================
# 1. Path setup (same RNG + params as wind-example.jl)
# ============================================================
N = 10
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
#    State:  u = [t_accum, w̄, θw, θ_base, inv_r]
#    Indep. variable:  t ≡ τ  (local arc-length within segment)
#
#    Heading on segment:  θ(τ) = θ_base + τ · inv_r
#    Ground speed (velocity triangle):
#        g = w̄ cos(θw − θ) + √( v̄² − w̄² sin²(θw − θ) )
#    ODE:  dt_accum / dτ = 1 / g(τ, w̄, θw)
# ============================================================
@taylorize function seg_dynamics!(du, u, p, t)
    local v_sq = 1.0

    τ_invr = t * u[5]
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

    return du
end




# ============================================================
# 3. Segment-by-segment reachability solve
# ============================================================
w̄_lb = 0.1
w̄_ub = 0.7
θw_lb = π / 6
θw_ub = π / 3

X0 = Hyperrectangle(;
    low  = [0.0, w̄_lb, θw_lb, θ_all[1], inv_r_all[1]],
    high = [0.0, w̄_ub, θw_ub, θ_all[1], inv_r_all[1]])

alg = TMJets(; abstol=1e-10, orderT=6, orderQ=2, adaptive=true)

seg_results = []
current_X0 = X0

for i in 1:N_seg
    r_disp = isinf(r_path[i]) ? "∞" : string(round(r_path[i]; digits=2))
    println("  segment $i/$N_seg  Δs=$(round(Δs_path[i]; digits=2))  r=$r_disp")

    sys = @system(x' = seg_dynamics!(x), dim: 5)
    ivp = IVP(sys, current_X0)
    @time sol_seg = solve(ivp; T=Δs_path[i], alg=alg)

    push!(seg_results, (sol=sol_seg, s_offset=cs[i]))

    if i < N_seg
        R_end = overapproximate(set(sol_seg[end]), Hyperrectangle)
        lo = low(R_end)
        hi = high(R_end)
        current_X0 = Hyperrectangle(;
            low  = [lo[1], lo[2], lo[3], θ_all[i + 1], inv_r_all[i + 1]],
            high = [hi[1], hi[2], hi[3], θ_all[i + 1], inv_r_all[i + 1]])
    end
end
println("All segments solved.")