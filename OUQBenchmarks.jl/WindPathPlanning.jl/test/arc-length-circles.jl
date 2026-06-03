using WindPathPlanning

using GLMakie
using Random
Random.seed!(1235)

N = 10
r_max = 5.0
r = rand(-r_max:0.1:r_max, N)
Δs = rand(1:0.1:2, N)

# insert straight line portion
ix = Int(floor(N / 2))
insert!(r, ix, Inf)
insert!(Δs, ix, 3)

s = cumsum(Δs)
Δθ = Δs ./ r

p0 = Point2f(1.0, 1.0)
θ0 = -π / 4
θ = vcat(θ0, θ0 .+ cumsum(Δθ))

f = plot_piecewise_circular_curve(r, Δs, p0, θ0)

q = range(0, s[end]; length=50)

c = generate_curve(r, Δs, p0, θ0)
q_pts3 = c.(q)
scatter!(q_pts3; color=:yellow, markersize=10, alpha=0.7)

f
